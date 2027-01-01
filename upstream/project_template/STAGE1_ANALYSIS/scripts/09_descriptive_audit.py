"""Verify final pair membership independently and describe aggregate indications and outcomes."""
from collections import Counter, defaultdict
from datetime import date
import sqlite3
from statistics import median, quantiles

from common import CONFIG, DB, TABLES, read_tsv, write_tsv

STUDY_GROUPS = {
    ("background", "target"): ("orforglipron", "op=1"),
    ("background", "comparator"): (None, "coalesce(o,0)=0"),
    ("semaglutide", "target"): ("orforglipron", "op=1 AND s=0"),
    ("semaglutide", "comparator"): ("semaglutide", "sp=1 AND o=0"),
    ("tirzepatide", "target"): ("orforglipron", "op=1 AND t=0"),
    ("tirzepatide", "comparator"): ("tirzepatide", "tp=1 AND o=0"),
}
OUTCOMES = ("DE", "LT", "HO", "DS", "CA", "RI", "OT")
CATEGORY_ORDER = ("weight_management", "diabetes", "other_specified", "weight_decreased_unclear",
                  "unspecified", "missing")
GI = ("NAUSEA", "VOMITING", "DIARRHOEA", "CONSTIPATION")


def prepare(con):
    con.executescript("""
        CREATE TEMP TABLE flags AS
        SELECT pid, max(molecule='orforglipron') o, max(molecule='orforglipron' AND role='PS') op,
                    max(molecule='semaglutide') s, max(molecule='semaglutide' AND role='PS') sp,
                    max(molecule='tirzepatide') t, max(molecule='tirzepatide' AND role='PS') tp
        FROM drug WHERE molecule IN ('orforglipron','semaglutide','tirzepatide') GROUP BY pid;
        CREATE UNIQUE INDEX flags_pid ON flags(pid);
        CREATE TEMP TABLE members(comparison TEXT, arm TEXT, pid INTEGER,
                   PRIMARY KEY(comparison,arm,pid)) WITHOUT ROWID;
    """)
    for (comparison, arm), (_, condition) in STUDY_GROUPS.items():
        con.execute(f"""INSERT INTO members SELECT ?,?,x.pid FROM source x LEFT JOIN flags USING(pid)
                        WHERE x.reporttype='1' AND {condition}""", (comparison, arm))


def overlap(con):
    source = "FROM flags JOIN source USING(pid) WHERE reporttype='1'"
    rows = []
    for name, flag in (("semaglutide", "s"), ("tirzepatide", "t")):
        counts = con.execute(f"""SELECT sum(op=1),sum({flag}p=1),sum(o=1 AND {flag}=1),
            sum(op=1 AND {flag}=1),sum({flag}p=1 AND o=1),sum(op=1 AND {flag}p=1) {source}""").fetchone()
        target_before, comparator_before, any_shared, target_removed, comparator_removed, both_ps = counts
        rows.append((name, target_before, comparator_before, any_shared, target_removed,
                     comparator_removed, both_ps, target_before-target_removed,
                     comparator_before-comparator_removed))
    assert con.execute("""SELECT count(*) FROM members a JOIN members b USING(comparison,pid)
                          WHERE a.arm='target' AND b.arm='comparator'""").fetchone()[0] == 0
    write_tsv(TABLES / "active_pair_overlap.tsv", (
        "comparison","ps_target_before","ps_comparator_before","all_role_comention",
        "ps_target_removed","ps_comparator_removed","both_ps_removed",
        "target_final","comparator_final"), rows)


def age_known(age, unit):
    try:
        value = float(age)
    except ValueError:
        return 0
    return int(0 <= value < float("inf") and unit in ("DEC","YR","MON","WK","DY","HR"))


def case_summary(con, comparison, arm, molecule, n, output):
    fields = {
        "first_receipt_month": "substr(c.init_fda_dt,1,6)",
        "source": "'Spontaneous (1)'",
        "reporter_qualification": "CASE c.occp_cod WHEN 'MD' THEN 'Physician' WHEN 'PH' THEN 'Pharmacist' "
                                  "WHEN 'OT' THEN 'Other health professional' WHEN 'LW' THEN 'Lawyer' "
                                  "WHEN 'CN' THEN 'Consumer' WHEN '' THEN 'Unknown/missing' ELSE c.occp_cod END",
        "reporter_country": "c.reporter_country",
        "occurrence_country": "c.occr_country",
        "sex": "CASE WHEN c.sex IN ('F','M') THEN c.sex ELSE 'Unknown/missing' END",
        "age_and_unit": "CASE WHEN age_known(c.age,c.age_cod) THEN 'Usable' ELSE 'Unknown/missing' END",
    }
    for name, expr in fields.items():
        data = con.execute(f"""SELECT coalesce(nullif(trim({expr}),''),'Unknown/missing'),count(*)
                FROM members m JOIN cases c USING(pid) WHERE m.comparison=? AND m.arm=? GROUP BY 1 ORDER BY 1
                """, (comparison, arm))
        output.extend((comparison, arm, name, value, count, n, count*100/n) for value, count in data)
    own = " AND d.molecule=?" if molecule else ""
    combinations = con.execute(f"""
        WITH flags AS (
          SELECT m.pid, max(coalesce(d.role,'')='PS') ps,max(coalesce(d.role,'')='SS') ss
          FROM members m LEFT JOIN drug d ON m.pid=d.pid{own}
          WHERE m.comparison=? AND m.arm=? GROUP BY m.pid
        )
        SELECT CASE WHEN ps AND ss THEN 'PS+SS' WHEN ps THEN 'PS only'
                    WHEN ss THEN 'SS only' ELSE 'Neither PS nor SS' END,count(*)
        FROM flags GROUP BY 1 ORDER BY 1
    """, ([molecule, comparison, arm] if molecule else [comparison, arm]))
    output.extend((comparison, arm, "suspect_roles", value, count, n, count*100/n)
                  for value, count in combinations)


def indications(con, comparison, arm, molecule, n, dictionary):
    params = [comparison, arm]
    match = ""
    if molecule:
        match = " AND d.molecule=?"
        params.append(molecule)
    selected = con.execute(f"""
        SELECT DISTINCT m.pid,i.pt FROM members m JOIN drug d USING(pid)
        JOIN indi i ON i.pid=d.pid AND i.seq=d.seq AND d.seq<>''
        WHERE m.comparison=? AND m.arm=? AND d.role='PS'{match}
        ORDER BY m.pid,i.pt
    """, params)
    yes = {}
    terms = Counter()
    for pid, pt in selected:
        terms[pt] += 1
        cat = dictionary.get(pt, "other_specified")
        rank = CATEGORY_ORDER.index(cat)
        yes[pid] = min(yes.get(pid, len(CATEGORY_ORDER)-1), rank)
    counts = Counter(CATEGORY_ORDER[rank] for rank in yes.values())
    counts["missing"] = n - len(yes)
    return counts, terms


def outcomes(con, comparison, arm, n):
    args = (comparison, arm)
    qc = con.execute("""
        SELECT o.code,count(*) FROM members m JOIN outc o USING(pid)
        WHERE m.comparison=? AND m.arm=? GROUP BY 1
    """, args).fetchall()
    # The same case can have more than one OUTC code.
    rollup = con.execute("""
        SELECT sum(o.pid IS NOT NULL),sum(o.pid IS NULL),
               sum(s.xml_serious='1'),
               sum(s.xml_serious='1' AND o.pid IS NULL),
               sum(coalesce(s.xml_serious,'')<>'1' AND o.pid IS NOT NULL)
        FROM members m JOIN source s USING(pid)
        LEFT JOIN (SELECT DISTINCT pid FROM outc WHERE code IN ('DE','LT','HO','DS','CA','RI','OT')) o USING(pid)
        WHERE m.comparison=? AND m.arm=?
    """, args).fetchone()
    names = ("any_serious_OUTC","no_serious_OUTC","xml_serious_1","xml_serious_without_serious_OUTC",
             "serious_OUTC_xml_not_1")
    named = list(zip(names, rollup)) + qc
    return [(comparison, arm, label, count or 0, n) for label, count in named]


def tto(con):
    args = ("background", "target")
    dates = defaultdict(set)
    for pid, start_dt in con.execute("""
        SELECT DISTINCT m.pid,t.start_dt FROM members m JOIN drug d USING(pid)
        JOIN ther t ON t.pid=d.pid AND t.seq=d.seq AND d.seq<>''
        WHERE m.comparison=? AND m.arm=? AND d.molecule='orforglipron' AND d.role='PS'
    """, args):
        if start_dt:
            dates[pid].add(start_dt)
    received = con.execute("""SELECT c.pid,c.init_fda_dt,c.event_dt FROM members m JOIN cases c USING(pid)
                            WHERE m.comparison=? AND m.arm=?""", args).fetchall()
    n = len(received)

    def exact(text):
        if len(text) != 8 or not text.isdigit():
            return None
        try:
            return date.fromisoformat(text)
        except ValueError:
            return None

    availability = Counter()
    invalid = Counter()
    intervals = []
    for pid, receipt, event in received:
        start_values = dates[pid]
        exact_starts = {dt for val in start_values if (dt := exact(val))}
        onset = exact(event)
        availability["event_date_exact"] += bool(onset)
        availability["own_drug_any_start"] += bool(start_values)
        availability["own_drug_any_exact_start"] += bool(exact_starts)
        availability["exact_event_and_any_exact_start"] += bool(onset and exact_starts)
        if not onset:
            reason = "missing_partial_or_invalid_event_date"
        elif not exact_starts:
            reason = "missing_partial_or_invalid_own_drug_start"
        elif len(start_values) != 1:
            reason = "ambiguous_multiple_start_values"
        elif onset > exact(receipt):
            reason = "event_after_first_FDA_receipt"
        elif onset < next(iter(exact_starts)):
            reason = "negative_interval"
        else:
            intervals.append((onset-next(iter(exact_starts))).days)
            reason = "valid_pair"
        invalid[reason] += 1
    metrics = [("coverage", label, val, n) for label, val in availability.items()]
    metrics += [("mutually_exclusive", label, val, n) for label, val in invalid.items()]
    if len(intervals) >= 2:
        q1, _, q3 = quantiles(intervals, n=4, method="inclusive")
        metrics += [("days", "median", median(intervals), len(intervals)),
                    ("days", "q1", q1, len(intervals)), ("days", "q3", q3, len(intervals))]
    write_tsv(TABLES / "time_to_event_audit.tsv", ("section","metric","value","denominator"), metrics)


def main():
    primary = read_tsv(TABLES / "primary_six_pt.tsv")
    active = read_tsv(TABLES / "active_comparators.tsv")
    weight = [r for r in read_tsv(TABLES / "sensitivity_all.tsv") if r["analysis_set"] == "weight_management"]
    dictionary = {r["pt"]: r["category"] for r in read_tsv(CONFIG / "indication_dictionary.tsv")}
    outcomes_rows, indications_rows, characteristics, gi_rows, evidence = [], [], [], [], []
    with sqlite3.connect(f"file:{DB}?mode=ro", uri=True) as con:
        con.create_function("age_known", 2, age_known, deterministic=True)
        prepare(con)
        overlap(con)
        for (comparison, arm), (molecule, _) in STUDY_GROUPS.items():
            args = (comparison, arm)
            n = con.execute("SELECT count(*) FROM members WHERE comparison=? AND arm=?", args).fetchone()[0]
            for stat in primary+active:
                if stat["comparison"] != comparison:
                    continue
                pt = stat["pt"].upper()
                observed = con.execute("""SELECT count(*) FROM members m JOIN reac r USING(pid)
                            WHERE m.comparison=? AND m.arm=? AND r.pt=?""", (*args,pt)).fetchone()[0]
                expected = int(stat["a" if arm=="target" else "c"])
                expected_n = int(stat["n_target" if arm=="target" else "n_comparator"])
                evidence.append((comparison, arm, pt, n, observed, "PASS" if
                                 (n, observed)==(expected_n,expected) else "FAIL"))
            case_summary(con, comparison, arm, molecule, n, characteristics)
            counts, terms = indications(con, comparison, arm, molecule, n, dictionary)
            assert sum(counts.values()) == n
            if comparison != "background":
                column = "n_target" if arm == "target" else "n_comparator"
                assert all(counts["weight_management"] == int(r[column])
                           for r in weight if r["comparison"] == comparison)
            indications_rows.extend((comparison, arm, category, counts[category], n)
                                     for category in CATEGORY_ORDER)
            outcomes_rows.extend(outcomes(con, comparison, arm, n))
            gi = con.execute("""
                SELECT coalesce(t.num_pt,0),count(*) FROM members m LEFT JOIN (
                    SELECT pid,count(*) num_pt FROM reac WHERE pt IN (?,?,?,?) GROUP BY pid
                ) t USING(pid) WHERE m.comparison=? AND m.arm=? GROUP BY 1 ORDER BY 1
            """, (*GI,*args))
            gi_rows.extend((comparison,arm,num_pt,count,n) for num_pt,count in gi)
        tto(con)
    for name, header, rows in (
        ("pairwise_characteristics", ("comparison","arm","variable","category","n","denominator","percent"), characteristics),
        ("pairwise_indication_coverage", ("comparison","arm","category","n","denominator"), indications_rows),
        ("serious_outcomes", ("comparison","arm","metric","n","denominator"), outcomes_rows),
        ("gi_cooccurrence", ("comparison","arm","number_of_distinct_gi_pts","n","denominator"), gi_rows),
        ("independent_cohort_qa", ("comparison","arm","pt","n","events","status"), evidence),
    ):
        write_tsv(TABLES / f"{name}.tsv", header, rows)
    assert all(row[-1]=="PASS" for row in evidence), evidence


if __name__ == "__main__":
    main()
