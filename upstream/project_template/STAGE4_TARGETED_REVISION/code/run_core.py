"""Stage 4 aggregate replay, indication linkage audit and targeted MH estimates."""
from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import json
import math
import platform
import sqlite3
from collections import Counter, defaultdict
from datetime import datetime
from pathlib import Path
from zipfile import ZipFile
from zoneinfo import ZoneInfo

import numpy as np
import scipy
import statsmodels
import yaml

STAGE = Path(__file__).resolve().parents[1]
ROOT = STAGE.parent
S1 = ROOT / "STAGE1_ANALYSIS"
S2 = ROOT / "STAGE2_SIGNAL_EVALUATION"
R2 = ROOT / "ORFORGLIPRON_Article_Draft_R2_Package"
DB = S1 / "work/analysis.sqlite"
PAIR = ("semaglutide", "tirzepatide")
TARGET = "orforglipron"
ARM = ("target", "comparator")
CORE = ("NAUSEA", "CONSTIPATION")
SEX = ("F", "M", "unknown_other")
QUARTERS = ("Q2", "Q3")
FIELDS = ("a", "b", "c", "d")
REASONS = (
    "original_WM", "newly_included", "excluded",
)
SPEC = importlib.util.spec_from_file_location(
    "frozen_stage2_mh", S2 / "scripts/03_reporter_analysis.py"
)
MH = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MH)
CATEGORIES = ("consumer", "known_hcp", "lawyer", "hp_unconfirmed", "other_unknown")
CHECKS = []


def read(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def dump(name, rows):
    MH.write_tsv(STAGE / name, list(rows[0]), rows)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def check(check_id, expected, observed, source, approx=False):
    passed = (all(math.isclose(a, b, rel_tol=1e-7, abs_tol=1e-12)
                  for a, b in zip(expected, observed, strict=True))
              if approx else expected == observed)
    CHECKS.append(dict(check=check_id, expected=str(expected), observed=str(observed),
                       status="PASS" if passed else "FAIL", source=source))


def load():
    with sqlite3.connect(DB.as_uri() + "?mode=ro&immutable=1", uri=True) as con:
        check("selected-case/PID uniqueness", (713466,)*3, con.execute(
              "SELECT count(*),count(DISTINCT caseid),count(DISTINCT pid) FROM cases").fetchone(),
              "Stage 1 assembled_stamp and SQLite cases")
        check("latest exact selection, deletion, window and source link", 0, con.execute("""
            SELECT count(*) FROM cases c LEFT JOIN latest l USING(caseid)
            LEFT JOIN deleted d USING(caseid) LEFT JOIN source s ON s.pid=c.pid
            WHERE l.pid IS NULL OR c.pid!=l.pid OR c.version!=l.version OR c.quarter!=l.quarter
              OR d.caseid IS NOT NULL OR s.pid IS NULL
              OR c.init_fda_dt NOT BETWEEN '20260401' AND '20260930'
        """).fetchone()[0], "SQLite cases/latest/deleted/source")
        cases = {
            pid: (cid, snapshot, ("Q2" if date[:6] <= "202606" else "Q3"),
                  reporter, sex)
            for pid, cid, snapshot, date, reporter, sex in con.execute("""
                SELECT c.pid,c.caseid,c.quarter,c.init_fda_dt,c.occp_cod,c.sex
                FROM cases c JOIN source s USING(pid)
                WHERE s.reporttype='1' AND c.init_fda_dt BETWEEN '20260401' AND '20260930'
            """)
        }
        by_role = defaultdict(set)
        ps = defaultdict(lambda: defaultdict(set))
        for pid, mol, role, seq in con.execute("""
            SELECT d.pid,d.molecule,d.role,d.seq FROM drug d
            JOIN source s USING(pid) WHERE s.reporttype='1'
              AND molecule IN ('orforglipron','semaglutide','tirzepatide')
        """):
            if pid not in cases:
                continue
            by_role[mol].add(pid)
            if role == "PS":
                ps[mol][pid].add(seq or "")
        events = {
            pt: {pid for pid, in con.execute("SELECT pid FROM reac WHERE pt=?", (pt,))
                 if pid in cases}
            for pt in MH.ENDPOINTS
        }
        return cases, by_role, ps, events


def link_indications(cases, ps):
    """Replay selected ASCII rows and distinguish linked blank from no own row."""
    relevant = set().union(*(set(rows) for rows in ps.values()))
    raw = defaultdict(lambda: defaultdict(set))
    source = []
    with sqlite3.connect(DB.as_uri() + "?mode=ro&immutable=1", uri=True) as con:
        con.execute("CREATE TEMP TABLE relevant (pid INTEGER PRIMARY KEY)")
        con.executemany("INSERT INTO relevant VALUES (?)", ((pid,) for pid in relevant))
        valid_drug_seq = defaultdict(set)
        for pid, seq in con.execute("""
            SELECT DISTINCT d.pid,d.seq FROM drug d JOIN relevant k USING(pid)
            WHERE d.seq!=''
        """):
            valid_drug_seq[pid].add(seq)
        stored = defaultdict(set)
        for pid, seq, pt in con.execute("""
            SELECT i.pid,i.seq,i.pt FROM indi i JOIN relevant k USING(pid)
        """):
            stored[pid].add((seq, pt))
    for quarter in (2, 3):
        count = Counter()
        snapshot = f"2026Q{quarter}"
        member = f"ASCII/INDI26Q{quarter}.txt"
        archive = ROOT / f"data/raw/ascii/faers_ascii_2026q{quarter}.zip"
        with ZipFile(archive) as z, z.open(member) as stream:
            header = next(stream).decode("utf-8-sig").strip().lower().split("$")
            if header != ["primaryid", "caseid", "indi_drug_seq", "indi_pt"]:
                raise ValueError(f"Unexpected header in {member}: {header}")
            for line in stream:
                count["raw_rows"] += 1
                values = line.decode("utf-8").rstrip("\r\n").split("$")
                if len(values) != len(header):
                    raise ValueError(f"Malformed row in {member}")
                pid_text, cid_text, seq, term = (v.strip() for v in values)
                pid = int(pid_text)
                if pid not in relevant or cases[pid][1] != snapshot:
                    continue
                if cases[pid][0] != int(cid_text):
                    count["caseid_mismatches"] += 1
                    continue
                count["selected_rows"] += 1
                count["selected_rows_blank_term"] += int(not term)
                count["selected_rows_unlinked_seq"] += int(seq not in valid_drug_seq[pid])
                raw[pid][seq].add(term.upper())
        source.append(dict(snapshot=snapshot, archive=str(archive.relative_to(ROOT)),
                           member=member, header="$".join(header), crc32=f"{z.getinfo(member).CRC:08x}",
                           **{k: count[k] for k in ("raw_rows", "selected_rows",
                              "selected_rows_blank_term", "selected_rows_unlinked_seq", "caseid_mismatches")}))
    mismatch = sum({(seq, term) for seq, terms in raw.get(pid, {}).items()
                    for term in terms if term} != stored[pid] for pid in relevant)
    check("raw selected INDI distinct nonblank terms equal SQLite by PID and seq",
          0, mismatch, "both raw ASCII quarterly INDI members vs Stage 1 SQLite indi")
    check("raw selected INDI CASEID mismatches", 0,
          sum(r["caseid_mismatches"] for r in source), "quarter + PID + CASEID")
    dump("08A_RAW_INDI_LINK_QA.tsv", source)
    return raw, valid_drug_seq


def indication(pid, seqs, raw, valid_drug_seq, dictionary):
    links = raw.get(pid, {})
    own = {term for seq in seqs if seq for term in links.get(seq, ())}
    typed = {dictionary.get(term, "other_specified") for term in own if term}
    precedence = ("weight_management", "diabetes", "other_specified",
                  "weight_decreased_unclear", "unspecified")
    original = next((c for c in precedence if c in typed), "missing")
    if "weight_management" in typed:
        decision = "original_WM"
    elif typed <= {"unspecified"}:
        decision = "newly_included"
    else:
        decision = "excluded"
    unlinked = any(term for seq, terms in links.items()
                   if seq not in valid_drug_seq[pid] for term in terms)
    other_drug = any(term for seq, terms in links.items()
                     if seq in valid_drug_seq[pid] and seq not in seqs for term in terms)
    return (original, decision, "|".join(c for c in precedence if c in typed) or "none",
            bool("" in own), bool(own), bool("" in seqs), unlinked, other_drug)


def pair_members(any_role, ps):
    return {
        comp: (set(ps[TARGET]) - any_role[comp], set(ps[comp]) - any_role[TARGET])
        for comp in PAIR
    }


def cells(members, events):
    n_t, n_c = map(len, members)
    a, c = (len(arm & events) for arm in members)
    return a, n_t-a, c, n_c-c


def replay_base(cases, any_role, ps, paired, wm, events, group):
    full = set(ps[TARGET])
    check("target PS spontaneous N/NAUSEA/CONSTIPATION/co-report",
          (3047, 714, 331, 81), (len(full), len(full & events[CORE[0]]),
          len(full & events[CORE[1]]), len(full & events[CORE[0]] & events[CORE[1]])),
          "Stage 1 and Stage 3 counts")
    for comp, all_ref, wm_ref in zip(PAIR, [(3046,23257),(3041,36798)],
                                    [(2322,7680),(2320,19458)]):
        check(f"{comp} selected pair", all_ref, tuple(map(len, paired[comp])), "Stage 1")
        check(f"{comp} selected WM pair", wm_ref, tuple(map(len, wm[comp])), "Stage 1")
    primary = read(S1 / "tables/primary_six_pt.tsv") + read(S1 / "tables/active_comparators.tsv")
    wm_source = [r for r in read(S1 / "tables/sensitivity_all.tsv")
                 if r["analysis_set"] == "weight_management"]
    for row in primary + wm_source:
        comp, pt, pop = (row[k] for k in ("comparison", "pt", "analysis_set"))
        if comp == "background":
            members = (full, set(cases) - any_role[TARGET])
        else:
            members = (wm if pop == "weight_management" else paired)[comp]
        check(f"fourfold / {pop} / {comp} / {pt}", tuple(int(row[k]) for k in FIELDS),
              cells(members, events[pt]), f"Stage 1 {pop}")
    sr = read(S2 / "tables/reporter_strata_cells.tsv")
    by_stratum = {}
    for pop, cohorts in (("original_spontaneous_ps", paired), ("weight_management", wm)):
        for comp, arms in cohorts.items():
            by_stratum[pop, comp] = split(arms, group)
    for row in sr:
        pop, comp, pt, reporter, q = (row[k] for k in
                                       ("population","comparison","pt_key","reporter_category","quarter"))
        counts = cells(by_stratum[pop, comp].get((reporter, q), (set(), set())), events[pt])
        check(f"reporter fourfold / {pop} / {comp} / {pt} / {reporter} / {q}",
              tuple(int(row[k]) for k in FIELDS), counts, "Stage 2 reporter_strata_cells.tsv")
    check("reporter table rows", 240, len(sr), "Stage 2 reporter_strata_cells.tsv")


def split(arms, key):
    bins = defaultdict(lambda: (set(), set()))
    for i, arm in enumerate(arms):
        for pid in arm:
            bins[key(pid)][i].add(pid)
    return bins


def make_strata(pop, plan, comp, pt, arms, evt, group, categories, with_sex=False):
    pools = split(arms, group)
    out = []
    for q in QUARTERS:
        for cat in categories:
            for sex in SEX if with_sex else ("all",):
                key = (cat, q, sex) if with_sex else (cat, q)
                a, b, c, d = cells(pools.get(key, (set(), set())), evt)
                n_t, n_c = a+b, c+d
                n = n_t+n_c
                usable = bool(n_t and n_c)
                info = usable and bool(a+c and b+d)
                if not n:
                    reason = "empty_stratum"
                elif not n_t:
                    reason = "empty_target_arm"
                elif not n_c:
                    reason = "empty_comparator_arm"
                elif not info:
                    reason = "both_arm_no_events" if not (a+c) else "both_arm_no_nonevents"
                else:
                    reason = "event_informative"
                out.append(dict(population=pop, estimation_plan=plan, comparison=comp,
                                pt=pt, reporter_category=cat, first_receipt_quarter=q, sex=sex,
                                a=a,b=b,c=c,d=d,n_stratum=n,
                                n_target_stratum=n_t,n_comparator_stratum=n_c,usable=int(usable),
                                event_informative=int(info), support_status=reason))
    return out


def estimate(strata):
    usable = [r for r in strata if r["usable"]]
    info = [r for r in usable if r["event_informative"]]
    with np.errstate(divide="ignore", invalid="ignore"):
        result = MH.estimate(strata)
    row = {k: strata[0][k] for k in ("population","estimation_plan","comparison","pt")}
    for scope, table in (("selected", strata), ("both_arm", usable), ("event_informative", info)):
        a,b,c,d = (sum(r[k] for r in table) for k in FIELDS)
        row.update({
            f"{scope}_target_n": a+b, f"{scope}_comparator_n": c+d,
            f"{scope}_target_events": a, f"{scope}_comparator_events": c,
            f"{scope}_strata": sum(r["n_stratum"] > 0 for r in table),
        })
    if result["status"] == "PASS":
        reason = "none"
    elif not usable:
        reason = "no_both_arm_strata"
    elif not info:
        reason = "no_event_informative_strata"
    elif not any(r["a"] * r["d"] for r in usable) or not any(r["b"] * r["c"] for r in usable):
        reason = "zero_cross_product_MH_point_or_CI_undefined"
    else:
        reason = "finite_MH_RBG_or_CMH_unavailable"
    row.update(ror_mh=result["ror"],ci_low=result["ci_low"],ci_high=result["ci_high"],
               p_cmh=MH.fmt_p(result["p"], result.get("log_p")), log_p=result.get("log_p"),
               status="ESTIMABLE" if result["status"] == "PASS" else "NOT_ESTIMABLE",
               estimation_limitation=reason)
    return row


def q_values(rows, field):
    for row, qlog in zip(rows, MH.bh_log([r["log_p"] for r in rows], family_size=len(rows)),
                         strict=True):
        row[field] = MH.fmt_p(None, qlog)


def effect_columns(prefix, row, fields):
    return {f"{prefix}_{k}": row[k] for k in fields}


def ratio(new, original):
    return new / original if new is not None and original is not None and original > 0 else "NA"


def check_hp_source(cases):
    evidence = STAGE / "fields/HP_XML_COVERAGE.tsv"
    source = {(r["population"],r["archive_quarter"],r["coverage_metric"]): int(r["reports"])
              for r in read(evidence)}
    totals = Counter(case[1] for case in cases.values() if (case[3] or "").strip().upper() == "HP")
    for quarter in ("2026Q2","2026Q3"):
        pop = "all_selected_spontaneous_Occp_HP"
        observed = tuple(source[pop,quarter,metric] for metric in
                         ("selected","exact_single_xml","XML_raw_3","XML_healthcare_professional"))
        check(f"HP exact unique XML qualification=3 coverage / {quarter}", (totals[quarter],)*4,
              observed, str(evidence.relative_to(STAGE)))


def run(hp_confirmed=False, salt_source=None):
    started = datetime.now(ZoneInfo("Asia/Shanghai"))
    check("frozen analysis.sqlite SHA-256",
          (S2 / "provenance/reporter_db_sha256.txt").read_text().split()[0], sha(DB),
          "Stage 2 reporter_db_sha256.txt")
    cases, any_role, ps, events = load()
    quarter_rows = []
    if hp_confirmed:
        check_hp_source(cases)
    paired = pair_members(any_role, ps)
    salt_rows = read(salt_source) if salt_source else []
    salt_ps = defaultdict(set)
    salt_any = set()
    for row in salt_rows:
        pid = int(row["pid"])
        if pid not in cases:
            raise ValueError("Salt local source includes report outside the original spontaneous window")
        salt_any.add(pid)
        if row["role"] == "PS":
            salt_ps[pid].add(row["seq"])
    audited_ps = dict(ps)
    audited_ps["semaglutide_salt_audit_only"] = salt_ps
    raw, valid_drug_seq = link_indications(cases, audited_ps)
    dictionary = {r["pt"]: r["category"] for r in read(S1 / "config/indication_dictionary.tsv")}
    original_reporter = {pid: (MH.category(row[3]), row[2]) for pid, row in cases.items()}
    report_quarter = {pid: (("known_hcp" if hp_confirmed and cat == "hp_unconfirmed" else cat), q)
                      for pid, (cat, q) in original_reporter.items()}
    categories = tuple(c for c in CATEGORIES if not hp_confirmed or c != "hp_unconfirmed")
    sex_raw = {pid: row[4] or "" for pid, row in cases.items()}
    sex = {pid: raw if raw in ("F", "M") else "unknown_other" for pid, raw in sex_raw.items()}
    wm, expanded = {}, {}
    s27 = read(next((R2 / "Supplementary_tables").glob("Supplementary_Table_S27_*.tsv")))
    coverage, crosswalk, sex_composition, hp_crosswalk = [], [], [], []
    for comp, arms in paired.items():
        wt, ex = [], []
        for arm_name, mol, members in zip(ARM, (TARGET, comp), arms, strict=True):
            by_class = defaultdict(set)
            by_decision = defaultdict(set)
            for pid in members:
                bucket = indication(pid, ps[mol][pid], raw, valid_drug_seq, dictionary)
                by_class[bucket].add(pid)
                by_decision[bucket[1]].add(pid)
            for key, subset in sorted(by_class.items()):
                orig, decision, linked_categories, blank, linked, missing_seq, unlinked, other_drug = key
                crosswalk.append(dict(comparison=comp, arm=arm_name, original_S27_class=orig,
                                      decision=decision, own_nonblank_categories=linked_categories,
                                      own_linked_blank=int(blank), own_indication_record_exists=int(linked),
                                      has_blank_qualifying_PS_seq=int(missing_seq),
                                      has_unlinked_nonblank_INDI=int(unlinked),
                                      has_nonblank_INDI_on_other_drug_seq=int(other_drug),n=len(subset),
                                      nausea_n=len(subset & events["NAUSEA"]),
                                      constipation_n=len(subset & events["CONSTIPATION"])))
            for r in s27:
                if (r["comparison"], r["arm"]) == (comp, arm_name):
                    observed = sum(len(pids) for key,pids in by_class.items() if key[0]==r["category"])
                    check(f"S27 / {comp} / {arm_name} / {r['category']}",
                          (int(r["n"]),int(r["denominator"])), (observed,len(members)),
                          "R2 Supplementary Table S27")
            original = by_decision["original_WM"]
            new = by_decision["newly_included"]
            included = original | new
            for label, subset in [("all_selected_pairwise",members),
                                  *[(k,by_decision[k]) for k in REASONS],
                                  ("expanded_total",included)]:
                coverage.append(dict(comparison=comp, arm=arm_name, decision=label,
                                     n=len(subset), nausea_n=len(subset & events["NAUSEA"]),
                                     constipation_n=len(subset & events["CONSTIPATION"])))
            wt.append(original)
            ex.append(included)
            for (sex_group, raw_code), count in sorted(
                Counter((sex[pid], sex_raw[pid]) for pid in original).items()
            ):
                sex_composition.append(dict(comparison=comp, arm=arm_name, sex_stratum=sex_group,
                                            raw_code=raw_code if raw_code else "<blank>", n=count,
                                            selected_n=len(original)))
            if hp_confirmed:
                for pop, subset in (("original_spontaneous_ps", members), ("weight_management", original),
                                    ("expanded_indication", included)):
                    for (old, new_cat, q), n in sorted(Counter(
                            (original_reporter[p][0], report_quarter[p][0], report_quarter[p][1])
                            for p in subset).items()):
                        hp_crosswalk.append(dict(population=pop, comparison=comp, arm=arm_name,
                                                 quarter=q, old_reporter=old, new_reporter=new_cat, n=n))
        wm[comp], expanded[comp] = tuple(wt), tuple(ex)
    replay_base(cases, any_role, ps, paired, wm, events, original_reporter.__getitem__)

    s2_summary = {(r["population"], r["comparison"], r["pt"].upper()): r
                  for r in read(S2 / "tables/reporter_mh_summary.tsv")
                  if r["estimation_plan"] == "reporter_category_quarter"}
    frozen_baseline, corrected_baseline, baseline_cells = {}, {}, []
    for pop, cohorts in (("original_spontaneous_ps", paired), ("weight_management", wm)):
        for comp, arms in cohorts.items():
            for pt in MH.ENDPOINTS:
                strata = make_strata(pop, "frozen_reporter_quarter", comp, pt, arms, events[pt],
                                      original_reporter.__getitem__, CATEGORIES)
                fitted = estimate(strata)
                key = pop, comp, pt
                frozen_baseline[key] = fitted
                old = s2_summary[key]
                keys = ("ror_mh","ci_low","ci_high")
                expected = tuple(float(old[k]) for k in keys) if old["status"] == "PASS" else (None,)*3
                check(f"frozen MH replay / {pop} / {comp} / {pt}", expected,
                      tuple(fitted[k] for k in keys), "Stage 2 reporter_mh_summary.tsv",
                      approx=old["status"] == "PASS")
                baseline_cells.extend(strata)
                if hp_confirmed:
                    corrected = make_strata(pop, "HP_corrected_reporter_quarter", comp, pt, arms, events[pt],
                                            report_quarter.__getitem__, categories)
                    corrected_baseline[key] = estimate(corrected)
                    baseline_cells.extend(corrected)
    dump("01_INPUT_AND_BASELINE_AUDIT.tsv", CHECKS)
    if any(check_row["status"] == "FAIL" for check_row in CHECKS):
        raise SystemExit("Frozen baseline mismatch. See 01_INPUT_AND_BASELINE_AUDIT.tsv.")
    dump("08_INDICATION_RULE_AND_COVERAGE.tsv", coverage)
    dump("08B_S27_AND_EXPANSION_CROSSWALK.tsv", crosswalk)
    dump("07A_SEX_RAW_VALUE_COMPOSITION.tsv", sex_composition)

    core_sex, sex_strata, same_support_rows = [], [], []
    all_expanded, expanded_strata = [], []
    for comp in PAIR:
        selected = wm[comp]
        sex_group = lambda pid: (*report_quarter[pid], sex[pid])
        sex_by_group = split(selected, sex_group)
        supported = [set(), set()]
        for left, right in sex_by_group.values():
            if left and right:
                supported[0].update(left)
                supported[1].update(right)
        for pt in CORE:
            evt = events[pt]
            strata = make_strata("weight_management","reporter_quarter_sex",comp,pt,selected,
                                 evt,sex_group,categories,with_sex=True)
            sex_strata.extend(strata)
            fitted = estimate(strata)
            same = make_strata("weight_management","same_support_reporter_quarter",comp,pt,supported,
                               evt,report_quarter.__getitem__,categories)
            same_support_rows.extend(same)
            fitted_same = estimate(same)
            assert all(fitted[f"both_arm_{arm}_{field}"] == fitted_same[f"selected_{arm}_{field}"]
                       for arm in ARM for field in ("n","events"))
            old = frozen_baseline["weight_management",comp,pt]
            baseline = corrected_baseline.get(("weight_management",comp,pt),old)
            fit_keys = ("ror_mh","ci_low","ci_high","p_cmh","status",
                        "both_arm_target_n","both_arm_comparator_n")
            extra = {} if not hp_confirmed else effect_columns("HP_corrected_rq", baseline, fit_keys)
            core_sex.append({**fitted, **effect_columns("original_rq",old,fit_keys), **extra,
                             **effect_columns("same_support_rq",fitted_same,fit_keys),
                             "ror_ratio_sex_to_current_full_rq":ratio(fitted["ror_mh"],baseline["ror_mh"]),
                             "ror_ratio_sex_to_same_support_rq":ratio(fitted["ror_mh"],fitted_same["ror_mh"]),
                             "ror_ratio_same_support_to_current_full_rq":ratio(fitted_same["ror_mh"],baseline["ror_mh"])})
            cell = make_strata("expanded_indication","reporter_quarter",comp,pt,expanded[comp],
                               evt,report_quarter.__getitem__,categories)
            expanded_strata.extend(cell)
            eval_exp = estimate(cell)
            expanded_ref = (effect_columns("HP_corrected_wm_rq",baseline,fit_keys)
                            if hp_confirmed else {})
            all_expanded.append({**eval_exp, **effect_columns("original_wm_rq",old,fit_keys),**expanded_ref,
                                 "ror_ratio_expanded_to_current_wm_rq":ratio(eval_exp["ror_mh"],baseline["ror_mh"])})
    q_values(core_sex,"q_bh_4")
    q_values(all_expanded,"q_bh_4")
    dump("06_SEX_STRATIFIED_CORE_ESTIMATES.tsv",core_sex)
    dump("07_SEX_STRATUM_COUNTS.tsv",sex_strata)
    dump("07B_SEX_SAME_SUPPORT_RQ_COUNTS.tsv",same_support_rows)
    dump("09_EXPANDED_INDICATION_CORE_ESTIMATES.tsv",all_expanded)
    dump("10_EXPANDED_INDICATION_STRATUM_COUNTS.tsv",expanded_strata)
    dump("17A_BASELINE_REPORTER_MH_STRATUM_COUNTS.tsv",baseline_cells)
    table2 = []
    for key, frozen in frozen_baseline.items():
        corrected = corrected_baseline.get(key)
        for row in [frozen] + ([corrected] if corrected else []):
            pop, comp, pt = key
            a,c = row["both_arm_target_events"],row["both_arm_comparator_events"]
            b,d = row["both_arm_target_n"]-a,row["both_arm_comparator_n"]-c
            table2.append({**row,"a":a,"b":b,"c":c,"d":d,
                           "q_bh_12_original":s2_summary[key]["q_bh_12"] if row is frozen else "NA"})
    dump("17_CORE_TABLE_COUNTS.tsv", table2)
    if hp_confirmed:
        dump("03A_HP_REPORTER_CATEGORY_CROSSWALK.tsv",hp_crosswalk)
        hp = []
        for pop in ("original_spontaneous_ps","weight_management"):
            current = [r for key,r in corrected_baseline.items() if key[0]==pop]
            q_values(current,"q_bh_12")
            for row in current:
                key = pop,row["comparison"],row["pt"]
                old = frozen_baseline[key]
                hp.append({**row,**effect_columns("old",old,("ror_mh","ci_low","ci_high","p_cmh")),
                           "old_q_bh_12":s2_summary[key]["q_bh_12"],
                           "ror_difference_new_minus_old": (row["ror_mh"]-old["ror_mh"]
                               if row["ror_mh"] is not None and old["ror_mh"] is not None else "NA"),
                           "ror_ratio_new_to_old":ratio(row["ror_mh"],old["ror_mh"])})
        dump("03B_HP_CORRECTED_REPORTER_QUARTER_EFFECTS.tsv",hp)
        quarter_rows = corrected_quarter_effects(paired, wm, events, report_quarter, categories,
                                                baseline_cells)
        dump("03C_HP_CORRECTED_QUARTER_SPECIFIC_EFFECTS.tsv",quarter_rows)

    salt_cells, salt_results = [], []
    if salt_rows:
        comp = "semaglutide"
        old_pair = paired[comp]
        new_pair = (old_pair[0] - salt_any, (set(ps[comp]) | set(salt_ps)) - any_role[TARGET])
        changed = sum(len(a ^ b) for a,b in zip(old_pair,new_pair,strict=True))
        salt_wm = (
            wm[comp][0] - salt_any,
            {pid for pid in new_pair[1] if indication(pid, ps[comp].get(pid,set()) | salt_ps.get(pid,set()),
                raw, valid_drug_seq, dictionary)[1] == "original_WM"},
        )
        changed_wm = sum(len(a ^ b) for a,b in zip(wm[comp],salt_wm,strict=True))
        if changed or changed_wm:
            for pop, arms, old in (("salt_all_indications",new_pair,"original_spontaneous_ps"),
                                   ("salt_weight_management",salt_wm,"weight_management")):
                for pt in CORE:
                    strata = make_strata(pop,"reporter_quarter",comp,pt,arms,events[pt],
                                          report_quarter.__getitem__,categories)
                    salt_cells.extend(strata)
                    fitted = estimate(strata)
                    ref = corrected_baseline.get((old,comp,pt),frozen_baseline[old,comp,pt])
                    salt_results.append({**fitted,**effect_columns("baseline",ref,fit_keys),
                                         "ror_ratio_salt_to_baseline":ratio(fitted["ror_mh"],ref["ror_mh"])})
            q_values(salt_results,"q_bh_4_exploratory")
            dump("11_SALT_SENSITIVITY.tsv",salt_results)
            dump("11A_SALT_SENSITIVITY_STRATA.tsv",salt_cells)
    dump("validation_input_strata.tsv", baseline_cells + sex_strata + same_support_rows + expanded_strata + salt_cells)
    validation = dict(started_at=started.isoformat(),
                      finished_at=datetime.now(ZoneInfo("Asia/Shanghai")).isoformat(),
                      python=platform.python_version(), architecture=platform.machine(),
                      SQLite=sqlite3.sqlite_version, statsmodels=statsmodels.__version__,
                      NumPy=np.__version__, SciPy=scipy.__version__, PyYAML=yaml.__version__,
                      frozen_checks=len(CHECKS), frozen_numeric_QA="PASS",
                      hp_confirmed=hp_confirmed, salt_estimates=len(salt_results),
                      hp_corrected_joint_estimates=len(corrected_baseline),
                      hp_corrected_quarter_specific_estimates=len(quarter_rows),
                      sex_estimates=len(core_sex), expanded_estimates=len(all_expanded))
    (STAGE / "core_validation.json").write_text(json.dumps(validation,indent=2)+"\n", encoding="utf-8")


def corrected_quarter_effects(paired, wm, events, report_quarter, categories, baseline_cells):
    """Replay the four existing population×quarter 12-test MH families."""
    rows = []
    source = {(r["population"],r["estimation_plan"],r["comparison"],r["pt"].upper()): r
              for r in read(S2 / "tables/reporter_mh_summary.tsv")
              if r["estimation_plan"] in ("q2","q3")}
    for pop, cohorts in (("original_spontaneous_ps",paired),("weight_management",wm)):
        for quarter in QUARTERS:
            family = []
            for comp, arms in cohorts.items():
                selected = tuple({pid for pid in arm if report_quarter[pid][1] == quarter}
                                 for arm in arms)
                for pt in MH.ENDPOINTS:
                    all_cells = make_strata(pop,f"HP_corrected_{quarter.lower()}",comp,pt,selected,
                                           events[pt],report_quarter.__getitem__,categories)
                    strata = [r for r in all_cells if r["first_receipt_quarter"] == quarter]
                    fit = estimate(strata)
                    old = source[pop,quarter.lower(),comp,pt]
                    fit.update(old_ror_mh=old["ror_mh"],old_ci_low=old["ci_low"],
                               old_ci_high=old["ci_high"],old_p_cmh=old["p_cmh"],
                               old_q_bh_12=old["q_bh_12"],old_status=old["status"],
                               ror_ratio_new_to_old=ratio(fit["ror_mh"],float(old["ror_mh"]))
                               if old["status"] == "PASS" else "NA")
                    family.append(fit)
                    baseline_cells.extend(strata)
            q_values(family,"q_bh_12")
            rows.extend(family)
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hp-confirmed", action="store_true",
                        help="Use verified HP→HCP mapping in parallel with frozen baseline")
    parser.add_argument("--salt-source", type=Path, help="Local-only selected salt rows (pid,seq,role)")
    args = parser.parse_args()
    run(hp_confirmed=args.hp_confirmed,salt_source=args.salt_source)
