"""Build the case-version cohort from local FDA ASCII files and validate inputs."""
import re
import sqlite3
import unicodedata
from collections import Counter
from datetime import date
from functools import lru_cache
from itertools import batched
from zipfile import ZipFile

import yaml

from common import CONFIG, DB, MOLECULES, PROJECT, QUARTERS, TABLES, WORK, archive, read_tsv, write_tsv
from asset_manifest import current_assets, fingerprint

DEMO_FIELDS = ("primaryid", "caseid", "caseversion", "init_fda_dt", "fda_dt",
               "event_dt", "age", "age_cod", "sex", "occp_cod", "reporter_country",
               "occr_country", "rept_cod")
CHILD_FIELDS = {"DRUG": ("drug_seq", "role_cod", "drugname", "prod_ai", "route", "dose_form"),
                "REAC": ("pt",), "OUTC": ("outc_cod",), "INDI": ("indi_drug_seq", "indi_pt"),
                "THER": ("dsg_drug_seq", "start_dt"), "RPSR": ("rpsr_cod",)}
INSERT = {"DRUG": "INSERT INTO drug VALUES(?,?,?,?,?,?,?,?,?)",
          "REAC": "INSERT OR IGNORE INTO reac VALUES(?,?)",
          "OUTC": "INSERT OR IGNORE INTO outc VALUES(?,?)",
          "INDI": "INSERT OR IGNORE INTO indi VALUES(?,?,?)",
          "THER": "INSERT OR IGNORE INTO ther VALUES(?,?,?)",
          "RPSR": "INSERT OR IGNORE INTO rpsr VALUES(?,?)"}
NEAR = re.compile(r"ORFORGLIP\w*|FOUNDAY\w*|LY ?350297\w*|SEMAGLUT\w*|TIRZEPAT\w*|"
                  r"WEGOV\w*|RYBELS\w*|OZEMP\w*|MOUNJAR\w*|ZEPBOUN\w*")
SCHEMA = """
CREATE TABLE demo(pid INTEGER,caseid INTEGER,version INTEGER,quarter TEXT,init_fda_dt TEXT,fda_dt TEXT,
                  event_dt TEXT,age TEXT,age_cod TEXT,sex TEXT,occp_cod TEXT,reporter_country TEXT,
                  occr_country TEXT,rept_cod TEXT);
CREATE TABLE deleted(caseid INTEGER PRIMARY KEY);
CREATE TABLE drug(pid INTEGER,seq TEXT,role TEXT,drugname TEXT,prod_ai TEXT,molecule TEXT,
                  matched_field TEXT,compound INTEGER,matched_aliases TEXT);
CREATE TABLE reac(pid INTEGER,pt TEXT,PRIMARY KEY(pid,pt)) WITHOUT ROWID;
CREATE TABLE outc(pid INTEGER,code TEXT,PRIMARY KEY(pid,code)) WITHOUT ROWID;
CREATE TABLE indi(pid INTEGER,seq TEXT,pt TEXT,PRIMARY KEY(pid,seq,pt)) WITHOUT ROWID;
CREATE TABLE ther(pid INTEGER,seq TEXT,start_dt TEXT,PRIMARY KEY(pid,seq,start_dt)) WITHOUT ROWID;
CREATE TABLE rpsr(pid INTEGER,code TEXT,PRIMARY KEY(pid,code)) WITHOUT ROWID;
CREATE TABLE raw_target(quarter TEXT,pid INTEGER,caseid INTEGER,PRIMARY KEY(quarter,pid,caseid))
                        WITHOUT ROWID;
"""


def validate_inputs():
    records = []
    for name, row in current_assets().items():
        path = PROJECT / name
        actual = fingerprint(row)
        if path.suffix == ".zip":
            with ZipFile(path) as z:
                assert z.testzip() is None, path.name
        elif path.suffix == ".pdf":
            with path.open("rb") as stream:
                assert stream.read(5) == b"%PDF-"
        else:
            fields = yaml.safe_load(path.read_text())["properties"]
            mapping = fields["reporttype"]["possible_values"]["value"]
            assert mapping == {'1': 'Spontaneous', '2': 'Report from study',
                               '3': 'Other', '4': 'Not available to sender (unknown)'}
        records.append((row["relative_path"], *actual, row["source_url"], "Verified"))
    write_tsv(TABLES / "input_provenance.tsv",
              ("relative_path", "bytes", "sha256", "source_url", "verification"), records)


def rows(z, q, file, fields, audit):
    member = f"ASCII/{file}26Q{q}.txt"
    with z.open(member) as stream:
        header = next(stream).decode("utf-8-sig").strip().lower().split("$")
        assert len(header) == len(set(header)), member
        indices = [header.index(field) for field in fields]
        n = 0
        for n, raw in enumerate(stream, start=1):
            values = raw.decode("utf-8").rstrip("\r\n").split("$")
            if len(values) != len(header):
                raise ValueError(f"Malformed width in {member}, record {n}")
            yield tuple(values[i].strip() for i in indices)
        audit.append((f"2026Q{q}", member, n, len(header), "$".join(header), "UTF-8", "$"))


@lru_cache(maxsize=120000)
def normalize(value):
    text = unicodedata.normalize("NFKC", value).upper()
    return " ".join(re.findall(r"[^\W_]+", text))


class DrugMatcher:
    def __init__(self):
        self.aliases = {row["alias"]: row["molecule"] for row in read_tsv(CONFIG / "drug_dictionary.tsv")}
        choices = sorted(self.aliases, key=lambda value: (-len(value), value))
        self.regex = re.compile(r"(?<!\w)(?:" + "|".join(map(re.escape, choices)) + r")(?!\w)")
        self.salts = re.compile(r"\bSEMAGLUTIDE (?:SODIUM|ACETATE)\b")

    @lru_cache(maxsize=120000)
    def identify(self, name, ingredient):
        drugname, prod_ai = normalize(name), normalize(ingredient)
        hits = {"drugname": self.regex.findall(drugname), "prod_ai": self.regex.findall(prod_ai)}
        salt = self.salts.search(drugname) or self.salts.search(prod_ai)
        found = []
        for molecule in MOLECULES:
            if salt and molecule == "semaglutide":
                continue
            aliases = [(field, alias) for field, matches in hits.items()
                       for alias in matches if self.aliases[alias] == molecule]
            if aliases:
                found.append((molecule, "+".join(sorted({field for field, _ in aliases})),
                              "+".join(sorted({alias for _, alias in aliases}))))
        compound = int(len(found) > 1 or len({normalize(v) for v in ingredient.split("\\") if normalize(v)}) > 1)
        if found:
            return found, compound, ()
        candidate = tuple(sorted(set(NEAR.findall(drugname) + NEAR.findall(prod_ai))))
        fallback = prod_ai or drugname
        if fallback in ("", "UNKNOWN", "UNKNOWN DRUG", "UNSPECIFIED", "DRUG", "PRODUCT UNKNOWN",
                        "NOS", "UNIDENTIFIED DRUG", "MULTIPLE DRUGS"):
            fallback = ""
        return [(fallback, "", "")], compound, candidate


@lru_cache(maxsize=8000)
def valid_date(raw):
    if len(raw) != 8 or not raw.isascii() or not raw.isdecimal():
        return 0
    try:
        date.fromisoformat(raw)
        return 1
    except ValueError:
        return 0


def parse():
    plan = yaml.safe_load((CONFIG / "analysis_plan.yaml").read_text())
    start, end = (plan["initial_fda_receipt"][label] for label in ("start", "end"))
    audit, counts = [], []
    deletion_sets = {}
    temp = DB.with_suffix(".building")
    temp.unlink(missing_ok=True)
    matcher = DrugMatcher()
    candidates = Counter()
    with sqlite3.connect(temp) as con:
        con.create_function("valid_date", 1, valid_date, deterministic=True)
        con.executescript(SCHEMA)
        for q in QUARTERS:
            snapshot = f"2026Q{q}"
            with ZipFile(archive("ascii", q)) as z, ZipFile(archive("xml", q)) as x:
                member = f"Deleted/DELETE26Q{q}.txt"
                delete_raw = z.read(member)
                assert delete_raw == x.read(member), member
                deleted = {int(line) for line in delete_raw.splitlines() if line.strip()}
                deletion_sets[q] = deleted
                con.executemany("INSERT OR IGNORE INTO deleted VALUES(?)", ((cid,) for cid in deleted))
                for batch in batched(rows(z, q, "DEMO", DEMO_FIELDS, audit), 20000):
                    con.executemany("INSERT INTO demo VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
                                    ((int(pid), int(cid), int(ver), snapshot, *rest)
                                     for pid, cid, ver, *rest in batch))
        counts.extend([
            ("demo_rows", con.execute("SELECT count(*) FROM demo").fetchone()[0], "All DEMO rows from both quarters"),
            ("latest_version_ties", con.execute("""
                SELECT count(*) FROM (SELECT caseid,version FROM demo GROUP BY 1,2 HAVING count(*)>1)
            """).fetchone()[0], "Repeated CASEID and CASEVERSION keys before ranking"),
            ("all_order_key_ties", con.execute("""
                SELECT count(*) FROM (SELECT caseid,version,fda_dt,pid,quarter FROM demo GROUP BY 1,2,3,4,5 HAVING count(*)>1)
            """).fetchone()[0], "Fully tied DEMO rows within a quarter"),
        ])
        assert not counts[-1][1], "Fully tied rows require inspection"
        con.executescript("""
            CREATE TABLE latest AS
            SELECT pid,caseid,version,quarter,init_fda_dt,fda_dt,event_dt,age,age_cod,sex,occp_cod,
                   reporter_country,occr_country,rept_cod
            FROM (SELECT demo.*,row_number() OVER(PARTITION BY caseid
                  ORDER BY version DESC,fda_dt DESC,pid DESC,quarter DESC) AS rn FROM demo)
            WHERE rn=1;
            CREATE UNIQUE INDEX latest_caseid ON latest(caseid);
            CREATE TABLE cases(pid INTEGER PRIMARY KEY,caseid INTEGER UNIQUE,version INTEGER,quarter TEXT,
                init_fda_dt TEXT,fda_dt TEXT,event_dt TEXT,age TEXT,age_cod TEXT,sex TEXT,occp_cod TEXT,
                reporter_country TEXT,occr_country TEXT,rept_cod TEXT);
        """)
        con.execute("""INSERT INTO cases SELECT * FROM latest WHERE caseid NOT IN (SELECT caseid FROM deleted)
                       AND valid_date(init_fda_dt) AND init_fda_dt BETWEEN ? AND ?""", (start, end))
        for label, count, note in [
            ("latest_caseids", "SELECT count(*) FROM latest", "One latest available version per CASEID"),
            ("deletion_union", "SELECT count(*) FROM deleted", "Case IDs on either quarter's deletion list"),
            ("after_deletion", "SELECT count(*) FROM latest WHERE caseid NOT IN (SELECT caseid FROM deleted)", "After deletion union"),
            ("invalid_or_missing_init_date", "SELECT count(*) FROM latest WHERE caseid NOT IN (SELECT caseid FROM deleted) AND NOT valid_date(init_fda_dt)", "Excluded unavailable first FDA dates"),
            ("eligible_initial_window", "SELECT count(*) FROM cases", "First FDA receipt 2026-04-01 through 2026-09-30"),
        ]:
            counts.append((label, con.execute(count).fetchone()[0], note))
        for q in QUARTERS:
            snapshot = f"2026Q{q}"
            selected = dict(con.execute("SELECT pid,caseid FROM cases WHERE quarter=?", (snapshot,)))
            counts.append((f"delete_q{q}", len(deletion_sets[q]), "Deletion list equals XML archive list"))
            with ZipFile(archive("ascii", q)) as z:
                for file, fields in CHILD_FIELDS.items():
                    inserts = 0
                    for batch in batched(rows(z, q, file, ("primaryid", "caseid", *fields), audit), 20000):
                        prepared, raw_targets = [], []
                        for pid_text, cid_text, *rest in batch:
                            pid, cid = int(pid_text), int(cid_text)
                            eligible = selected.get(pid) == cid
                            if pid in selected and not eligible:
                                raise ValueError(f"Unexpected CASEID mismatch in {file} {snapshot}")
                            if file == "DRUG":
                                seq, role, name, ingredient, _route, _dose_form = rest
                                matches, compound, unresolved = matcher.identify(name, ingredient)
                                if any(alias and mol == "orforglipron" for mol, _, alias in matches):
                                    raw_targets.append((snapshot, pid, cid))
                                if eligible:
                                    for mol, matched_field, alias in matches:
                                        prepared.append((pid, seq, role.upper(), name, ingredient,
                                                         mol, matched_field, compound, alias))
                                    for candidate in unresolved:
                                        candidates[(snapshot, candidate, name, ingredient)] += 1
                            elif eligible:
                                vals = tuple(v.upper() for v in rest)
                                if vals[-1] or file == "THER":
                                    prepared.append((pid, *vals))
                        con.executemany(INSERT[file], prepared)
                        con.executemany("INSERT OR IGNORE INTO raw_target VALUES(?,?,?)", raw_targets)
                        inserts += len(prepared)
                    print(snapshot, file, inserts, flush=True)
        con.executescript("""
            CREATE INDEX drug_pid ON drug(pid);
            CREATE INDEX drug_molecule ON drug(molecule,pid,role);
            CREATE INDEX reac_pt ON reac(pt,pid);
        """)
        groups = [
            ("raw_target_q2", "SELECT count(*) FROM raw_target WHERE quarter='2026Q2'", "Target-matched Q2 reports before deduplication"),
            ("raw_target_q3", "SELECT count(*) FROM raw_target WHERE quarter='2026Q3'", "Target-matched Q3 reports before deduplication"),
            ("raw_target_versions", "SELECT count(*) FROM raw_target", "Combined target-matched reports before deduplication"),
            ("target_candidate_caseids", "SELECT count(DISTINCT caseid) FROM raw_target", "Distinct CASEID across raw target hits"),
            ("target_latest_match", """SELECT count(*) FROM latest l JOIN raw_target r USING(quarter,pid,caseid)""",
             "Latest versions that still match target, before deletion and date limit"),
            ("target_latest_match_after_delete", """SELECT count(*) FROM latest l JOIN raw_target r USING(quarter,pid,caseid)
                WHERE l.caseid NOT IN (SELECT caseid FROM deleted)""", "Latest version still matches target after deletion"),
            ("target_any", "SELECT count(DISTINCT pid) FROM drug WHERE molecule='orforglipron'", "Any target role in first-receipt window"),
            ("target_ps_all", "SELECT count(DISTINCT pid) FROM drug WHERE molecule='orforglipron' AND role='PS'", "Target PS, all source types"),
            ("background_all", """SELECT count(*) FROM cases c WHERE NOT EXISTS(
                SELECT 1 FROM drug d WHERE d.pid=c.pid AND d.molecule='orforglipron')""", "No target mention, all source types"),
        ]
        for label, query, note in groups:
            counts.append((label, con.execute(query).fetchone()[0], note))
        export_drugs(con, candidates)
    temp.replace(DB)
    write_tsv(TABLES / "analysis_flow_ascii.tsv", ("stage", "n", "note"), counts)
    write_tsv(TABLES / "ascii_fields.tsv", ("quarter", "member", "rows", "columns", "field_names",
                                          "encoding", "delimiter"), audit)


def export_drugs(con, candidates):
    header = ("molecule", "role", "matched_field", "matched_aliases", "drugname", "prod_ai", "rows", "cases")
    entries = con.execute("""
        SELECT molecule,role,matched_field,matched_aliases,drugname,prod_ai,count(*),count(DISTINCT pid)
        FROM drug WHERE matched_field<>'' GROUP BY 1,2,3,4,5,6 ORDER BY 1,7 DESC,2,5,6
    """).fetchall()
    write_tsv(WORK / "drug_strings_local.tsv", header, entries)
    # The source fields can carry arbitrary verbatim text. Share only documented aliases or combinations
    # of two coded ingredient fields in the review copy, and keep complete raw strings locally.
    dictionary_tokens = {row["alias"] for row in read_tsv(CONFIG / "drug_dictionary.tsv")}
    dictionary_tokens |= {"ZEPBOUND KWIKPEN", "MOUNJARO KWIKPEN", "WEGOVY HD", "WEGOVY FLEXTOUCH", ""}
    safe = [(m,r,f,a,n,p,x,c) for m,r,f,a,n,p,x,c in entries
            if normalize(n) in dictionary_tokens and normalize(p) in dictionary_tokens]
    write_tsv(TABLES / "drug_strings.tsv", header, safe)
    write_tsv(TABLES / "drug_string_coverage.tsv", ("molecule", "scope", "exact_strings_by_role", "drug_rows"),
              ((m, scope, len(subset), sum(row[-2] for row in subset))
               for m in MOLECULES for scope, source in (("all_matched", entries), ("review_whitelist", safe))
               for subset in ([row for row in source if row[0] == m],)))
    write_tsv(WORK / "unresolved_drug_names_local.tsv",
              ("quarter", "candidate_token", "drugname", "prod_ai", "rows"),
              ((*key, n) for key, n in sorted(candidates.items())))
    unresolved = Counter()
    for (snapshot, token, _, _), n in candidates.items():
        unresolved[(snapshot, token)] += n
    write_tsv(TABLES / "unresolved_drug_names.tsv", ("quarter", "candidate_token", "rows"),
              ((*key, n) for key, n in sorted(unresolved.items())))
    roles = con.execute("""
        WITH distinct_roles AS (
          SELECT DISTINCT molecule,pid,role FROM drug WHERE matched_field<>'' ORDER BY molecule,pid,role
        ), combos AS (
          SELECT molecule,pid,group_concat(CASE WHEN role='' THEN 'missing' ELSE role END,'+') AS roles
          FROM distinct_roles GROUP BY molecule,pid
        )
        SELECT molecule,roles,count(*) FROM combos GROUP BY 1,2 ORDER BY 1,3 DESC,2
    """).fetchall()
    write_tsv(TABLES / "drug_roles.tsv", ("molecule", "role_combination", "cases"), roles)


if __name__ == "__main__":
    validate_inputs()
    parse()
