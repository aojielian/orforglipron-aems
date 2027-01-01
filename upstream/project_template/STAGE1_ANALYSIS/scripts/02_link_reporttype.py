"""Stream v2.1 ICSR exports, then assign source using exact case/version/quarter."""
import argparse
import sqlite3
from collections import Counter
from zipfile import ZipFile

from lxml import etree

from common import DB, MOLECULES, QUARTERS, TABLES, WORK, archive, write_tsv

XML_DB = WORK / "xml.sqlite"
FIELDS = ("safetyreportid", "safetyreportversion", "reporttype", "receivedate",
          "receiptdate", "serious", "occurcountry")


def ingest():
    temp = XML_DB.with_suffix(".building")
    temp.unlink(missing_ok=True)
    with sqlite3.connect(temp) as con:
        con.execute("""CREATE TABLE xml(quarter TEXT,caseid INTEGER,version INTEGER,reporttype TEXT,
                        initial_date TEXT,latest_date TEXT,serious TEXT,occr_country TEXT)""")
        audit = []
        for q in QUARTERS:
            with ZipFile(archive("xml", q)) as z:
                members = sorted(n for n in z.namelist() if n.lower().endswith(".xml"))
                assert len(members) == 3, members
                for name in members:
                    rows = []
                    c = Counter()
                    with z.open(name) as stream:
                        parser = etree.iterparse(stream, events=("end",), tag="{*}safetyreport",
                                                  load_dtd=False, no_network=True,
                                                  resolve_entities=False, recover=False)
                        for _, node in parser:
                            values = {}
                            for child in node:
                                if isinstance(child.tag, str):
                                    tag = etree.QName(child).localname
                                    if tag in FIELDS:
                                        if tag in values:
                                            raise ValueError(f"Duplicate field {tag} in {name}")
                                        values[tag] = (child.text or "").strip()
                            c["records"] += 1
                            cid, ver = (values.get(k, "") for k in FIELDS[:2])
                            if cid.isascii() and cid.isdecimal() and ver.isascii() and ver.isdecimal():
                                rows.append((f"2026Q{q}", int(cid), int(ver),
                                             *(values.get(k, "") for k in FIELDS[2:])))
                            else:
                                c["invalid_key"] += 1
                            reporttype = values.get("reporttype", "")
                            c[reporttype if reporttype in ("1", "2", "3", "4") else "missing_or_invalid"] += 1
                            node.clear()
                            parent = node.getparent()
                            while node.getprevious() is not None:
                                del parent[0]
                            if len(rows) >= 20000:
                                con.executemany("INSERT INTO xml VALUES(?,?,?,?,?,?,?,?)", rows)
                                rows.clear()
                        assert etree.QName(parser.root).localname == "ichicsr"
                    con.executemany("INSERT INTO xml VALUES(?,?,?,?,?,?,?,?)", rows)
                    audit.append((f"2026Q{q}", name, *(c[k] for k in (
                        "records", "invalid_key", "1", "2", "3", "4", "missing_or_invalid"))))
                    print(name, c["records"], flush=True)
        con.execute("CREATE INDEX xml_keys ON xml(caseid,version,quarter)")
    temp.replace(XML_DB)
    write_tsv(TABLES / "xml_members.tsv",
              ("quarter", "member", "records", "invalid_key", "spontaneous", "study", "other",
               "unknown_4", "missing_or_invalid"), audit)


def join():
    with sqlite3.connect(DB) as con:
        con.execute("ATTACH DATABASE ? AS x", (str(XML_DB),))
        con.executescript("""
            DROP TABLE IF EXISTS source;
            DROP TABLE IF EXISTS xml_audit;
            CREATE TABLE xml_audit AS
            SELECT c.pid, COUNT(x.caseid) AS same_snapshot_key_count,
                   COUNT(DISTINCT x.reporttype) AS distinct_source_values,
                   MIN(x.reporttype) AS candidate_type,
                   CASE WHEN count(DISTINCT x.serious)=1 THEN min(x.serious) END AS candidate_serious,
                   SUM(CASE WHEN x.caseid IS NOT NULL AND x.initial_date=c.init_fda_dt THEN 1 ELSE 0 END) AS initial_match,
                   SUM(CASE WHEN x.caseid IS NOT NULL AND x.latest_date=c.fda_dt THEN 1 ELSE 0 END) AS latest_match,
                   SUM(CASE WHEN x.caseid IS NOT NULL AND x.occr_country=c.occr_country THEN 1 ELSE 0 END) AS country_match,
                   CASE WHEN COUNT(x.caseid)=0 THEN EXISTS(
                     SELECT 1 FROM x.xml y WHERE y.caseid=c.caseid AND y.quarter=c.quarter
                   ) ELSE 0 END AS other_version_same_snapshot,
                   CASE WHEN COUNT(x.caseid)=0 THEN EXISTS(
                     SELECT 1 FROM x.xml y WHERE y.caseid=c.caseid AND y.version=c.version
                   ) ELSE 0 END AS same_version_other_snapshot
            FROM cases c LEFT JOIN x.xml x ON x.caseid=c.caseid AND x.version=c.version
             AND x.quarter=c.quarter GROUP BY c.pid;
            CREATE UNIQUE INDEX xml_audit_pid ON xml_audit(pid);
            CREATE TABLE source(pid INTEGER PRIMARY KEY,reporttype TEXT,status TEXT,xml_serious TEXT);
            INSERT INTO source
            WITH classified AS (
              SELECT *, CASE
                WHEN same_snapshot_key_count=0 AND other_version_same_snapshot THEN 'version_conflict'
                WHEN same_snapshot_key_count=0 AND same_version_other_snapshot THEN 'version_only_other_snapshot'
                WHEN same_snapshot_key_count=0 THEN 'case_version_missing'
                WHEN distinct_source_values>1 THEN 'conflicting_source'
                WHEN initial_match=0 OR latest_match=0 THEN 'date_conflict'
                ELSE 'linked_exact'
              END AS link_status FROM xml_audit
            )
            SELECT pid, CASE WHEN link_status='linked_exact' AND candidate_type IN ('1','2','3','4')
                             THEN candidate_type END,
                   link_status, CASE WHEN link_status='linked_exact' THEN candidate_serious END
            FROM classified;
            CREATE INDEX source_type ON source(reporttype,pid);
        """)
        tables = {"all_eligible": "1=1",
                  "background_any_non_target": "NOT EXISTS(SELECT 1 FROM drug d WHERE d.pid=c.pid AND d.molecule='orforglipron')"}
        for molecule in MOLECULES:
            for suffix, role in [("any", ""), ("ps", " AND d.role='PS'")]:
                tables[f"{molecule}_{suffix}"] = (
                    f"EXISTS(SELECT 1 FROM drug d WHERE d.pid=c.pid AND d.molecule='{molecule}'{role})"
                )
        result = []
        for group, condition in tables.items():
            for grouping, quarter in [("c.quarter", "c.quarter"), ("1+1", "'All'")]:
                records = con.execute(f"""
                    SELECT {quarter}, s.status,coalesce(s.reporttype,'missing'),count(*),
                           sum(a.same_snapshot_key_count>0),sum(a.same_snapshot_key_count>1),
                           sum(a.initial_match>0),sum(a.latest_match>0),sum(a.country_match>0)
                    FROM cases c JOIN source s USING(pid) JOIN xml_audit a USING(pid)
                    WHERE {condition} GROUP BY {grouping},s.status,s.reporttype
                    ORDER BY {quarter},s.status,s.reporttype
                """)
                result.extend((group, *row) for row in records)
        write_tsv(TABLES / "xml_linkage_quality.tsv",
                  ("group", "snapshot", "status", "reporttype", "n", "exact_version_key",
                   "duplicate_exact_key", "first_date_agrees", "latest_date_agrees", "country_agrees"),
                  result)
        counts = con.execute("SELECT status,coalesce(reporttype,'missing'),count(*) FROM source GROUP BY 1,2").fetchall()
        print("XML linkage", counts, flush=True)
        assert con.execute("SELECT (SELECT count(*) FROM source)=(SELECT count(*) FROM cases)").fetchone()[0]


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("phase", choices=("ingest", "join"))
    args = ap.parse_args()
    (ingest if args.phase == "ingest" else join)()
