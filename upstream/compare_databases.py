#!/usr/bin/env python3
"""Local-only equality audit against a separately held frozen project, without exporting rows."""
import argparse
import csv
from contextlib import closing
import hashlib
import json
from pathlib import Path
import sqlite3

DB = Path("STAGE1_ANALYSIS/work/analysis.sqlite")
S4 = Path("STAGE4_TARGETED_REVISION/local_only/fields_xml_selected_for_route.json")
S5 = Path("stage5_targeted_supplement/run_20261120_132031/local_only/formulation_membership.tsv")
TABLES = ("demo","deleted","latest","cases","drug","reac","outc","indi","ther","rpsr",
          "raw_target","xml_audit","source")
PK = {"reac":"pid,pt","outc":"pid,code","indi":"pid,seq,pt","ther":"pid,seq,start_dt",
      "rpsr":"pid,code","raw_target":"quarter,pid,caseid"}


def sha(p):
    with p.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read_only(path):
    return sqlite3.connect(path.as_uri() + "?mode=ro&immutable=1", uri=True)


def compare_table(origin, copy, table):
    one = origin.execute(f"PRAGMA table_info({table})").fetchall()
    two = copy.execute(f"PRAGMA table_info({table})").fetchall()
    assert one and one==two, "Column metadata mismatch in " + table
    order = PK.get(table,"rowid")
    query = f"SELECT * FROM {table} ORDER BY {order}"
    old, new = origin.execute(query), copy.execute(query)
    counters = [0,0,0]
    while True:
        left, right = old.fetchmany(4096),new.fetchmany(4096)
        if not (left or right):
            break
        counters[0] += len(left)
        counters[1] += len(right)
        if left != right:
            counters[2] += abs(len(left)-len(right)) + sum(a!=b for a,b in zip(left,right))
    return counters


def compare_membership(old, new):
    with old.open(newline="", encoding="utf-8") as left, new.open(newline="", encoding="utf-8") as right:
        a = {row["pid"]:row["formulation"] for row in csv.DictReader(left, delimiter="\t")}
        b = {row["pid"]:row["formulation"] for row in csv.DictReader(right, delimiter="\t")}
    return [len(a), len(b), sum(a.get(i)!=b.get(i) for i in set(a)|set(b))]


def compare_xml(old, new):
    a = json.loads(old.read_text())
    b = json.loads(new.read_text())
    return [len(a),len(b),sum(a.get(key)!=b.get(key) for key in set(a)|set(b))]


def verify(original, rebuilt, out):
    if original==rebuilt:
        raise ValueError("Supply two distinct read-only source trees.")
    if out.exists() or not out.parent.is_dir():
        raise ValueError("Choose a new aggregate audit file.")
    keys = ["table_or_cache","frozen_rows","rebuilt_rows","row_mismatches","status"]
    rows = []
    with closing(read_only(original/DB)) as left, closing(read_only(rebuilt/DB)) as right:
        for table in TABLES:
            result = compare_table(left,right,table)
            rows.append([table,*result,"PASS" if result[-1]==0 else "FAIL"])
            print(table,*result,flush=True)
        for label, conn in (("frozen",left),("rebuilt",right)):
            stats = conn.execute("SELECT count(*) FROM sqlite_schema WHERE name='sqlite_stat1'").fetchone()[0]
            n = conn.execute("SELECT count(*) FROM sqlite_stat1").fetchone()[0] if stats else 0
            print(label, "sqlite_stat1 rows", n, flush=True)
    for label, path, check in (("xml_selected_fields",S4,compare_xml),("formulation_membership",S5,compare_membership)):
        if (original/path).is_file() and (rebuilt/path).is_file():
            result = check(original/path,rebuilt/path)
            rows.append([label,*result,"PASS" if not result[-1] else "FAIL"])
            print(label,*result,flush=True)
        else:
            rows.append([label,"NA","NA","NA","NOT_AVAILABLE"])
    with out.open("x", encoding="utf-8", newline="") as f:
        writer = csv.writer(f,delimiter="\t",lineterminator="\n")
        writer.writerow(keys)
        writer.writerows(rows)
    for path in (DB, S4, S5):
        if (original/path).is_file() and (rebuilt/path).is_file():
            print(path.name, "frozen_sha256", sha(original/path), "rebuilt_sha256",sha(rebuilt/path),flush=True)
    if any(row[-1]=="FAIL" for row in rows):
        raise SystemExit("Discrepancy in ordered report values. Check physical row order before interpretation.")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--frozen-root",type=Path,required=True)
    ap.add_argument("--rebuilt-root",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True)
    opts=ap.parse_args()
    verify(opts.frozen_root.resolve(), opts.rebuilt_root.resolve(),opts.out.resolve())
