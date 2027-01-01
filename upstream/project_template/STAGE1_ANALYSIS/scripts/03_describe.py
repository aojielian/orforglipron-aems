#!/usr/bin/env python3
"""Aggregate cohort descriptions and frequency tables from the frozen SQLite DB."""
from __future__ import annotations
import argparse
import csv
import sqlite3
from pathlib import Path
from common import CONFIG, read_tsv

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "tables"

def weight_indications():
    return [r["pt"] for r in read_tsv(CONFIG / "indication_dictionary.tsv")
            if r["category"] == "weight_management"]


def base_sql(spontaneous=True):
    query = "SELECT c.* FROM cases c JOIN source s USING(pid) WHERE 1=1"
    return query + (" AND s.reporttype='1'" if spontaneous else "")


def cohort_sql(name, spontaneous=True, indication=False):
    base = base_sql(spontaneous)
    if name == "background":
        return base + """ AND NOT EXISTS (
            SELECT 1 FROM drug x WHERE x.pid=c.pid AND x.molecule='orforglipron')"""
    molecule, mode = name.split("_")
    if molecule not in ("orforglipron", "semaglutide", "tirzepatide"):
        raise ValueError(name)
    role = "d.role IN ('PS','SS')" if mode == "psss" else "d.role='PS'"
    extra = ""
    if mode == "unique":
        extra = f""" AND NOT EXISTS (
            SELECT 1 FROM drug x WHERE x.pid=c.pid AND x.role IN ('PS','SS')
            AND (x.molecule <> '{molecule}' OR x.compound=1))"""
    ind = ""
    if indication:
        terms = ",".join("'" + pt.replace("'", "''") + "'" for pt in weight_indications())
        ind = f""" AND EXISTS (SELECT 1 FROM indi i WHERE i.pid=d.pid
            AND d.seq<>'' AND i.seq=d.seq AND i.pt IN ({terms}))"""
    return base + f""" AND EXISTS (
        SELECT 1 FROM drug d WHERE d.pid=c.pid AND d.molecule='{molecule}'
        AND {role}{ind}){extra}"""


def write_rows(path, rows, fields):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter="\t",lineterminator="\n"); w.writeheader(); w.writerows(rows)

def count(con, sql): return int(con.execute(f"SELECT count(*) FROM ({sql})").fetchone()[0])

def frequency(con, sql, field):
    return con.execute(f"SELECT COALESCE(NULLIF(TRIM({field}),''),'UNKNOWN') AS value,count(*) AS n FROM ({sql}) GROUP BY 1 ORDER BY n DESC,value").fetchall()

def main():
    ap=argparse.ArgumentParser(); ap.add_argument("--db", default=str(ROOT/"work"/"analysis.sqlite")); args=ap.parse_args()
    con=sqlite3.connect(args.db); con.row_factory=sqlite3.Row
    groups = {
        "target_alltype_ps": cohort_sql("orforglipron_ps",False),
        "target_spontaneous_ps": cohort_sql("orforglipron_ps",True),
        "background_alltype": cohort_sql("background",False),
        "background_spontaneous": cohort_sql("background",True),
        "semaglutide_spontaneous_ps": cohort_sql("semaglutide_ps",True),
        "tirzepatide_spontaneous_ps": cohort_sql("tirzepatide_ps",True),
        "target_spontaneous_psss": cohort_sql("orforglipron_psss",True),
        "target_spontaneous_unique": cohort_sql("orforglipron_unique",True),
    }
    chars, miss, months, allpts = [], [], [], []
    variables = {"reporter_country":"reporter_country","occurrence_country":"occr_country","reporter_qualification":"occp_cod","sex":"sex","age_code":"age_cod"}
    for name,sql in groups.items():
        n=count(con,sql)
        if n==0: continue
        for var,col in variables.items():
            for r in frequency(con,sql,col):
                chars.append({"analysis_set":name,"variable":var,"category":r["value"],"n":int(r["n"]),"denominator":n,"percent":f"{100*int(r['n'])/n:.4f}"})
            obs=int(con.execute(f"SELECT count(*) FROM ({sql}) WHERE NULLIF(TRIM({col}),'') IS NOT NULL").fetchone()[0])
            miss.append({"analysis_set":name,"variable":var,"observed":obs,"missing_or_unknown":n-obs,"denominator":n,"missing_percent":f"{100*(n-obs)/n:.4f}"})
        # Age itself is retained as a raw category and no imputation is performed.
        for r in con.execute(f"SELECT substr(init_fda_dt,1,6) month,count(*) n FROM ({sql}) GROUP BY 1 ORDER BY 1"):
            months.append({"analysis_set":name,"comparison":name,"month":r["month"] or "UNKNOWN","n":int(r["n"])})
        for r in con.execute(f"SELECT r.pt pt,count(DISTINCT r.pid) n FROM reac r JOIN ({sql}) x ON x.pid=r.pid GROUP BY r.pt ORDER BY n DESC,pt"):
            allpts.append({"analysis_set":name,"pt":r["pt"],"n":int(r["n"]),"denominator":n})
        # Outcome codes are reported as counts of reports, with overlap retained.
        for typ,cond in [("serious","upper(o.code) IN ('DE','LT','HO','DS','CA','RI','OT')"),("death","upper(o.code)='DE'")]:
            nout=int(con.execute(f"SELECT count(DISTINCT x.pid) FROM ({sql}) x JOIN outc o ON o.pid=x.pid WHERE {cond}").fetchone()[0])
            chars.append({"analysis_set":name,"variable":"outcome","category":typ,"n":nout,"denominator":n,"percent":f"{100*nout/n:.4f}"})
    # Keep complete frequency table while marking first 15 by rank.
    rank={}
    for row in allpts:
        k=row["analysis_set"]; rank[k]=rank.get(k,0)+1; row["top15"]="1" if rank[k]<=15 else "0"
    write_rows(OUT/"cohort_characteristics.tsv",chars,["analysis_set","variable","category","n","denominator","percent"])
    write_rows(OUT/"missingness.tsv",miss,["analysis_set","variable","observed","missing_or_unknown","denominator","missing_percent"])
    write_rows(OUT/"monthly_counts.tsv",months,["analysis_set","comparison","month","n"])
    write_rows(OUT/"all_pt_frequency.tsv",allpts,["analysis_set","pt","n","denominator","top15"])
    con.close()

if __name__ == "__main__": main()
