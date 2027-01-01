#!/usr/bin/env python3
"""Audit/report the prespecified sensitivity results written by 04_disproportionality.

The numerical calculations are centralized in script 04 so every branch shares
the same endpoint ordering, Fisher test, ROR correction and BH implementation.
This entry point performs a bounded structural check and emits an aggregate
summary for the review bundle.
"""
from __future__ import annotations
import argparse, csv
from collections import defaultdict
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
EXPECTED={"all_type_ps","spontaneous_psss","spontaneous_unique_molecule","us_occurrence","q2","q3","spontaneous_plus_unknown","weight_management"}

def main():
    ap=argparse.ArgumentParser(); ap.add_argument("--input",default=str(ROOT/"tables"/"sensitivity_all.tsv")); ap.add_argument("--output",default=str(ROOT/"tables"/"sensitivity_summary.tsv")); args=ap.parse_args()
    p=Path(args.input); rows=[]
    if p.exists():
        with p.open() as f: rows=list(csv.DictReader(f,delimiter="\t"))
    by=defaultdict(list)
    for r in rows: by[r.get("analysis_set","")].append(r)
    out=[]
    for scen in sorted(set(by)|EXPECTED):
        rr=by.get(scen,[]); out.append({"analysis_set":scen,"rows":len(rr),"endpoint_count":len({r.get('pt') for r in rr}),"comparisons":",".join(sorted({r.get('comparison') for r in rr})),"signal_count":sum(r.get("signal")=="PASS" for r in rr),"sparse_count":sum(r.get("sparse")=="1" for r in rr),"zero_cell_count":sum(r.get("zero_cell")=="1" for r in rr),"six_pt_complete":"1" if len(rr)>=6 and len({r.get('pt') for r in rr})==6 else "0"})
    Path(args.output).parent.mkdir(parents=True,exist_ok=True)
    with Path(args.output).open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(out[0]),delimiter="\t",lineterminator="\n"); w.writeheader(); w.writerows(out)
    missing=EXPECTED-set(by)
    if missing: raise SystemExit("Missing sensitivity scenarios: "+",".join(sorted(missing)))

if __name__=="__main__": main()
