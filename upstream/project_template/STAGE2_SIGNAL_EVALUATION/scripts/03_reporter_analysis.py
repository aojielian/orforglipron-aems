#!/usr/bin/env python3
"""Reporter composition and first-receipt quarter sensitivity for Stage 2.

Only aggregate rows leave the SQLite reader.  The Stage 1 database is opened
read-only and never mutated.  Statsmodels StratifiedTable implements the
Robins-Breslow-Greenland variance and no-continuity-correction MH test.
"""
from __future__ import annotations

import csv
import hashlib
import math
import sqlite3
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.special import log_ndtr
from statsmodels.stats.contingency_tables import StratifiedTable

ROOT = Path(__file__).resolve().parents[1]
DB = ROOT.parent / "STAGE1_ANALYSIS/work/analysis.sqlite"
OUT = ROOT / "tables"
ENDPOINTS = ["NAUSEA", "VOMITING", "DIARRHOEA", "CONSTIPATION", "DEHYDRATION", "ACUTE KIDNEY INJURY"]
DISPLAY = dict(zip(ENDPOINTS, ["Nausea", "Vomiting", "Diarrhoea", "Constipation", "Dehydration", "Acute kidney injury"]))
WEIGHT_TERMS = {"OBESITY", "OVERWEIGHT", "WEIGHT CONTROL", "WEIGHT MANAGEMENT", "MORBID OBESITY"}
MAPPING = {"CN": "consumer", "MD": "known_hcp", "PH": "known_hcp", "OT": "known_hcp",
           "LW": "lawyer", "HP": "hp_unconfirmed"}


def write_tsv(path: Path, fields, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def fmt(x, digits=8):
    if x is None or not math.isfinite(float(x)):
        return "NA"
    return f"{float(x):.{digits}g}"


def fmt_p(value, log_value=None):
    if log_value is not None and math.isfinite(log_value):
        if log_value < -700:
            return f"{math.exp(log_value - math.floor(log_value / math.log(10)) * math.log(10)):.6g}e{math.floor(log_value / math.log(10))}"
        return f"{math.exp(log_value):.8g}"
    if value is None or not math.isfinite(float(value)):
        return "NA"
    return f"{float(value):.8g}"


def category(code):
    return MAPPING.get((code or "").strip().upper(), "other_unknown")


def bh_log(log_pvals, family_size=12):
    """Benjamini-Hochberg in log space; family size is fixed by protocol."""
    valid = sorted((float(p), i) for i, p in enumerate(log_pvals)
                   if p is not None and math.isfinite(float(p)))
    out = [None] * len(log_pvals)
    running = 0.0  # log(1)
    for rank, (logp, i) in reversed(list(enumerate(valid, 1))):
        running = min(running, logp + math.log(family_size / rank))
        out[i] = min(0.0, running)
    return out


def extract():
    """Return one row per eligible selected PID and molecule membership."""
    with sqlite3.connect(f"file:{DB}?mode=ro", uri=True) as con:
        case_rows = con.execute("""
            SELECT c.pid,c.quarter,c.init_fda_dt,c.occp_cod
            FROM cases c JOIN source s USING(pid)
            WHERE s.reporttype='1' AND c.init_fda_dt BETWEEN '20260401' AND '20260930'
        """).fetchall()
        pids = {int(r[0]) for r in case_rows}
        drugs = defaultdict(list)
        for row in con.execute("""SELECT pid,seq,role,molecule,compound FROM drug
                                 WHERE molecule IN ('orforglipron','semaglutide','tirzepatide')"""):
            drugs[int(row[0])].append({"seq": row[1] or "", "role": (row[2] or "").upper(),
                                       "molecule": (row[3] or "").lower(), "compound": int(row[4] or 0)})
        inds = defaultdict(set)
        for row in con.execute("SELECT pid,seq,pt FROM indi"):
            inds[(int(row[0]), row[1] or "")].add((row[2] or "").upper())
        events = defaultdict(set)
        for row in con.execute("SELECT pid,pt FROM reac"):
            events[int(row[0])].add((row[1] or "").upper())
    rows = {}
    for pid, quarter, receipt, occp in case_rows:
        ds = drugs.get(int(pid), [])
        roles = defaultdict(set)
        for d in ds:
            if d["molecule"] in {"orforglipron", "semaglutide", "tirzepatide"}:
                roles[d["molecule"]].add(d["role"])
        own_weight = {}
        for mol in ("orforglipron", "semaglutide", "tirzepatide"):
            own_weight[mol] = any(d["molecule"] == mol and d["role"] == "PS" and
                                  bool(inds[(int(pid), d["seq"])] & WEIGHT_TERMS) for d in ds)
        rows[int(pid)] = {"pid": int(pid), "quarter": "Q2" if str(receipt)[:6] in {"202604", "202605", "202606"} else "Q3",
                          "reporter_code": (occp or "").upper(), "reporter_category": category(occp),
                          "events": events[int(pid)], "roles": dict(roles), "weight": own_weight}
    return rows


def members(rows, molecule, weight=False):
    """Pairwise, non-overlapping target/comparator member sets."""
    target, comparator = set(), set()
    for pid, row in rows.items():
        roles = row["roles"]
        if weight:
            t_ok = row["weight"]["orforglipron"]
            c_ok = row["weight"][molecule]
        else:
            t_ok = "PS" in roles.get("orforglipron", set())
            c_ok = "PS" in roles.get(molecule, set())
        if t_ok and molecule not in roles:
            target.add(pid)
        if c_ok and "orforglipron" not in roles:
            comparator.add(pid)
    return target, comparator


def cells(rows, target, comparator, pt, strata):
    out = []
    for key in strata:
        t = [pid for pid in target if key(rows[pid])]
        c = [pid for pid in comparator if key(rows[pid])]
        a = sum(pt in rows[pid]["events"] for pid in t)
        ce = sum(pt in rows[pid]["events"] for pid in c)
        out.append({"stratum": str(key(rows[next(iter(t or c))])) if (t or c) else "", "a": a, "b": len(t)-a,
                    "c": ce, "d": len(c)-ce, "n_stratum": len(t)+len(c), "n_target_stratum": len(t),
                    "n_comparator_stratum": len(c), "usable": int(bool(t) and bool(c))})
    return out


def estimate(cell_rows):
    usable = [r for r in cell_rows if r["usable"]]
    if not usable:
        return {"ror": None, "ci_low": None, "ci_high": None, "p": None, "mh_strata": 0,
                "sum_ad_over_n": None, "sum_bc_over_n": None, "status": "NOT_ESTIMABLE"}
    arr = np.asarray([[[r["a"], r["b"]], [r["c"], r["d"]]] for r in usable], dtype=float).transpose(1, 2, 0)
    try:
        st = StratifiedTable(arr, shift_zeros=False)
        ror = float(st.oddsratio_pooled)
        low, high = map(float, st.oddsratio_pooled_confint())
        test = st.test_null_odds(correction=False)
        statistic = float(test.statistic)
        # For df=1, chi-square survival = 2*Phi(-sqrt(statistic)).
        # log_ndtr retains finite scientific-notation values below float p.
        logp = math.log(2.0) + float(log_ndtr(-math.sqrt(statistic)))
        p = math.exp(logp) if logp > -745 else 0.0
        ad = float(np.sum(arr[0, 0, :] * arr[1, 1, :] / arr.sum(axis=(0, 1))))
        bc = float(np.sum(arr[0, 1, :] * arr[1, 0, :] / arr.sum(axis=(0, 1))))
        if not all(math.isfinite(v) for v in (ror, low, high)) or not math.isfinite(logp):
            raise FloatingPointError
        status = "PASS"
    except Exception:
        ror = low = high = p = ad = bc = logp = None
        status = "NOT_ESTIMABLE"
    return {"ror": ror, "ci_low": low, "ci_high": high, "p": p, "mh_strata": len(usable),
            "sum_ad_over_n": ad, "sum_bc_over_n": bc, "log_p": logp, "status": status}


def unstratified(cell_rows):
    if not cell_rows:
        return estimate([])
    return estimate([{"a": sum(r["a"] for r in cell_rows), "b": sum(r["b"] for r in cell_rows),
                      "c": sum(r["c"] for r in cell_rows), "d": sum(r["d"] for r in cell_rows),
                      "n_stratum": sum(r["n_stratum"] for r in cell_rows), "n_target_stratum": sum(r["n_target_stratum"] for r in cell_rows),
                      "n_comparator_stratum": sum(r["n_comparator_stratum"] for r in cell_rows), "usable": 1}])


def run():
    rows = extract()
    raw, strata_out, summary = [], [], []
    all_summary_refs = []
    for population, weight in (("original_spontaneous_ps", False), ("weight_management", True)):
        for comparison in ("semaglutide", "tirzepatide"):
            target, comparator = members(rows, comparison, weight)
            strata_defs = {
                "reporter_category_quarter": lambda r: True,
                "consumer_quarter": lambda r: r["reporter_category"] == "consumer",
                "q2": lambda r: r["quarter"] == "Q2",
                "q3": lambda r: r["quarter"] == "Q3",
            }
            for pt in ENDPOINTS:
                base = []
                for quarter in ("Q2", "Q3"):
                    for cat in ("consumer", "known_hcp", "lawyer", "hp_unconfirmed", "other_unknown"):
                        t = [pid for pid in target if rows[pid]["quarter"] == quarter and rows[pid]["reporter_category"] == cat]
                        c = [pid for pid in comparator if rows[pid]["quarter"] == quarter and rows[pid]["reporter_category"] == cat]
                        a = sum(pt in rows[pid]["events"] for pid in t); ce = sum(pt in rows[pid]["events"] for pid in c)
                        base.append({"population": population, "comparison": comparison, "pt": DISPLAY[pt], "pt_key": pt,
                                     "reporter_category": cat, "quarter": quarter, "stratum": cat+"/"+quarter,
                                     "a": a, "b": len(t)-a, "c": ce, "d": len(c)-ce, "n_stratum": len(t)+len(c),
                                     "n_target_stratum": len(t), "n_comparator_stratum": len(c),
                                     "usable": int(bool(t) and bool(c))})
                raw.extend(base)
                for scheme, predicate in strata_defs.items():
                    if scheme == "reporter_category_quarter": cell = base
                    elif scheme == "consumer_quarter": cell = [r for r in base if r["reporter_category"] == "consumer"]
                    elif scheme == "q2": cell = [r for r in base if r["quarter"] == "Q2"]
                    else: cell = [r for r in base if r["quarter"] == "Q3"]
                    est = estimate(cell)
                    all_summary_refs.append((population, scheme, comparison, DISPLAY[pt], est, cell, target, comparator))
                # raw total and each quarter are reported as descriptive estimates.
                for scheme, selected in (("raw_overall", base), ("raw_q2", [r for r in base if r["quarter"] == "Q2"]),
                                         ("raw_q3", [r for r in base if r["quarter"] == "Q3"])):
                    est = unstratified(selected)
                    all_summary_refs.append((population, scheme, comparison, DISPLAY[pt], est, selected, target, comparator))
    # q values are within population x plan 12-test families. This includes both active comparisons.
    for population, scheme, comparison, pt, est, cell, target, comparator in all_summary_refs:
        summary.append({"population": population, "estimation_plan": scheme, "comparison": comparison, "pt": pt,
                        "a": sum(r["a"] for r in cell), "b": sum(r["b"] for r in cell), "c": sum(r["c"] for r in cell), "d": sum(r["d"] for r in cell),
                        # n_target/n_comparator are the analysis-arm denominators for
                        # the selected scheme; full cohort sizes are explicit too.
                        "n_target": sum(r["a"] + r["b"] for r in cell),
                        "n_comparator": sum(r["c"] + r["d"] for r in cell),
                        "n_target_full": len(target), "n_comparator_full": len(comparator),
                        "mh_strata": est["mh_strata"],
                        "ror_mh": fmt(est["ror"]), "ci_low": fmt(est["ci_low"]), "ci_high": fmt(est["ci_high"]), "p_cmh": fmt_p(est["p"], est.get("log_p")),
                        "q_bh_12": "", "status": est["status"], "target_reports": len(target), "comparator_reports": len(comparator),
                        "_log_p": est.get("log_p")})
    groups = defaultdict(list)
    for i, r in enumerate(summary):
        if r["estimation_plan"] in {"reporter_category_quarter", "consumer_quarter", "q2", "q3", "raw_overall", "raw_q2", "raw_q3"}:
            groups[(r["population"], r["estimation_plan"])].append(i)
    for ix in groups.values():
        qs = bh_log([summary[i]["_log_p"] for i in ix], family_size=12)
        for i, qlog in zip(ix, qs):
            summary[i]["q_bh_12"] = fmt_p(None, qlog)
    for r in summary:
        r.pop("_log_p", None)
    raw_fields = ["population","comparison","pt","pt_key","reporter_category","quarter","stratum","a","b","c","d","n_stratum","n_target_stratum","n_comparator_stratum","usable"]
    summary_fields = ["population","estimation_plan","comparison","pt","a","b","c","d","n_target","n_comparator","n_target_full","n_comparator_full","mh_strata","ror_mh","ci_low","ci_high","p_cmh","q_bh_12","status","target_reports","comparator_reports"]
    write_tsv(OUT / "reporter_strata_cells.tsv", raw_fields, raw)
    write_tsv(OUT / "reporter_mh_summary.tsv", summary_fields, summary)
    # Aggregate composition counts and stage-1 denominator benchmarks.
    comp_rows = []
    for population, weight in (("original_spontaneous_ps", False), ("weight_management", True)):
        for comparison in ("semaglutide", "tirzepatide"):
            t, c = members(rows, comparison, weight)
            for arm, ids in (("target", t), ("comparator", c)):
                for quarter in ("Q2", "Q3"):
                    for cat in ("consumer", "known_hcp", "lawyer", "hp_unconfirmed", "other_unknown"):
                        n = sum(rows[pid]["quarter"] == quarter and rows[pid]["reporter_category"] == cat for pid in ids)
                        comp_rows.append({"population": population, "comparison": comparison, "arm": arm, "quarter": quarter,
                                          "reporter_category": cat, "n": n, "denominator": sum(rows[pid]["quarter"] == quarter for pid in ids),
                                          "percent": fmt(100*n/max(1,sum(rows[pid]["quarter"] == quarter for pid in ids)), 8)})
    write_tsv(OUT / "reporter_composition.tsv", list(comp_rows[0]), comp_rows)
    # independent provenance and software version stamp
    (ROOT / "provenance" / "reporter_db_sha256.txt").write_text(hashlib.sha256(DB.read_bytes()).hexdigest()+"  "+str(DB)+"\n")
    print("reporter rows", len(rows), "summary", len(summary), "strata", len(raw))


if __name__ == "__main__":
    run()
