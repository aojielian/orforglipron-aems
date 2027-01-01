#!/usr/bin/env python3
"""Replay the JEI R5 aggregate analyses and document historical family boundaries.

Default mode reads a local submission workbook and frozen tables. The --aggregate
option accepts only aggregate tables, without a workbook or a study database.
All new files are written only to a fresh output directory.
"""
from __future__ import annotations
import argparse
import csv
from collections import Counter, defaultdict
from datetime import datetime, timezone
from decimal import Decimal
from functools import lru_cache
from hashlib import file_digest
import json
import math
from pathlib import Path
from statistics import NormalDist
import sys

import numpy as np
from scipy import special
from scipy.stats import beta

Z = NormalDist().inv_cdf(0.975)
LN10 = math.log(10)
PT = {"NAUSEA", "VOMITING", "DIARRHOEA", "CONSTIPATION", "DEHYDRATION", "ACUTE KIDNEY INJURY"}
CORE = {"NAUSEA", "CONSTIPATION"}
DRUGS = {"semaglutide", "tirzepatide"}
ALL = "original_spontaneous_ps"
WM = "weight_management"
P1 = Path("STAGE1_ANALYSIS/tables")
P2 = Path("STAGE2_SIGNAL_EVALUATION/tables")
P3 = Path("STAGE3_CASE_BAYES/tables")
P4 = Path("STAGE4_TARGETED_REVISION")
P5 = Path("stage5_targeted_supplement/run_20261120_132031")
R2 = Path("ORFORGLIPRON_Article_Draft_R2_Package/Supplementary_tables")
MISSING = ("", "NA", None)
AGGREGATE = ("S2", "S3", "S4", "S5", "S6", "S7", "S8", "S26", "S42", "S43",
             "S45", "S46", "Targeted_estimates", "Targeted_strata")
FAMILIES = []
REPLAY = defaultdict(list)
CHECKS = defaultdict(Counter)
ERRORS = []
UNDERFLOW = []
SOURCES = {}
TABLES = {}
ROOT = None
AGG = None


def read(path):
    path = Path(path)
    src = ROOT / path
    if path not in SOURCES:
        with src.open("rb") as f:
            SOURCES[path] = dict(source=path.as_posix(), bytes=src.stat().st_size,
                                 sha256=file_digest(f, "sha256").hexdigest())
    if path.suffix == ".tsv":
        with src.open(encoding="utf-8-sig", newline="") as f:
            return list(csv.DictReader(f, delimiter="\t"))
    if path.suffix == ".json":
        return json.loads(src.read_text())
    if path.suffix == ".txt":
        return src.read_text().strip()
    return src


def write(path, rows, fields=None):
    if fields is None:
        fields = list(dict.fromkeys(k for item in rows for k in item))
    with path.open("x", encoding="utf-8", newline="") as f:
        out = csv.DictWriter(f, fieldnames=fields, lineterminator="\n", delimiter="\t")
        out.writeheader()
        out.writerows({k: "NA" if v is None else v for k, v in row.items()} for row in rows)


def as_key(row, *keys):
    return tuple(str(row[k]).upper() for k in keys)


def index(rows, *keys):
    d = {as_key(row, *keys): row for row in rows}
    assert len(d) == len(rows), f"Repeated keys in {keys}"
    return d


def group(rows, *keys):
    by = defaultdict(list)
    for row in rows:
        by[tuple(row[k] for k in keys)].append(row)
    return by


def num(x):
    if x in MISSING:
        return None
    try:
        return float(x)
    except (ValueError, TypeError):
        return None


def integer(x):
    value = int(x)
    assert float(x) == value and value >= 0
    return value


def cells(row):
    return tuple(integer(row[k]) for k in "abcd")


def canon(x):
    if x in MISSING:
        return ""
    return str(x).strip()


def compare(label, r, field, got, expected, rel=5.01e-6, absolute=0.0, log=False):
    """Numeric tolerance covers the original 6- or 8-digit output precision."""
    counters = CHECKS[label]
    counters["checked"] += 1
    if got in MISSING or expected in MISSING:
        ok = got in MISSING and expected in MISSING
    elif log:
        if num(got) == 0 and expected < math.log(5e-324):
            ok = True
            counters["underflow"] += 1
        else:
            ok = num(got) is not None and float(got) > 0 and abs(math.log(float(got)) - expected) <= rel
    elif num(got) is not None and num(expected) is not None:
        ok = math.isclose(float(got), float(expected), rel_tol=rel, abs_tol=absolute)
    else:
        ok = canon(got) == canon(expected)
    if not ok:
        counters["failures"] += 1
        ERRORS.append(dict(check=label, row=r, field=field, recorded=got, expected=expected))


def check_fields(label, row, observed, expected, fields, rel=5.01e-6, absolute=0.0):
    for field in fields:
        compare(label, row, field, observed[field], expected[field], rel, absolute)


def read_workbook(path):
    from openpyxl import load_workbook
    wb = load_workbook(read(path), read_only=True, data_only=True)
    for w in wb:
        if w.title == "Article":
            continue
        lines = w.iter_rows(values_only=True)
        header = next(lines)
        assert len(header) == len(set(header))
        TABLES[w.title] = [dict(zip(header, row)) for row in lines]
    wb.close()
    assert set(TABLES) == {r["Worksheet"] for r in TABLES["Index"]} | {"Index"}
    REPLAY["workbook_audit"] = []
    for r in TABLES["Index"]:
        name = r["Worksheet"]
        values = TABLES[name]
        col_count = len(values[0]) if values else 0
        if r["Data rows"] is not None:
            compare("R5 dimensions", name, "rows", len(values), r["Data rows"], rel=0)
            compare("R5 dimensions", name, "columns", col_count, r["Columns"], rel=0)
        REPLAY["workbook_audit"].append(dict(worksheet=name, rows=len(values), columns=col_count,
                                          source="Index", check_scope="dimensions"))
    assert len(TABLES["Index"]) == 75


def record_source(name, source, scope):
    if AGG is not None or name in ("legacy","Stage5_dedup"):
        return
    record = next(r for r in REPLAY["workbook_audit"] if r["worksheet"] == name)
    previous = record["check_scope"]
    record["check_scope"] = previous + ", " + scope
    record["source"] = source if record["source"] == "Index" else record["source"] + " | " + source


def match(name, ref, fields, source, keys=(), rel=1e-12, absolute=0.0):
    """Compare ordered aggregate rows or named keys to a frozen table."""
    rows = TABLES[name]
    assert len(rows) == len(ref), (name, len(rows), len(ref))
    if keys:
        refs = index(ref, *keys)
        assert set(refs) == set(index(rows, *keys)), (name, keys)
        ref = [refs[as_key(r, *keys)] for r in rows]
    for k, (obs, orig) in enumerate(zip(rows, ref, strict=True), 2):
        for field in fields:
            x, y = obs[field], orig[field]
            if num(x) == 0 and y not in MISSING and num(y) == 0 and Decimal(str(y)) != 0:
                CHECKS[name + " source"]["underflow"] += 1
                UNDERFLOW.append(dict(worksheet=name, row=k, field=field, reported=x, source_value=y,
                                       comparison=obs.get("comparison", obs.get("ror_reference", "")),
                                       pt=obs.get("pt", ""), analysis_set=obs.get("analysis_set", ""),
                                       source=source, reason="Excel numeric underflow"))
            else:
                compare(name + " source", k, field, x, y, rel=rel, absolute=absolute)
    record_source(name, source, "source fields " + ",".join(fields))


def probability(logp):
    """Do not silently round extreme probabilities to zero."""
    if logp is None:
        return "NA"
    exponent = math.floor(logp / LN10)
    return f"{math.exp(logp - exponent * LN10):.12g}e{exponent:+d}"


@lru_cache(maxsize=50000)
def fisher(a, b, c, d):
    """Two-sided fixed margins via recurrence on adjacent hypergeometric masses."""
    n1, n2, count = a + b, c + d, a + c
    if min(n1, n2) == 0:
        return None
    low, high = max(0, count - n2), min(n1, count)
    if high == low:
        return 0.0
    k = np.arange(low, high, dtype=np.float64)
    ratio = ((n1 - k) * (count - k)) / ((k + 1) * (n2 - count + k + 1))
    logs = np.r_[0.0, np.cumsum(np.log(ratio))]
    included = logs <= logs[a - low] + 1e-10
    return min(0.0, float(special.logsumexp(logs[included]) - special.logsumexp(logs)))


def bh(logps, size):
    """Benjamini-Hochberg adjustment with unavailable estimates left blank."""
    assert len(logps) == size
    ix = [i for i, x in enumerate(logps) if x is not None]
    result = [None] * size
    if ix:
        ordered = sorted(ix, key=logps.__getitem__)
        raw = np.array([logps[i] for i in ordered])
        ranks = np.arange(1, len(raw) + 1)
        adjusted = np.minimum.accumulate((raw + np.log(size / ranks))[::-1])[::-1]
        for i, q in zip(ordered, adjusted, strict=True):
            result[i] = min(0.0, float(q))
    return result


def wald(tbl, ratio="ror"):
    a, b, c, d = tbl
    if not (a+b and c+d):
        return (None, None, None)
    if min(tbl) == 0:
        a, b, c, d = (v + 0.5 for v in tbl)
    if ratio == "ror":
        value = (a / b) / (c / d)
        variance = sum(1 / v for v in (a, b, c, d))
    else:
        value = (a / (a + b)) / (c / (c + d))
        variance = b / ((a + b) * a) + d / ((c + d) * c)
    multiplier = math.exp(Z * math.sqrt(variance))
    return value, value / multiplier, value * multiplier


def adjust(sheet, label, rows, size, pfield, qfield, correction="BH", base=None, precision=5.01e-6):
    """Apply a pre-existing family to replay records and verify stored probabilities."""
    assert len(rows) == size, (sheet, label, len(rows), size)
    lp = [r["log_p"] for r in rows]
    if correction == "BH":
        adjusted = bh(lp, size)
    elif correction == "Bonferroni":
        adjusted = [min(0.0, x + math.log(size)) for x in lp]
    else:
        raise ValueError(correction)
    start = len(ERRORS)
    checked, underflow = 0, 0
    max_log_delta = 0.0
    for r, lq in zip(rows, adjusted, strict=True):
        source = r["source"]
        item = r["output"]
        if pfield:
            compare(sheet + " P", item["row"], pfield, source[pfield], r["log_p"],
                    rel=precision, log=True)
        compare(sheet + " " + qfield, item["row"], qfield, source[qfield], lq, rel=precision, log=True)
        item[qfield] = probability(lq)
        item[qfield + "_stored"] = source[qfield]
        if lq is not None:
            checked += 1
            if num(source[qfield]) == 0:
                underflow += 1
            elif num(source[qfield]) is not None and num(source[qfield]) > 0:
                max_log_delta = max(max_log_delta, abs(math.log(float(source[qfield])) - lq))
    calibrated = [r for r in rows if r.get("invariant", False)]
    FAMILIES.append(dict(sheet=sheet, scope=label, test=base or ("CMH" if pfield == "p_cmh" else "Fisher"),
                         correction=correction, field=qfield, planned=size, p_available=checked,
                         p_unavailable=size-checked, no_variation_p1=len(calibrated),
                         sparse=sum(r["output"]["sparse"] for r in rows),
                         q_lt_005=sum(q is not None and q < math.log(0.05) for q in adjusted),
                         stored_q_zero=underflow, max_abs_log_q_error=max_log_delta,
                         check="PASS" if len(ERRORS) == start else "FAIL"))
    return adjusted


def replay_crude():
    summaries = []
    allsets = {}
    primary = []
    for name in ("S2", "S3", "S26", "S8", "S7"):
        is_full = name == "S8"
        pcol = "p" if name in ("S2", "S3") else ("p_fisher" if name != "S7" else None)
        source_rows = TABLES[name]
        rows = []
        for ordinal, src in enumerate(source_rows, 2):
            drug, pt = src["comparison"], src["pt"].upper()
            if name == "S26":
                analysis_set = src["population"] + "/consumer/" + src["first_receipt_quarter"]
            else:
                analysis_set = src.get("analysis_set", "full_PT" if is_full else "PRR_primary")
            tbl = cells(src)
            a, b, c, d = tbl
            assert min(a+b, c+d) > 0
            for arm, n in (("n_target", a+b), ("n_comparator", c+d)):
                compare(name + " margins", ordinal, arm, src[arm], n, rel=0)
            if "n_background" in src:
                compare(name + " margins", ordinal, "n_background", src["n_background"], c+d, rel=0)
            invariant = min(a+c, b+d) == 0
            correction = int(min(tbl) == 0 and not invariant)
            sparse = int(min(a,c) < 5)
            if "no_variation" in src:
                compare(name + " flags", ordinal, "no_variation", src["no_variation"], int(invariant), rel=0)
            else:
                assert not invariant
            zero = "zero_cell" if "zero_cell" in src else "zero_correction"
            compare(name + " flags", ordinal, zero, src[zero], correction, rel=0)
            compare(name + " flags", ordinal, "sparse", src["sparse"], sparse, rel=0)
            effect = wald(tbl) if not invariant else (None,) * 3
            prr = wald(tbl, "prr") if not invariant else (None,) * 3
            row = dict(sheet=name, row=ordinal, analysis_set=analysis_set, comparison=drug, pt=pt,
                       a=a, b=b, c=c, d=d, N_target=a+b, N_comparator=c+d, sparse=sparse,
                       zero_correction=correction, no_variation=int(invariant),
                       ror=effect[0], ci_low=effect[1], ci_high=effect[2])
            for field, value in zip(("ror", "ci_low", "ci_high"), effect):
                compare(name + " effects", ordinal, field, src[field], value,
                        rel=5.01e-6 if name in ("S2", "S3") else 1e-11)
            if "prr" in src:
                for field, value in zip(("prr", "prr_ci_low", "prr_ci_high"), prr):
                    compare(name + " effects", ordinal, field, src[field], value, rel=1e-11)
                    row[field] = value
            if name == "S7":
                compare(name + " vs S8", ordinal, "cells", str(tbl), str(allsets[drug, pt]), rel=0)
                REPLAY["prr_replay"].append(row)
                continue
            logp = fisher(*tbl)
            row.update(p=probability(logp), log10_p=logp/LN10, p_stored=src[pcol])
            if "p_log10" in src or "log10_p" in src:
                logfield = "p_log10" if "p_log10" in src else "log10_p"
                compare(name + " log10 P", ordinal, logfield, src[logfield], logp/LN10,
                        rel=5.01e-6 if name in ("S2","S3") else 1e-11, absolute=1e-7)
            record = dict(source=src, output=row, log_p=logp, invariant=invariant)
            rows.append(record)
            if name == "S2" and analysis_set == "primary_spontaneous_ps":
                primary.append(record)
            elif name == "S8":
                allsets[drug, pt] = tbl
            if not is_full or pt in PT:
                REPLAY["s8_core_replay" if is_full else "six_term_replay"].append(row)
        if name == "S7":
            continue
        grouped = defaultdict(list)
        for row in rows:
            r = row["output"]
            key = r["analysis_set"] if name == "S26" else r["analysis_set"] + "/" + r["comparison"]
            grouped[key].append(row)
        pt_sets = []
        for label, block in grouped.items():
            size = 12887 if is_full else 12 if name == "S26" else 6
            if name == "S26":
                assert {(r["output"]["comparison"], r["output"]["pt"]) for r in block} == {
                    (drug, pt) for drug in DRUGS for pt in PT}
            elif is_full:
                pt_sets.append({r["output"]["pt"] for r in block})
                assert len(pt_sets[-1]) == size
            else:
                assert {r["output"]["pt"] for r in block} == PT
            qfield = "bh_full" if is_full else "q_bh_12" if name == "S26" else "q_family"
            adjusted = adjust(name, label, block, size, pcol, qfield)
            if is_full:
                adjust(name, label, block, size, None, "bonferroni_full", "Bonferroni")
            if name != "S26":
                count_up = 0
                for r, lq in zip(block, adjusted, strict=True):
                    result, src = r["output"], r["source"]
                    up = result["a"] >= 3 and result["ci_low"] is not None and result["ci_low"] > 1 and lq < math.log(0.05)
                    count_up += int(up)
                    result["upward_priority"] = int(up)
                    field = "upward_priority" if is_full else "signal"
                    expected = int(up) if is_full else ("PASS" if up else "NO")
                    compare(name + " screening", result["row"], field, src[field], expected, rel=0)
                if is_full:
                    priority = [r["output"] for r in block if r["output"]["upward_priority"] or r["output"]["pt"] in PT]
                    REPLAY["s8_priority_and_fixed"].extend(priority)
                    summaries.append(dict(comparison=block[0]["output"]["comparison"], family_n=size,
                              n_target=block[0]["output"]["N_target"], n_comparator=block[0]["output"]["N_comparator"],
                              no_variation=sum(r["invariant"] for r in block), upward_priority=count_up,
                              sparse=sum(r["output"]["sparse"] for r in block)))
        if is_full:
            assert len(pt_sets) == 3 and pt_sets[0] == pt_sets[1] == pt_sets[2]
            if AGG is None:
                assert pt_sets[0] == {r["pt"] for r in read(P2/"pt_universe.tsv")}
            REPLAY["s8_summary"] = summaries
        if name == "S2":
            adjust(name, "three primary comparisons", primary, 18, None, "q_18")
            assert all(r["source"]["q_18"] in MISSING for r in rows if r not in primary)
        record_source(name, "submitted cells", "Fisher, Wald, flags, multiplicity" if name != "S7" else "PRR and ROR")
    for row in primary:
        src = row["source"]
        assert cells(src) == allsets[src["comparison"], src["pt"]]
    return allsets


def sums(rows):
    return tuple(sum(integer(r[k]) for r in rows) for k in "abcd")


def supported(row):
    a,b,c,d = cells(row)
    return min(a+b,c+d) > 0


def informative(row):
    a,b,c,d = cells(row)
    return supported(row) and min(a+c,b+d) > 0


def mh(rows):
    """RBG variance written as a single sum and two-sided uncorrected CMH test."""
    active = [r for r in rows if supported(r)]
    val = {}
    for key, box in (("selected", rows), ("both_arm", active),
                     ("event_informative", [r for r in active if informative(r)])):
        a,b,c,d = sums(box)
        val.update({key+"_target_n":a+b, key+"_comparator_n":c+d, key+"_target_events":a,
                    key+"_comparator_events":c, key+"_strata":sum(sum(cells(r))>0 for r in box)})
    val["sparse"] = int(min(val["both_arm_target_events"], val["both_arm_comparator_events"]) < 5)
    val.update(ror_mh=None, ci_low=None, ci_high=None, log_p=None)
    if not active:
        return val
    a,b,c,d = np.array([cells(r) for r in active], dtype=np.float64).T
    n = a + b + c + d
    x, y = a*d/n, b*c/n
    u, v = x.sum(), y.sum()
    if min(u,v) == 0:
        return val
    ror = u/v
    var = np.sum(((a+d)/n/u + (b+c)/n/v) * (x/u + y/v)) / 2
    var_score = np.sum((a+b) * (c+d) * (a+c) * (b+d) / (n*n*(n-1)))
    score = np.sum(a - (a+b)*(a+c)/n) / math.sqrt(var_score)
    logp = math.log(2) + float(special.log_ndtr(-abs(score)))
    spread = math.exp(Z * math.sqrt(var))
    val.update(ror_mh=ror, ci_low=ror/spread, ci_high=ror*spread, log_p=logp)
    return val


def compare_strata(sheet, rows):
    quarter = "quarter" if sheet in ("S6", "legacy") else "first_receipt_quarter"
    seen, margins = set(), {}
    for ordinal, row in enumerate(rows, 2):
        a,b,c,d = cells(row)
        key = (row["population"], row.get("estimation_plan",""), row["comparison"],
               row["reporter_category"], row[quarter], row.get("sex","all"))
        stratum = key + (row["pt"].upper(),)
        assert stratum not in seen, (sheet,stratum)
        seen.add(stratum)
        margins.setdefault(key, (a+b,c+d))
        assert margins[key] == (a+b,c+d), (sheet,stratum)
        expected = dict(n_stratum=a+b+c+d, n_target_stratum=a+b, n_comparator_stratum=c+d,
                        usable=int(supported(row)), event_informative=int(informative(row)))
        if sheet == "S6":
            expected.update(selected_stratum=int(a+b+c+d>0), both_arm_usable=int(supported(row)),
                            event_total=a+c, zero_event=int(supported(row) and a+c==0),
                            all_event=int(supported(row) and b+d==0),
                            one_arm_event=int(supported(row) and a+c>0 and min(a,c)==0))
        for field, value in expected.items():
            if field in row:
                compare(sheet+" strata",ordinal,field,row[field],value,rel=0)
        if "pt_key" in row:
            assert row["pt_key"] == row["pt"].upper()
    record_source(sheet, "submitted cells", "four cells, exact margins and support")


def replay_effect(sheet, src, ordinal, selection, family, plan, record=True):
    result = mh(selection)
    comp = src.get("comparator") or src.get("comparison")
    pt = (src.get("event") or src.get("pt")).upper()
    row = dict(sheet=sheet, row=ordinal, analysis=plan, population=src["population"],
               comparison=comp, pt=pt, family=family, **result)
    row["status"] = "ESTIMABLE" if result["log_p"] is not None else "NOT_ESTIMABLE"
    row["p_cmh"] = probability(result["log_p"])
    row["p_stored"] = src.get("p_cmh", "")
    if "status" in src:
        compare(sheet+" status", ordinal, "status", "ESTIMABLE" if src["status"] in ("PASS","ESTIMABLE")
                else "NOT_ESTIMABLE", row["status"], rel=0)
    for field in ("ror_mh","ci_low","ci_high","log_p"):
        if field in src:
            precision = 5.01e-8 if sheet in ("legacy","S4") else 1e-11
            compare(sheet+" estimates", ordinal,field,src[field],result[field],rel=precision,absolute=1e-11)
    if record:
        REPLAY["mh_replay"].append(row)
    return dict(output=row, source=src, log_p=result["log_p"])


def check_mh_support(sheet, src, ordinal, selection, result):
    for k in ("selected", "both_arm", "event_informative"):
        for label in ("target_n","comparator_n","target_events","comparator_events","strata"):
            field = k+"_"+label
            given = field+"_n" if field+"_n" in src else field
            if given in src:
                compare(sheet+" support",ordinal,given,src[given],result[field],rel=0)
    a,b,c,d = sums(selection)
    for field, value in zip("abcd",(a,b,c,d)):
        if field in src:
            compare(sheet+" selected cells",ordinal,field,src[field],value,rel=0)
    for field, value in (("n_target",a+b),("n_comparator",c+d),
                         ("mh_strata",result["both_arm_strata"]), ("sparse",result["sparse"])):
        if field in src:
            compare(sheet+" selected cells",ordinal,field,src[field],value,rel=0)
    eligible = [r for r in selection if supported(r)]
    extras = dict(zero_event_strata_n=sum(cells(r)[0]+cells(r)[2]==0 for r in eligible),
                  all_event_strata_n=sum(cells(r)[1]+cells(r)[3]==0 for r in eligible),
                  one_arm_event_strata_n=sum(min(cells(r)[0], cells(r)[2])==0
                     and max(cells(r)[0],cells(r)[2])>0 for r in eligible),
                  excluded_strata_n=len(selection)-len(eligible),
                  total_candidate_strata=len(selection),
                  empty_strata=sum(sum(cells(r))==0 for r in selection),
                  single_arm_nonempty_strata=sum(not supported(r) and sum(cells(r))>0 for r in selection))
    for field, value in extras.items():
        if field in src:
            compare(sheet+" support",ordinal,field,src[field],value,rel=0)


def reporter_analysis():
    strata = TABLES["S6"]
    compare_strata("S6",strata)
    by = group(strata,"population","comparison","pt")
    denoms = index(TABLES["S5"], "population","estimation_plan","comparison","pt")
    consumers = index(TABLES["S26"], "population","first_receipt_quarter","comparison","pt")
    old = None
    if AGG is None:
        old = read(P2 / "reporter_strata_cells.tsv")
        compare_strata("legacy",old)
        before = defaultdict(lambda:[0,0,0,0])
        for row in old:
            reporter = "known_hcp" if row["reporter_category"] == "hp_unconfirmed" else row["reporter_category"]
            key = (row["population"],row["comparison"],row["pt_key"],reporter,row["quarter"])
            before[key] = [x+y for x,y in zip(before[key],cells(row),strict=True)]
        for i,row in enumerate(strata,2):
            key = (row["population"],row["comparison"],row["pt_key"],row["reporter_category"],row["quarter"])
            compare("HP mapping",i,"abcd",str(cells(row)),str(tuple(before[key])))
    for k,row in enumerate(strata,2):
        if row["reporter_category"] == "consumer":
            key = as_key(row,"population","quarter","comparison","pt")
            compare("S26 vs S6",k,"abcd",str(cells(consumers[key])),str(cells(row)))
    families, refs = defaultdict(list), {}
    for ordinal, src in enumerate(TABLES["S4"],2):
        pop, plan, comp, pt = (src[k] for k in ("population","estimation_plan","comparison","pt"))
        full = by[pop,comp,pt]
        assert len(full)==8
        if plan == "consumer_quarter":
            chosen = [r for r in full if r["reporter_category"]=="consumer"]
        elif plan in ("q2","q3"):
            chosen = [r for r in full if r["quarter"]==plan.upper()]
        else:
            assert plan == "reporter_category_quarter"
            chosen = full
        family = pop+"/"+plan
        r = replay_effect("S4",src,ordinal,chosen,family,plan)
        check_mh_support("S4",src,ordinal,chosen,r["output"])
        check_mh_support("S5",denoms[as_key(src,"population","estimation_plan","comparison","pt")],
                         ordinal,chosen,r["output"])
        a,b,c,d = sums(full)
        for f,n in (("target_reports",a+b),("comparator_reports",c+d),
                    ("n_target_full",a+b),("n_comparator_full",c+d)):
            compare("S4 full margins",ordinal,f,src[f],n,rel=0)
        families[family].append(r)
        if plan=="reporter_category_quarter":
            refs[pop,comp,pt.upper()] = r["output"]
    for family, rows in families.items():
        assert {(r["output"]["comparison"], r["output"]["pt"]) for r in rows} == {
                    (drug, pt) for drug in DRUGS for pt in PT}
        adjust("S4",family,rows,12,"p_cmh","q_bh_12",precision=5.01e-8)
    assert len(families) == 8
    record_source("S4","S6","CMH, MH/RBG and 8 separate BH families")
    record_source("S5","S6","all 96 support rows")
    record_source("S26","S6","consumer raw cells")
    if AGG is None:
        replay_legacy(old)
    return refs


def replay_legacy(old):
    by = group(old,"population","comparison","pt")
    families = defaultdict(list)
    for ordinal, src in enumerate(read(P2/"reporter_mh_summary.tsv"),2):
        pop, plan, comp, pt = (src[k] for k in ("population","estimation_plan","comparison","pt"))
        full = by[pop,comp,pt]
        assert len(full)==10
        if plan == "consumer_quarter":
            chosen = [r for r in full if r["reporter_category"]=="consumer"]
        elif plan in ("q2","q3","raw_q2","raw_q3"):
            chosen = [r for r in full if r["quarter"]==plan[-2:].upper()]
        else:
            assert plan in ("reporter_category_quarter","raw_overall")
            chosen = full
        if plan.startswith("raw_"):
            chosen = [dict(zip("abcd",sums(chosen)))]
        family = pop+"/"+plan
        r = replay_effect("legacy",src,ordinal,chosen,family,plan)
        check_mh_support("legacy",src,ordinal,chosen,r["output"])
        families[family].append(r)
    for family, rows in families.items():
        adjust("legacy",family,rows,12,"p_cmh","q_bh_12",precision=5.01e-8)
    assert len(families) == 14


def compare_reference(sheet, ordinal, src, prefix, result):
    for k in ("ror_mh","ci_low","ci_high","p_cmh","both_arm_target_n","both_arm_comparator_n",
              "q_bh_12","selected_target_n","selected_comparator_n","selected_target_events",
              "selected_comparator_events","both_arm_target_events","both_arm_comparator_events",
              "event_informative_target_n","event_informative_comparator_n",
              "event_informative_target_events","event_informative_comparator_events"):
        field = prefix+"_"+k
        if field in src:
            compare(sheet+" reference",ordinal,field,src[field],result[k],rel=5.01e-8 if k=="p_cmh"
                    or k=="q_bh_12" else 1e-11)


def restricted_analysis(refs):
    for sheet in ("S43","S46","Targeted_strata"):
        compare_strata(sheet,TABLES[sheet])
    for sheet, cell_sheet in (("S42","S43"),("S45","S46"),("Targeted_estimates","Targeted_strata")):
        rows = TABLES[cell_sheet]
        by = group(rows,"estimation_plan","comparison","pt")
        families = defaultdict(list)
        for ordinal, src in enumerate(TABLES[sheet],2):
            comp = src["comparator"] if sheet=="Targeted_estimates" else src["comparison"]
            pt = src.get("event",src.get("pt"))
            plan = src.get("analysis_id",src.get("estimation_plan"))
            block = by[plan,comp,pt]
            assert len(block)==(24 if sheet=="S42" else 8)
            family = src.get("family_id",plan)
            r = replay_effect(sheet,src,ordinal,block,family,plan)
            result = r["output"]
            check_mh_support(sheet,src,ordinal,block,result)
            families[family].append(r)
            base = refs[src["population"] if sheet=="Targeted_estimates" else WM,comp,pt.upper()]
            ref_name = {"S42":"reporter_quarter_reference","S45":"weight_management_reference",
                        "Targeted_estimates":"reference"}[sheet]
            compare_reference(sheet,ordinal,src,ref_name,base)
            if sheet=="S42":
                same = by["same_support_reporter_quarter",comp,pt]
                collapsed = {key:sums([row for row in values if supported(row)])
                             for key, values in group(block,"reporter_category","first_receipt_quarter").items()}
                assert len(same)==8
                for cell in same:
                    key = (cell["reporter_category"],cell["first_receipt_quarter"])
                    compare("S43 same support",ordinal,str(key),str(cells(cell)),str(collapsed[key]))
                reduced = mh(same)
                reduced["p_cmh"] = probability(reduced["log_p"])
                compare_reference(sheet,ordinal,src,"same_support_rq",reduced)
                for k in ("target_n","comparator_n","target_events","comparator_events"):
                    compare("S42 matched support",ordinal,k,reduced["selected_"+k],result["both_arm_"+k],rel=0)
                for k,u,v in (("ror_ratio_sex_to_current_full_rq",result,base),
                              ("ror_ratio_sex_to_same_support_rq",result,reduced),
                              ("ror_ratio_same_support_to_current_full_rq",reduced,base)):
                    compare("S42 ratios",ordinal,k,src[k],u["ror_mh"]/v["ror_mh"],rel=1e-11)
            else:
                k = "ror_ratio_expanded_to_current_wm_rq" if sheet=="S45" else "ror_ratio_to_reference"
                compare(sheet+" ratios",ordinal,k,src[k],result["ror_mh"]/base["ror_mh"],rel=1e-11)
            if sheet=="Targeted_estimates":
                assert src["family_size_planned"]==12
                if src["existing_role"]=="EXISTING":
                    crude = index(TABLES["S3"],"analysis_set","comparison","pt")["US_OCCURRENCE",comp.upper(),pt.upper()]
                    for k in (*"abcd","ror","ci_low","ci_high","p","q_family"):
                        compare("Targeted vs S3",ordinal,k,src["existing_crude_"+k],crude[k],rel=1e-12)
        for family, rows in families.items():
            if sheet=="Targeted_estimates":
                assert len({r["output"]["analysis"] for r in rows})==2
                assert {r["output"]["pt"] for r in rows}==PT
                adjust(sheet,family,rows,12,"p_cmh","q_bh",precision=5.01e-8)
            else:
                assert {(r["output"]["comparison"],r["output"]["pt"]) for r in rows}=={
                    (drug,pt) for drug in DRUGS for pt in CORE}
                adjust(sheet,family,rows,4,"p_cmh","q_bh_4",precision=5.01e-8)
        record_source(sheet,cell_sheet,"CMH, MH/RBG, support, original BH, reference estimates")
    for k,row in enumerate(TABLES["Fig3_data"] if AGG is None else [],2):
        source = "S42" if row["estimation_plan"] == "reporter_quarter_sex" else (
            "S45" if row["population"] == "expanded_indication" else "S4")
        refs0 = { (r["population"],r["comparison"],r["pt"].upper()):r for r in TABLES[source]
                    if source!="S4" or r["estimation_plan"]=="reporter_category_quarter" }
        ref = refs0[row["population"],row["comparison"],row["pt"].upper()]
        for field in ("ror_mh","ci_low","ci_high","p_cmh","q_bh_4" if source!="S4" else "q_bh_12"):
            compare("Fig3_data vs "+source,k,field,row[field],ref[field],rel=1e-12)
    record_source("Fig3_data","S4/S42/S45","16 plotted estimates, nominal intervals, P and q")



def source_checks():
    """Link the submitted tables to frozen files, allowing presentation-only changes."""
    simple = {
        "S1": P1/"analysis_flow.tsv", "S7": P2/"prr_primary_18.tsv",
        "S8": P2/"pt_exploration_all.tsv", "S9": P1/"all_pt_frequency.tsv",
        "S10": P1/"gi_cooccurrence.tsv", "S11": P1/"time_to_event_audit.tsv",
        "S12": P1/"pairwise_characteristics.tsv", "S26": P2/"reporter_cn_raw_by_quarter.tsv",
        "S27": P1/"pairwise_indication_coverage.tsv", "S28": P1/"serious_outcomes.tsv",
        "S29": P1/"pairwise_characteristics.tsv", "S30": P1/"monthly_counts.tsv",
        "S33": P3/"03_CASE_COMEDICATIONS.tsv", "S34": P3/"04_CASE_OUTCOMES.tsv",
        "S35": P3/"05A_EVENT_LINKAGE_AUDIT.tsv", "S37": P3/"07_BAYES_INPUT_AUDIT.tsv",
        "S43": P4/"07_SEX_STRATUM_COUNTS.tsv", "S44": P4/"08_INDICATION_RULE_AND_COVERAGE.tsv",
        "S46": P4/"10_EXPANDED_INDICATION_STRATUM_COUNTS.tsv",
        "Comparator_composition": P5/"TABLE_S5_01_COMPARATOR_COMPOSITION.tsv",
        "Restriction_flow": P5/"RESTRICTION_FLOW_STAGE5.tsv",
        "Targeted_estimates": P5/"TABLE_S5_02_TARGETED_SENSITIVITY.tsv",
        "Targeted_strata": P5/"STRATA_COUNTS_STAGE5.tsv",
        "Cumulative_ROR": P5/"CUMULATIVE_CORE_ROR.tsv",
        "Cumulative_strata": P5/"CUMULATIVE_STRATA_COUNTS.tsv",
        "FigS5_data": P5/"figures/FIG_S5_01_TARGETED_SENSITIVITY_data.tsv",
        "FigS6_data": P5/"figures/FIG_S5_02_CUMULATIVE_CORE_data.tsv",
    }
    for name, path in simple.items():
        ref = read(path)
        if name=="S43":
            ref += read(P4/"07B_SEX_SAME_SUPPORT_RQ_COUNTS.tsv")
            path = "Stage 4 07 + 07B"
        fields = [k for k in TABLES[name][0] if k in ref[0] and k not in ("definition","note","rule","limit")]
        if name in ("S11", "S34"):
            label = "metric" if name=="S11" else "non_exclusive"
            for ordinal,(submitted,original) in enumerate(zip(TABLES[name],ref,strict=True),2):
                if canon(submitted[label]) != canon(original[label]):
                    REPLAY["metadata_changes"].append(dict(sheet=name,row=ordinal,field=label,group=submitted.get("group",""),
                        entry=submitted.get("outcome_code",""),original=original[label],submitted=submitted[label],
                        action="Verify whether counting distinct values or linked records" if name=="S11"
                        else "Multiple-code indicator can overlap with ANY_SERIOUS"))
                    if name=="S34":
                        assert submitted["outcome_code"] == "MULTIPLE_OUTCOME_CODES"
                    original[label] = submitted[label]
        if name == "S43":
            match(name,ref,fields,str(path),keys=("population","estimation_plan","comparison","pt",
                  "reporter_category","first_receipt_quarter","sex"))
        else:
            match(name,ref,fields,str(path))
    primary = read(P1/"primary_six_pt.tsv") + read(P1/"active_comparators.tsv")
    sens = read(P1/"sensitivity_all.tsv")
    keys = ("analysis_set","comparison","pt")
    for name, block in (("S2",primary+[r for r in sens if r["analysis_set"]=="weight_management"]),("S3",sens)):
        match(name,block,list(block[0]),"Stage 1 primary_six_pt, active_comparators and sensitivity_all",keys)
    cells4 = [r for r in read(P4/"17A_BASELINE_REPORTER_MH_STRATUM_COUNTS.tsv")
              if r["estimation_plan"]=="HP_corrected_reporter_quarter"]
    for row in cells4:
        row["quarter"] = row["first_receipt_quarter"]
    match("S6",cells4,[*"abcd","n_stratum","n_target_stratum","n_comparator_stratum","usable","event_informative"],
          "Stage 4 17A",("population","comparison","pt","reporter_category","quarter"))
    estimates = [r for r in read(P2/"reporter_mh_summary.tsv") if r["estimation_plan"]=="consumer_quarter"]
    for file, plan in (("03B_HP_CORRECTED_REPORTER_QUARTER_EFFECTS.tsv","reporter_category_quarter"),
                       ("03C_HP_CORRECTED_QUARTER_SPECIFIC_EFFECTS.tsv","")):
        for r in read(P4/file):
            r["estimation_plan"] = plan or r["estimation_plan"].split("_")[-1]
            estimates.append(r)
    match("S4",estimates,["ror_mh","ci_low","ci_high","p_cmh","q_bh_12","status"],
          "Stage 4 03B/03C plus Stage 2 consumer_quarter",
          ("population","estimation_plan","comparison","pt"))
    for name, file, prefix, old in (("S42","06_SEX_STRATIFIED_CORE_ESTIMATES.tsv","reporter_quarter_reference","HP_corrected_rq"),
                                    ("S45","09_EXPANDED_INDICATION_CORE_ESTIMATES.tsv","weight_management_reference","HP_corrected_wm_rq")):
        ref = read(P4/file)
        for row in ref:
            for k in list(row):
                if k.startswith(old+"_"):
                    row[prefix+k[len(old):]] = row[k]
        match(name,ref,list(TABLES[name][0]),"Stage 4 "+file,("population","comparison","pt"))
    case = read(P3/"01_CASE_FEATURES_AGGREGATE.tsv")
    out = [r for r in case if r["variable"]!="reporter_category"]
    for r in case:
        if r["variable"]=="reporter_category" and r["category"]!="hp_unconfirmed":
            if r["category"]=="known_hcp":
                h = next(z for z in case if z["group"]==r["group"] and z["variable"]==r["variable"]
                            and z["category"]=="hp_unconfirmed")
                r["event_count"] = integer(r["event_count"])+integer(h["event_count"])
                r["percent"] = 100*r["event_count"]/(integer(r["valid_n"])+integer(r["missing_n"]))
            out.append(r)
    match("S31",out,["event_count","valid_n","missing_n","percent"],"Stage 3 case features plus Stage 4 HP recode",
          ("group","variable","category"),rel=5.01e-6,absolute=5.1e-7)
    for name in ("S32","S36","S38","S39","S40","S13","S14","S15","S16","S17","S18","S21","S22","S23","S24","S25"):
        path = next((ROOT/R2).glob("Supplementary_Table_"+name+"_*.tsv")).relative_to(ROOT)
        ref = read(path)
        omit = {"S32":{"rule","clinical_source_status"},"S40":{"clinical_locator"},
                "S21":{"reason","source_locator","source_level"},"S24":{"status"}}.get(name,set())
        fields = [k for k in TABLES[name][0] if k in ref[0] and k not in omit]
        match(name,ref,fields,str(path))
    for name in ("S49","S50","S51"):
        f = {"S49":"12_CLINICAL_SOURCE_RECONCILIATION.tsv","S50":"13_ACHIEVE3_DISCONTINUATION.tsv",
             "S51":"13a_ACHIEVE3_DISCONTINUATION_EFFECTS.tsv"}[name]
        path = P4/"clinical"/f
        ref = read(path)
        fields = [k for k in TABLES[name][0] if k in ref[0] and k not in {"planned_window","status","window",
                  "paper_window_evidence","source_locators","current_clinical_use","discrepancy_cause"}]
        match(name,ref,fields,str(path))
    path = P4/"reuse/S41_clinical_context_HP_corrected_source.tsv"
    ref = read(path)
    match("S41",ref,[k for k in TABLES["S41"][0] if k in ref[0] and k not in {"reporting_comparison_limit"}],str(path))
    reference = {r["pt"].upper():r for r in TABLES["S19"]}
    for i, row in enumerate(TABLES["S19"],2):
        for key,pop in (("reporter_adjusted",ALL),("reporter_adjusted_weight_management",WM)):
            content = [r for r in TABLES["S4"] if r["population"]==pop and r["pt"].upper()==row["pt"].upper()
                       and r["estimation_plan"]=="reporter_category_quarter"]
            assert len(content)==2
            expected = " / ".join(f"{r['ror_mh']:.2f} ({r['ci_low']:.2f}–{r['ci_high']:.2f})" for r in content)
            compare("S19 display",i,key,reference[row["pt"].upper()][key],expected)
    record_source("S19","S4","two adjusted columns at two decimal places")
    path = P4/"clinical/14f_CLINICAL_FLOW_VERIFICATION.tsv"
    source = read(path)
    for r in source:
        if r["category"]=="Exact contrasts, registry and published definitions kept separate":
            r["category"] = "Symptom and monitoring-event contrasts, registry and published definitions kept separate"
        if r["category"]=="Independent human screening completed":
            r["category"] = "Independent human screening completed"
    ref_counts = {(r["section"],r["category"]):r["n"] for r in source if r["n"]}
    for i,r in enumerate(TABLES["S20"],2):
        if r["n"] is not None and (r["section"],r["category"]) in ref_counts:
            compare("S20 clinical flow",i,"n",r["n"],ref_counts[r["section"],r["category"]],rel=0)
    record_source("S20","Stage 4 14f","available counts at shared keys")
    ref0 = read(P4/"fields/SEMAGLUTIDE_ROUTE_FEASIBILITY.tsv")
    ref = index(ref0,"population","archive_quarter","report_class")
    for i,r in enumerate(TABLES["Formulation_counts"],2):
        src = ref[as_key(r,"population","archive_quarter","source_field_category")]
        check_fields("Formulation counts",i,r,src,("reports","denominator"),rel=0)
        compare("Formulation counts",i,"source_classification_reports",r["source_classification_reports"],src["reports"],rel=0)
    record_source("Formulation_counts","Stage 4 SEMAGLUTIDE_ROUTE_FEASIBILITY","all 24 count and denominator rows")


def verify_field_counts():
    fields = P4/"fields"
    prov = P4/"provenance"
    def one(path, criteria):
        rows = [r for r in read(path) if all(r[k]==v for k,v in criteria.items())]
        assert len(rows)==1, (path,criteria)
        return rows[0]
    lookup = []
    row = one(prov/"xml_report_linkage.tsv",dict(scope="all_eligible",archive_quarter="All"))
    lookup.append((row["matched_exact_key_and_dates"],row["eligible_ASCII_reports"]))
    for name,denom in (("all_selected_Occp_HP",None),("all_selected_spontaneous_Occp_HP",84392),
                       ("target_ps_spontaneous",3047)):
        row = one(fields/"HP_XML_COVERAGE.tsv",dict(population=name,archive_quarter="All",coverage_metric="XML_raw_3"))
        lookup.append((row["reports"],denom or row["selected_hp_denominator"]))
    row = one(fields/"TARGET_ROUTE_FEASIBILITY.tsv",dict(population="target_ps_spontaneous"))
    lookup += [(row[k],row["selected"]) for k in ("ascii_oral","ascii_topical","ascii_missing","xml_unique_suspect_no_ss")]
    counts = {r["comparison_status"]:r["reports"] for r in read(fields/"ROUTE_CONCORDANCE_STATUS_COUNTS.tsv")
              if r["archive_quarter"]=="All" and r["group"]=="all_target"}
    lookup.extend([(counts["agree_nonmissing"],counts["agree_nonmissing"]),(counts["both_missing"],row["xml_unique_suspect_no_ss"]),
                   (counts["unresolved_xml_drug_node"],row["selected"])])
    dose = [r for r in read(fields/"02_DOSE_SOURCE_CHECK_SUMMARY.tsv")
            if r["archive_quarter"]=="All" and r["sample_rule"]=="outside_label_strength_all"]
    lookup.append((sum(integer(r["reports_checked"]) for r in dose if r["xml_vs_ascii_structured_dose"]=="xml_structured_amount_unit_agrees"),
                   sum(integer(r["reports_checked"]) for r in dose)))
    salt = one(fields/"04_SEMAGLUTIDE_SALT_AUDIT.tsv",dict(archive_quarter="All",audit_stage="raw_explicit_salt"))
    lookup.append((salt["raw_hit_rows"],sum(integer(r["n_data_lines"]) for r in read(fields/"ASCII_SOURCE_LAYOUT_QA.tsv")
                                           if "DRUG" in r["member"])))
    meds = [r for r in read(prov/"meddra_version_by_xml_member.tsv") if r["scope"]=="all_XML_report_versions"]
    assert all(r["reactionmeddraversionpt"]=="29.0" for r in meds)
    lookup.append(tuple(sum(integer(r[k]) for r in meds) for k in ("reaction_nodes","all_reaction_nodes_in_scope")))
    for pt in ["NAUSEA","CONSTIPATION"]:
        nodes = [r for r in read(prov/"xml_reaction_match.tsv") if r["ascii_exact_pt"]==pt and r["archive_quarter"]!="All"]
        lookup.append(tuple(sum(integer(r[k]) for r in nodes) for k in ("ascii_pt_reports_with_exact_xml_node","ascii_pt_reports")))
    for pop in ("pairwise_all_sema","pairwise_wm_sema"):
        for r in TABLES["S47"][16 if pop=="pairwise_all_sema" else 20:20 if pop=="pairwise_all_sema" else 24]:
            route = one(fields/"SEMAGLUTIDE_ROUTE_FEASIBILITY.tsv",dict(population=pop,archive_quarter="All",report_class=r["metric"]))
            lookup.append((route["reports"],route["denominator"]))
    lookup.extend((row["valid_age_n"],row["cohort_reports"]) for row in read(prov/"table1_age_summaries.tsv"))
    for ordinal, (src,(n,N)) in enumerate(zip(TABLES["S47"],lookup,strict=True),2):
        compare("S47 counts",ordinal,"n",src["n"],n,rel=0)
        compare("S47 counts",ordinal,"denominator",src["denominator"],N,rel=0)
    record_source("S47","Stage 4 fields and provenance","27 numerator and denominator pairs")



def timeline():
    from hashlib import sha256
    manifest = read("DOWNLOAD_MANIFEST.tsv")
    s48 = index(TABLES["S48"],"item")
    for j,row in enumerate(manifest,2):
        name = Path(row["relative_path"]).name
        src = s48[name.upper(),]
        check_fields("S48 source",j,src,row,("source_url","bytes","sha256"),rel=0)
        compare("S48 source",j,"recorded_time_utc",src["recorded_time_utc"],row["run_utc"])
    snapshot = read("benchmarks/RAW_QUARTER_COUNTS.json")
    pilot = read("benchmarks/RAW_SIX_PT_FEASIBILITY.json")
    pairs = {r["source_url"]:r for r in manifest}
    for section, seq in [("snapshot",snapshot["files"]),("pilot",pilot["sources"])]:
        for j,row in enumerate(seq,1):
            check_fields("S48 "+section,j,row,pairs[row["source_url"]],("source_url","sha256","bytes"),rel=0)
    plan = read("STAGE1_ANALYSIS/logs/plan_freeze.tsv")
    for row in plan:
        path = Path("STAGE1_ANALYSIS")/row["path"]
        digest = sha256((ROOT/path).read_bytes()).hexdigest()
        compare("Stage1 plan hashes",row["path"],"sha256",row["sha256"],digest)
    timepoints = {
        "Pilot archive snapshot metadata timestamp":snapshot["retrieved_at_utc"],
        "Pilot six-event output metadata timestamp":pilot["generated_at_utc"],
        "Formal analysis-plan log timestamp":plan[0]["frozen_utc"]}
    for name,stamp in timepoints.items():
        compare("S48 chronology",name,"value",s48[name.upper(),]["value"],stamp)
    metadata = read(P4/"provenance/source_metadata.json")
    window = " to ".join(metadata["study_first_FDA_receipt_window_inclusive"])
    compare("S48 window","first FDA receipt","value",s48["FIRST FDA RECEIPT WINDOW",]["value"],window)
    compare("S48 window","public search","value",s48["PUBLIC CLINICAL SEARCH CUTOFF",]["value"],
            metadata["clinical_search_cutoff_Asia_Shanghai"])
    compare("S48 metadata","MedDRA","value",s48["MEDDRA VERSION",]["value"],29,rel=0)
    compare("S48 metadata","pilot list","value",s48["PILOT INDIVIDUAL REPORT LIST",]["value"],"Not retained")
    for row in read(P4/"provenance/archive_extraction_dates.tsv"):
        compare("S48 extraction",row["member"],"value",s48[row["member"].upper(),]["value"],
                row["extract_report_date_time_as_printed"])
    assert pilot["window"] == "20260401 through 20260930 inclusive on INIT_FDA_DT"
    assert {r["pt"].upper() for r in pilot["results"]} == PT
    assert {r["pt"].upper() for r in read("STAGE1_ANALYSIS/config/endpoint_dictionary.tsv")} == PT
    assert {r["exact_ASCII_REAC_pt"] for r in read(P4/"provenance/frozen_exact_pt_map.tsv")} == PT
    assert {r["pt"].upper() for r in pilot["sensitivity_results"]} == PT
    rows = read(P4/"provenance/pilot_and_analysis_timeline.tsv")
    first = datetime.fromisoformat(snapshot["retrieved_at_utc"])
    written = datetime.fromisoformat(pilot["generated_at_utc"])
    acquisition = datetime.fromisoformat(manifest[0]["run_utc"])
    freeze = datetime.fromisoformat(plan[0]["frozen_utc"])
    stage2 = datetime.fromisoformat(read("STAGE2_SIGNAL_EVALUATION/provenance/protocol_frozen_at.txt"))
    stage3 = datetime.fromisoformat(next(r["value"] for r in read("STAGE3_CASE_BAYES/provenance/00_GATE_RUNTIME.tsv")
                                       if r["property"]=="finished_utc"))
    assert first < written < acquisition < freeze < stage2 < stage3
    for j,t in zip((0,2,3,4,5,6),(first,written,acquisition,freeze,stage2,stage3),strict=True):
        compare("Stage 4 timeline",j+2,"timestamp",datetime.fromisoformat(rows[j]["recorded_time"]).isoformat(),t.isoformat())
    spec = [r["Analysis specification"] for r in TABLES["Analysis_spec"]]
    source_spec = read(P5/"ANALYSIS_SPEC_STAGE5.yaml").read_text().splitlines()
    shared = ("recorded:", "first_fda_receipt_window:", "events:", "  US_ALL_12:", "  US_WM_12:",
              "  ROUTE_ALL_12:", "  ROUTE_WM_12:", "random_process:")
    for k in shared:
        compare("Analysis_spec",k,"value",next(r for r in spec if r.startswith(k)),
                next(r for r in source_spec if r.startswith(k)))
    assert any(r.startswith("  DEDUP_CORE_4:") for r in source_spec)
    assert any(r.startswith("duplicate_cases: No cross-CASEID") for r in spec)
    record_source("Analysis_spec","Stage 5 ANALYSIS_SPEC_STAGE5.yaml",
                  "eight common specification lines and explicit omission of historical deduplication appendix")
    rows.insert(-1,dict(event="Stage 5 post-hoc specification",recorded_time=spec[1].split(" ",1)[1],
                        source="Stage 5 ANALYSIS_SPEC_STAGE5.yaml",evidence=spec[2].split(" ",1)[1]))
    REPLAY["timeline"] = rows
    record_source("S48","Stage 1/4 and pilot provenance","21 rows, source hashes and timestamps, first-receipt scope")
    record_source("S48","Stage 1 plan_freeze.tsv","all seven frozen hashes independently checked")
    recon = index(read(P1/"pilot_six_pt_reconciliation.tsv"),"comparison","pt")
    original = index(TABLES["S3"],"analysis_set","comparison","pt")
    strata = {}
    for group_name, name in (("results","all_types_ps"),("sensitivity_results","target_only_study_excluded_pilot_scope")):
        raw = pilot[group_name]
        pvals = []
        for i,r in enumerate(raw,1):
            table = tuple(r[k] for k in ("a_target_ps_with_pt","b_target_ps_without_pt","c_no_target_with_pt","d_no_target_without_pt"))
            ref = recon[name.upper(),r["pt"].upper()]
            assert table==cells(ref)==tuple(integer(ref["pilot_"+k]) for k in "abcd")
            if name=="all_types_ps":
                assert table==cells(original["ALL_TYPE_PS","BACKGROUND",r["pt"].upper()])
            else:
                current = next(x for x in TABLES["S2"] if x["analysis_set"]=="primary_spontaneous_ps"
                               and x["comparison"]=="background" and x["pt"]==r["pt"].upper())
                assert table[:2]==cells(current)[:2]
                assert table[2:]==cells(original["ALL_TYPE_PS","BACKGROUND",r["pt"].upper()])[2:]
            lp = fisher(*table)
            pvals.append(lp)
            compare("Pilot Fisher",i,"ln_p",r["ln_p_fisher_two_sided"],lp,rel=1e-8,absolute=1e-8)
            for k, val in zip(("ror","ror_95ci_low_wald","ror_95ci_high_wald"),wald(table)):
                compare("Pilot ROR",i,k,r[k],val,rel=1e-11)
            out = dict(scope=name,pt=r["pt"].upper(),a=table[0],b=table[1],c=table[2],d=table[3],
                       ror=r["ror"],ci_low=r["ror_95ci_low_wald"],ci_high=r["ror_95ci_high_wald"],
                       p=probability(lp),p_original=r["p_fisher_scientific"])
            strata[group_name,i] = out
            REPLAY["pilot_reconciliation"].append(out)
        for i,q in enumerate(bh(pvals,6),1):
            compare("Pilot BH",i,"ln_q",raw[i-1]["ln_p_bh_six_prespecified_pts"],q,rel=1e-8,absolute=1e-8)
            strata[group_name,i].update(q_family=probability(q),q_original=raw[i-1]["p_bh_scientific"])
    assert len(recon)==12
    assert len(read(P1/"pilot_count_reconciliation.tsv"))==12
    flow = read(P1/"pilot_count_reconciliation.tsv")
    for i,row in enumerate(flow,2):
        compare("Pilot counts",i,"recomputed",row["recomputed"],row["prior"],rel=0)
    REPLAY["pilot_flow"] = flow


def trial_audit():
    """Independent score intervals for the two proportions and Wald RR."""
    def wilson(x,n):
        p = x/n
        midpoint = (2*x+Z*Z)/(2*(n+Z*Z))
        half = Z*math.sqrt(Z*Z+4*x*(1-p))/(2*(n+Z*Z))
        return midpoint-half, midpoint+half
    for sheet in ("S16","S18","S41","S51","Fig4_data"):
        rows = TABLES[sheet]
        for i,r in enumerate(rows,2):
            user_fields = ("a_treatment","n_treatment","a_comparator","n_comparator")
            alt = ("affected_treatment","at_risk_treatment","affected_comparator","at_risk_comparator")
            fields = user_fields if r.get("a_treatment") is not None else alt
            a,n1,c,n0 = [integer(r[k]) for k in fields]
            assert 0<=a<=n1 and 0<=c<=n0 and min(n1,n0)>0
            double = a==c==0
            corrected = int(not double and min(a,n1-a,c,n0-c)==0)
            rr = (None,None,None) if double else wald((a,n1-a,c,n0-c),"prr")
            p,q = a/n1,c/n0
            low1,high1 = wilson(a,n1)
            low0,high0 = wilson(c,n0)
            delta = p-q
            rd = (delta,delta-math.hypot(p-low1,high0-q),delta+math.hypot(high1-p,q-low0))
            fields = ("rr","rr_ci_low","rr_ci_high","zero_cell_correction") if sheet!="S41" else (
                "trial_rr","trial_rr_ci_low","trial_rr_ci_high","trial_rr_zero_cell_correction")
            for k,val in zip(fields,(*rr,corrected)):
                compare(sheet+" trial",i,k,r[k],val,rel=5.01e-8,absolute=1e-12)
            if sheet!="S41":
                for k,val in zip(("risk_difference","rd_ci_low","rd_ci_high","rr_inestimable_both_zero"),
                                 (*rd,int(double))):
                    compare(sheet+" trial",i,k,r[k],val,rel=5.01e-8,absolute=1e-12)
            REPLAY["trial_replay"].append(dict(sheet=sheet,row=i,nct=r.get("nct") or r.get("trial_id"),
                pt=r.get("pt") or r.get("endpoint"),source=r.get("event_class") or r.get("trial_event_definition"),
                a=a,n1=n1,c=c,n0=n0,correction=corrected,rr=rr[0],rr_ci_low=rr[1],rr_ci_high=rr[2],
                risk_difference=rd[0] if sheet!="S41" else None,rd_ci_low=rd[1] if sheet!="S41" else None,
                rd_ci_high=rd[2] if sheet!="S41" else None))
        record_source(sheet,"submitted trial counts","Wald RR and Newcombe RD" if sheet!="S41" else "Wald RR")
    inputs = index(TABLES["S49"],"endpoint","arm")
    for i,r in enumerate(TABLES["Clinical_comparison"],2):
        ref = inputs[as_key(r,"endpoint","arm_original_trial_dose")]
        for k,j in (("denominator","safety_N"),("registry_nonserious_participants","registry_otherEvents_participants"),
                    ("sponsor_exact_TEAE_table_participants","sponsor_ADA_exact_participants"),
                    ("sponsor_minus_registry","paper_table2_image_minus_registry_nonserious")):
            compare("Clinical_comparison",i,k,r[k],ref[j],rel=0)
    for i,r in enumerate(TABLES["Clinical_inputs"],2):
        if r["endpoint"] in ("Any adverse event","Gastrointestinal adverse event"):
            endpoint = r["endpoint"] if r["endpoint"]=="Any adverse event" else "Any gastrointestinal adverse event"
            ref = next(x for x in TABLES["S50"] if x["endpoint"]==endpoint and x["arm"]==r["arm_original_trial_dose"]
                       and x["event_class"]=="AE_leading_to_treatment_stop")
            expected = (ref["affected"],ref["at_risk"])
        else:
            ref = inputs[as_key(r,"endpoint","arm_original_trial_dose")]
            expected = (ref["registry_otherEvents_participants"],ref["safety_N"])
            compare("Clinical_inputs",i,"event_occurrences",r["event_occurrences"],ref["registry_otherEvents_event_occurrences"],rel=0)
        for k,val in zip(("affected_participants","safety_denominator"),expected):
            compare("Clinical_inputs",i,k,r[k],val,rel=0)
    record_source("Clinical_comparison","S49","16 registry and sponsor count pairs and differences")
    record_source("Clinical_inputs","S49/S50","24 count and denominator pairs")
    for i,r in enumerate(TABLES["S50"],2):
        compare("S50 risk",i,"risk_percent",r["risk_percent"],100*r["affected"]/r["at_risk"],rel=5.01e-6)
    record_source("S50","submitted counts","44 percentages")
    for i,r in enumerate(TABLES["S49"],2):
        if r["paper_table2_image_participants"] is not None and r["registry_otherEvents_participants"] is not None:
            compare("S49 count difference",i,"paper_table2_image_minus_registry_nonserious",
                    r["paper_table2_image_minus_registry_nonserious"],
                    r["paper_table2_image_participants"]-r["registry_otherEvents_participants"],rel=0)
    record_source("S49","submitted counts","paper versus registry count differences where available")



def dedup_legacy(refs):
    """Audit the frozen Stage 5 appendix that was explicitly omitted from R5."""
    cells0 = read(P5/"DEDUP_STRATUM_COUNTS.tsv")
    compare_strata("Stage5_dedup", cells0)
    sets = group(cells0, "comparison","pt","estimation_plan")
    rows = []
    source = read(P5/"DEDUP_CORE_ROR.tsv")
    assert len(source) == 4
    for ordinal, src in enumerate(source,2):
        comp, pt = src["comparison"], src["pt"]
        for period, tag in (("before","before_dedup"),("after","after_dedup")):
            strata = sets[comp,pt,tag]
            assert len(strata)==8
            entry = {k[len(period)+1:]:v for k,v in src.items() if k.startswith(period+"_")}
            entry.update(comparison=comp,pt=pt,population=ALL)
            if period=="after":
                entry.update(q_bh=src["after_q_bh"],log_p=src["log_p"])
            r = replay_effect("Stage5_dedup",entry,ordinal,strata,"DEDUP_CORE_4",tag,record=period=="after")
            check_mh_support("Stage5_dedup",entry,ordinal,strata,r["output"])
            if period == "before":
                compare_reference("Stage5_dedup",ordinal,src,"before",refs[ALL,comp,pt])
            else:
                rows.append(r)
                compare("Stage5_dedup",ordinal,"change",src["post_minus_pre_ror"],
                        r["output"]["ror_mh"]-refs[ALL,comp,pt]["ror_mh"],rel=1e-10,absolute=1e-12)
    adjust("Stage5_dedup","DEDUP_CORE_4",rows,4,"p_cmh","q_bh",precision=5.01e-8)
    coverage = read(P5/"DEDUP_AUDIT_SUMMARY.tsv")
    for i,r in enumerate(coverage,2):
        n,known,uncovered,removed,after = (integer(r[k]) for k in ("selected_before","evaluable","not_covered",
                                                                  "reports_removed","selected_after"))
        assert n == known + uncovered and n-removed==after
        assert integer(r["reports_in_clusters"])-integer(r["possible_duplicate_clusters"])==removed
        compare("Stage5_dedup",i,"evaluable_pct",r["evaluable_pct"],100*known/n,rel=1e-12)
    REPLAY["historical_dedup_coverage"] = coverage


def plot_inputs():
    primary = index(TABLES["S2"],"analysis_set","comparison","pt")
    sens = index(TABLES["S3"],"analysis_set","comparison","pt")
    for name in ("Fig2_data","FigS2_data"):
        for i,r in enumerate(TABLES[name],2):
            if r.get("panel") == "profile":
                continue
            key = as_key(r,"analysis_set","comparison","pt")
            src = (primary if key in primary else sens)[key]
            check_fields(name,i,r,src,[*"abcd","ror","ci_low","ci_high","p","q_family","q_18","p_log10"],rel=1e-12)
            for k in ("p","q_family","q_18"):
                if r[k]==0:
                    u = next(item for item in UNDERFLOW if item["field"]==k and item["analysis_set"]==r["analysis_set"]
                              and item["worksheet"] in ("S2","S3"))
                    UNDERFLOW.append(dict(u,worksheet=name,row=i,source=u["worksheet"]+" row "+str(u["row"])))
        record_source(name,"S2/S3","all represented crude inputs")
    profile = index(TABLES["FigS1_data"],"drug","pt")
    original = read(P2/"pt_heatmap.tsv")
    match("FigS1_data",original,[*"abcd","n_drug","n_background","ror","ci_low","ci_high","log2_ror",
                                  "sort_order","zero_correction","no_variation"],"Stage 2 pt_heatmap",
          ("drug","pt"))
    for i,r in enumerate(TABLES["Fig2_data"],2):
        if r["panel"]=="profile":
            ref = profile[as_key(r,"drug","pt")]
            check_fields("Fig2 profile",i,r,ref,[*"abcd","n_drug","n_background","ror","ci_low","ci_high","log2_ror"],rel=1e-12)
    record_source("Fig2_data","FigS1_data","18 common-background effects")
    selection = {r["stage"]:r["n"] for r in TABLES["S1"]}
    selection["spontaneous_reports"] = sum(r["report_n"] for r in TABLES["S37"])+TABLES["S37"][0]["excluded_total_n"]
    reporter = defaultdict(int)
    months = {}
    for r in TABLES["S12"]:
        key = (r["comparison"],r["arm"])
        if r["variable"]=="reporter_qualification":
            cat = {"Consumer":"consumer","Unknown/missing":"other_or_missing","Lawyer":"other_or_missing"}.get(
                   r["category"],"known_hcp")
            reporter[key+(cat,)] += r["n"]
        elif r["variable"]=="first_receipt_month":
            months[key+(str(r["category"]),)] = r["n"]
    for i,r in enumerate(TABLES["Fig1_data"],2):
        key = (r["comparison"],r["arm"],str(r["category"]))
        if r["panel"]=="selection":
            n = selection[r["variable"]]
        elif r["panel"]=="reporter_composition":
            n = reporter[key]
        else:
            n = months[key]
        compare("Fig1 inputs",i,"n",r["n"],n,rel=0)
        if r["denominator"]:
            compare("Fig1 inputs",i,"percent",r["percent"],100*n/r["denominator"],rel=5.01e-8)
    record_source("Fig1_data","S1, S12, S37","34 count rows and percentages")
    outc = index(TABLES["S34"],"group","outcome_code")
    for i,r in enumerate(TABLES["FigS4_data"],2):
        src = outc[as_key(r,"group","outcome_code")]
        compare("FigS4 inputs",i,"n",r["n"],src["reports"],rel=0)
        check_fields("FigS4 inputs",i,r,src,["denominator","percent"],rel=1e-12)
    record_source("FigS4_data","S34","outcomes")
    s39 = index(TABLES["S39"],"comparison_group","pt")
    for i,r in enumerate(TABLES["FigS3_data"],2):
        src = s39[(r["drug"].upper()+"_PS",r["pt"].upper())]
        compare("FigS3 inputs",i,"value",r["value"],src["ebgm05"],rel=1e-12)
        compare("FigS3 inputs",i,"observed",r["observed"],src["a"],rel=0)
        check_fields("FigS3 inputs",i,r,src,["group_n","expected_e"],rel=1e-12)
    record_source("FigS3_data","S39","18 EBGM05 inputs")
    for name, source, keys in (("FigS5_data","Targeted_estimates",("analysis_id","event")),
                                ("FigS6_data","Cumulative_ROR",("comparator","event","cutoff_date"))):
        ref = index(TABLES[source],*keys)
        for ordinal,r in enumerate(TABLES[name],2):
            check_fields(name+" vs "+source,ordinal,r,ref[as_key(r,*keys)],
                         [k for k in r if k in TABLES[source][0]],rel=1e-12)
        record_source(name,source,"numeric inputs and labels")
    for i,r in enumerate(TABLES["S52"],2):
        if r["adds_comparative_cohort"]=="true":
            assert r["source_stream"]=="bibliographic"
            assert r["linked_nct"] in {s["nct"] for s in TABLES["S13"]}
    unique = {r["linked_nct"] for r in TABLES["S52"] if r["adds_comparative_cohort"]=="true"}
    assert len(unique)==12
    record_source("S52","S13","12 distinct NCTs from records marked as adding a comparative cohort")


def frequency_checks(allsets):
    frequencies = read(P2/"pt_frequency_by_arm.tsv")
    lookup = {(r["arm"],r["pt"]):integer(r["reports_with_pt"]) for r in frequencies}
    counts = {r["arm"]:integer(r["reports"]) for r in read(P2/"pt_arm_counts.tsv")}
    assert len(lookup) == len(frequencies)
    for i,((comp,pt),tbl) in enumerate(allsets.items(),1):
        t = "target_"+comp
        a = lookup.get((t,pt),0)
        c = lookup.get((comp,pt),0)
        expected = (a,counts[t]-a,c,counts[comp]-c)
        compare("S8 frequencies",i,"abcd",str(tbl),str(expected))
    record_source("S8","Stage 2 pt_frequency_by_arm and pt_arm_counts","38,661 fourfold tables")
    for i,r in enumerate(TABLES["S38"],2):
        group = r["comparison_group"]
        arm = "common_"+group.removesuffix("_ps")
        pt = r["pt"]
        compare("S38 frequencies",i,"a",r["a"],lookup.get((arm,pt),0),rel=0)
        compare("S38 frequencies",i,"group_n",r["group_n"],counts[arm],rel=0)
    record_source("S38","Stage 2 pt_frequency_by_arm and pt_arm_counts","4 groups by 12,887 exact PT")


def bayes_checks():
    matrix = TABLES["S38"]
    by_pt = group(matrix,"pt")
    priors = read("STAGE3_CASE_BAYES/provenance/07_GPS_PRIOR.tsv")
    shapes,rates,weights = (np.array([float(row[k]) for row in priors]) for k in ("shape","rate","weight"))
    assert math.isclose(sum(weights),1,rel_tol=1e-12)
    assert len(by_pt)==12887
    table = index(matrix,"comparison_group","pt")
    for pt, block in by_pt.items():
        assert len(block)==4
        total = sum(r["group_n"] for r in block)
        events = sum(r["a"] for r in block)
        assert total == 576937
        for r in block:
            a,b,c,d = cells(r)
            assert (a+b,c+d,a+c,b+d)==(r["group_n"],total-r["group_n"],events,total-events)
    estimable = []
    for i,r in enumerate(matrix,2):
        a,b,c,d = cells(r)
        exp = (a+b)*(a+c)/(a+b+c+d)
        compare("S38 margins",i,"expected_e",r["expected_e"],exp,rel=1e-13)
        compare("S38 margins",i,"ic",r["ic"],math.log2(a/exp) if a else None,rel=1e-12,absolute=1e-12)
        if exp==0:
            for k in ("ic025","ebgm","ebgm05"):
                compare("S38 zero expected",i,k,r[k],None)
            continue
        estimable.append((i,r))
        if not r["ic025_mc_interval_low"] <= r["ic025"] <= r["ic025_mc_interval_high"]:
            raise AssertionError("IC025 interval mismatch")
        if r["ic025_precision_status"] == "NEAR_ZERO_MC_UNRESOLVED":
            assert r["ic025_mc_interval_low"] <= 0 <= r["ic025_mc_interval_high"]
        assert r["ebgm05"] > 0
    v = np.array([r["a"] for _,r in estimable],dtype=float)[:,None]
    e = np.array([r["expected_e"] for _,r in estimable],dtype=float)[:,None]
    posterior_shape, posterior_rate = v+shapes, e+rates
    logs = np.log(weights)+special.gammaln(posterior_shape)-special.gammaln(shapes)+shapes*np.log(
        rates/posterior_rate)-v*np.log(posterior_rate)
    probabilities = np.exp(logs-special.logsumexp(logs,axis=1,keepdims=True))
    ebgm = np.exp((probabilities*(special.digamma(posterior_shape)-np.log(posterior_rate))).sum(axis=1))
    q05 = np.array([r["ebgm05"] for _,r in estimable])[:,None]
    cdf = (probabilities*special.gammainc(posterior_shape,q05*posterior_rate)).sum(axis=1)
    # Original EBGM05 values are serialized with 8 significant decimal digits.
    # Test whether the exact quantile falls within the rounding interval.
    half_step = 0.5 * 10.0**(np.floor(np.log10(q05)) - 7)
    lo = (probabilities*special.gammainc(posterior_shape,(q05-half_step)*posterior_rate)).sum(axis=1)
    hi = (probabilities*special.gammainc(posterior_shape,(q05+half_step)*posterior_rate)).sum(axis=1)
    for (i,r),geomean,prob,cdf_low,cdf_high in zip(estimable,ebgm,cdf,lo,hi,strict=True):
        compare("S38 EBGM",i,"ebgm",r["ebgm"],geomean,rel=5.01e-8)
        compare("S38 EBGM05",i,"conditional_cdf_within_8_digits",int(cdf_low<=0.05<=cdf_high),1,rel=0)
        if abs(prob-0.05)>2e-7:
            REPLAY["bayes_cdf_precision"].append(dict(sheet="S38",row=i,group=r["comparison_group"],pt=r["pt"],
                ebgm05=r["ebgm05"],cdf_at_rounded_value=prob,cdf_at_lower_rounding_bound=cdf_low,
                cdf_at_upper_rounding_bound=cdf_high,contains_005=int(cdf_low<=0.05<=cdf_high)))
    assert len(estimable)==51392
    for i,r in enumerate(TABLES["S39"],2):
        src = table[as_key(r,"comparison_group","pt")]
        check_fields("S39 vs S38",i,r,src,["a","b","c","d","group_n","expected_e","ic","ic025","ebgm","ebgm05",
                                            "ic025_mc_draws","ic025_mc_interval_low","ic025_mc_interval_high"],rel=1e-12)
    s8 = index(TABLES["S8"],"comparison","pt")
    for i,r in enumerate(TABLES["S40"],2):
        src = s8[as_key(r,"ror_reference","pt")]
        check_fields("S40 vs S8",i,r,src,["a","b","c","d","ror","p_fisher","bh_full","bonferroni_full",
                                            "prr","prr_ci_low","prr_ci_high"],rel=1e-12)
        ref = table["ORFORGLIPRON_PS", r["pt"].upper()]
        for field,ref_field in (("bayes_target_ic025","ic025"),("bayes_target_ebgm05","ebgm05"),
                                ("bayes_target_reports","group_n"),("bayes_target_E","expected_e")):
            compare("S40 vs S38",i,field,r[field],ref[ref_field],rel=1e-12)
    included = {r["pt"].upper() for r in TABLES["S8"] if r["upward_priority"]} | PT
    assert set(index(TABLES["S40"],"ror_reference","pt")) == {
        (drug.upper(),pt) for drug in DRUGS | {"background"} for pt in included}
    record_source("S38","Stage 3 GPS_PRIOR","51,392 EBGM and CDF at EBGM05 under frozen prior, margins and IC")
    record_source("S39","S38","all 18 refined rows")
    record_source("S40","S8/S38","117 priority and fixed-term inputs")
    REPLAY["bayes_summary"] = [dict(group=grp,rows=len(rows),estimable=sum(r["expected_e"]>0 for r in rows),
        zero_expected=sum(r["expected_e"]==0 for r in rows),near_zero_unresolved=sum(
        r["ic025_precision_status"]=="NEAR_ZERO_MC_UNRESOLVED" for r in rows),
        refined=sum((r["ic025_mc_draws"] or 0)>1000 for r in rows)) for (grp,),rows in group(matrix,"comparison_group").items()]
    return table



def replay_ic(matrix):
    """Replay primary and precision-screened IC025, preserving frozen seeds and draw counts."""
    from hashlib import sha256
    from scipy.stats import binom
    originals = read(P3/"08_BAYES_FULL_PT.tsv")
    meta = read(P4/"reuse/IC025_PRECISION_METADATA.json")
    assert SOURCES[P3/"08_BAYES_FULL_PT.tsv"]["sha256"]==meta["input_sha256"]
    assert len(originals)==len(matrix)
    rng = np.random.default_rng(20261118)
    selected = set()
    grouped = defaultdict(list)
    error = 0.0
    n_full = n_updated = 0
    def draws(tbl,n,rg):
        sample = rg.dirichlet(np.array(tbl,dtype=float)+0.5,size=n)
        x = sample[:,0]
        return np.log2(x/((x+sample[:,1])*(x+sample[:,2])))
    lo_count, hi_count = map(int,binom.ppf([.00005,.99995],1000,.025))
    for i,r in enumerate(originals,2):
        if float(r["expected_e"])==0:
            continue
        key = cells(r)
        src = matrix[as_key(r,"comparison_group","pt")]
        assert key==cells(src)
        values = draws(key,1000,rng)
        q = float(np.quantile(values,0.025))
        error = max(error,abs(q-float(r["ic025"])))
        compare("Stage 3 IC025",i,"quantile",r["ic025"],q,rel=0,absolute=1e-10)
        count = np.count_nonzero(values<=0)
        if lo_count<=count<=hi_count:
            selected.add(key)
        if src["ic025_mc_draws"]==1000:
            compare("S38 IC025",i,"quantile",src["ic025"],q,rel=0,absolute=1e-10)
            ordered = np.sort(values)
            compare("S38 IC025",i,"lower",src["ic025_mc_interval_low"],ordered[lo_count-1],rel=0,absolute=1e-10)
            compare("S38 IC025",i,"upper",src["ic025_mc_interval_high"],ordered[hi_count],rel=0,absolute=1e-10)
        grouped[key].append((i,src))
        n_full += 1
    core = {cells(r) for r in TABLES["S39"]}
    selected.update(core)
    assert len(selected)==meta["distinct_tables_refined"]
    assert all(src["ic025_mc_draws"]==1000 for tbl,rs in grouped.items() if tbl not in selected for _,src in rs)
    for tbl in sorted(selected):
        seed = sha256(("IC025_PRECISION_PATCH_V1|"+"|".join(map(str,tbl))).encode()).hexdigest()[:32]
        rg = np.random.default_rng(int(seed,16))
        sizes = (500000,) if tbl in core else (20000,100000,500000)
        tail = 0.001/(2*len(sizes))
        values = np.empty(0)
        for n in sizes:
            values = np.concatenate([values,draws(tbl,n-len(values),rg)])
            ordered = np.sort(values)
            a,b = map(int,binom.ppf([tail,1-tail],n,0.025))
            lower,upper = ordered[max(0,a-1)],ordered[min(n-1,b)]
            if lower>0 or upper<0:
                break
        q = float(np.quantile(ordered,0.025))
        status = "STABLE_POSITIVE" if lower>0 else ("STABLE_NONPOSITIVE" if upper<0 else "NEAR_ZERO_MC_UNRESOLVED")
        for i,src in grouped[tbl]:
            compare("S38 IC025 refinement",i,"draws",src["ic025_mc_draws"],n,rel=0)
            compare("S38 IC025 refinement",i,"status",src["ic025_precision_status"],status)
            for k,value in (("ic025",q),("ic025_mc_interval_low",lower),("ic025_mc_interval_high",upper)):
                compare("S38 IC025 refinement",i,k,src[k],value,rel=0,absolute=1e-10)
            n_updated += 1
    assert n_full==meta["replayed_estimable_rows"] and n_updated==meta["affected_rows"]
    REPLAY["ic025_replay"] = [dict(original_rows=n_full, original_seed=20261118, original_draws=1000,
                                refined_tables=len(selected), refined_rows=n_updated, core_rows=18,
                                max_abs_original_error=error, unresolved=sum(
                                r["ic025_precision_status"]=="NEAR_ZERO_MC_UNRESOLVED" for r in TABLES["S38"]))]
    record_source("S38","Stage 3 original seeded output and R2 precision metadata",
                  "all original IC025 values and 358 distinct refined tables")


def export_aggregate(path):
    """Optional reproducible aggregate inputs, with scientific strings restored."""
    import gzip
    import io
    path.mkdir(parents=True,exist_ok=False)
    restored = {(x["worksheet"],x["row"],x["field"]):x["source_value"] for x in UNDERFLOW}
    for name in AGGREGATE:
        rows = TABLES[name]
        fields = list(rows[0])
        with (path/(name+".tsv.gz")).open("xb") as fh, gzip.GzipFile(fileobj=fh, mode="wb",mtime=0) as z:
            out = csv.DictWriter(io.TextIOWrapper(z,encoding="utf-8",newline="",write_through=True),
                                 fieldnames=fields,lineterminator="\n",delimiter="\t")
            out.writeheader()
            for i,r in enumerate(rows,2):
                out.writerow({k: restored.get((name,i,k),v) for k,v in r.items()})


def read_aggregate(path):
    import gzip
    for name in AGGREGATE:
        file = path/(name+".tsv.gz")
        with file.open("rb") as fh:
            SOURCES[file.name] = dict(source=file.name,bytes=file.stat().st_size,sha256=file_digest(fh,"sha256").hexdigest())
        with gzip.open(file,"rt",encoding="utf-8",newline="") as fh:
            rows = list(csv.DictReader(fh,delimiter="\t"))
        for row in rows:
            if "family_size_planned" in row:
                row["family_size_planned"] = integer(row["family_size_planned"])
        TABLES[name] = rows


def finish(out, start):
    report = []
    for key, counts in CHECKS.items():
        report.append(dict(check=key,checked=counts["checked"],underflow=counts["underflow"],
                           failures=counts["failures"],status="FAIL" if counts["failures"] else "PASS"))
    if AGG is None:
        for item in UNDERFLOW:
            loc = item["worksheet"]
            j = item["row"]
            field = item["field"]
            if loc in ("S2","S3","S8"):
                candidates = REPLAY["six_term_replay"] + REPLAY["s8_core_replay"]
                row = next(r for r in candidates if r["sheet"]==loc and r["row"]==j)
            elif loc == "S40":
                row = next(r for r in REPLAY["s8_core_replay"] if r["comparison"]==item["comparison"] and r["pt"]==item["pt"])
            else:
                row = next(r for r in REPLAY["six_term_replay"] if r["analysis_set"]==item["analysis_set"]
                       and r["comparison"]==item["comparison"] and r["pt"]==item["pt"])
            item["recalculated"] = row["p" if field=="p_fisher" else field]
        assert len(UNDERFLOW)==29
    REPLAY["family_replay"] = FAMILIES
    REPLAY["underflows"] = UNDERFLOW
    REPLAY["source_manifest"] = list(SOURCES.values())
    REPLAY["check_summary"] = report
    for key, rows in REPLAY.items():
        if rows:
            write(out/(key+".tsv"),rows)
    write(out/"discrepancies.tsv", ERRORS, ["check","row","field","recorded","expected"])
    info = dict(started_utc=start,finished_utc=datetime.now(timezone.utc).isoformat(),
                python=sys.version.split()[0],numpy=np.__version__,scipy=__import__("scipy").__version__,
                mode="aggregate" if AGG is not None else "historical",
                source_files=len(SOURCES),checks=sum(r["checked"] for r in report),
                failures=len(ERRORS),family_adjustments=len(FAMILIES),underflow_cells=len(UNDERFLOW))
    if AGG is None:
        info.update(openpyxl=__import__("openpyxl").__version__)
    (out/"run.json").write_text(json.dumps(info,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(info))
    return 1 if ERRORS else 0


def main():
    global ROOT, AGG
    if not __debug__:
        raise SystemExit("Run without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project-root",type=Path,default=Path.cwd())
    parser.add_argument("--workbook",type=Path,default=Path("JEI_Submission/Supplementary/ESM_2.xlsx"))
    parser.add_argument("--aggregate",type=Path,help="Read only the compressed aggregate TSVs")
    parser.add_argument("--export-inputs",type=Path,help="Export selected aggregate tables to a fresh directory")
    parser.add_argument("--out",type=Path,required=True)
    args = parser.parse_args()
    start = datetime.now(timezone.utc).isoformat()
    ROOT, AGG = args.project_root.resolve(), args.aggregate
    if args.out.exists() or (args.export_inputs and args.export_inputs.exists()):
        raise SystemExit("Choose new output locations")
    if AGG is None:
        read_workbook(args.workbook)
        source_checks()
        verify_field_counts()
        timeline()
        trial_audit()
    else:
        read_aggregate(AGG)
    allsets = replay_crude()
    refs = reporter_analysis()
    restricted_analysis(refs)
    if AGG is None:
        dedup_legacy(refs)
        plot_inputs()
        frequency_checks(allsets)
        bayes_matrix = bayes_checks()
        replay_ic(bayes_matrix)
    if args.export_inputs:
        export_aggregate(args.export_inputs)
    args.out.mkdir(parents=True,exist_ok=False)
    return finish(args.out,start)


if __name__=="__main__":
    raise SystemExit(main())

