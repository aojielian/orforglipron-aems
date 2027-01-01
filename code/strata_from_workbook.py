"""Stratified reporting odds. Run with the path to ESM_2.xlsx."""
import csv
import sys
from collections import defaultdict
from math import erfc, exp, sqrt
from openpyxl import load_workbook


def estimate(cells):
    # Rows contain a, b, c, d, with orforglipron in a and b.
    R = S = P = Q = T = diff = var = 0.0
    for a, b, c, d in cells:
        n = a + b + c + d
        if min(a+b, c+d, a+c, b+d) == 0:
            continue
        r, s = a*d/n, b*c/n
        u, v = (a+d)/n, (b+c)/n
        R += r
        S += s
        P += u*r
        Q += u*s + v*r
        T += v*s
        diff += (a*d - b*c)/n
        var += (a+b)*(c+d)*(a+c)*(b+d)/(n*n*(n-1))
    if min(R, S, var) <= 0:
        return ["NA"] * 4
    odds = R/S
    se = sqrt((P/R**2 + Q/(R*S) + T/S**2)/2)
    h = exp(1.959963984540054*se)
    p = erfc(abs(diff)/sqrt(2*var))
    return [odds, odds/h, odds*h, p]


def tabulate(ws, keys):
    rows = ws.iter_rows(values_only=True)
    headers = list(next(rows))
    group = defaultdict(list)
    for row in rows:
        if row[0] is None:
            continue
        rec = dict(zip(headers, row))
        k = tuple(rec[name] for name in keys)
        counts = [int(rec[x]) for x in "abcd"]
        assert min(counts) >= 0
        group[k].append(counts)
    return {k: estimate(g) for k, g in group.items()}


def adjust(results):
    # Six terms by two formulations in US weight management.
    family = {"US_WM_ORAL", "US_WM_INJECTABLE"}
    pairs = [k for k in results if k[0] in family]
    assert len(pairs) == 12
    valid = sorted((results[k][3], k) for k in pairs
                   if results[k][3] != "NA")
    q, limit = {}, 1.0
    for rank in range(len(valid), 0, -1):
        p, key = valid[rank-1]
        limit = min(limit, p*12/rank)
        q[key] = limit
    return q


wb = load_workbook(sys.argv[1], read_only=True, data_only=True)
common = ["population", "estimation_plan", "comparison", "pt"]
for tab, keys, total in [
    ("Joint_strata", ["analysis_id", "event"], 48),
    ("Core_strata", ["cohort", "window", "spec", "model", "event"], 4458),
    ("XML_strata", common, 48),
    ("Therapy_strata", ["analysis"] + common, 720)
]:
    results = tabulate(wb[tab], keys)
    assert len(results) == total
    adjusted = adjust(results) if tab == "Joint_strata" else {}
    fields = ["ROR", "lower95", "upper95", "P", "BH12"]
    with open(tab + "_output.csv", "x", newline="") as fh:
        output = csv.writer(fh)
        output.writerow(keys + fields)
        for k, values in results.items():
            output.writerow([*k, *values, adjusted.get(k, "NA")])
wb.close()
