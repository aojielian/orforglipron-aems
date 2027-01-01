"""Recalculate the study's four groups of stratified comparisons.

Python 3.11+ stdlib only. Supply a new local output directory.
The cells are input. The reference files are consulted only after estimation.
"""
import gzip
from pathlib import Path
from math import isclose, log
import csv
import sys
from collections import defaultdict
from math import erfc, exp, sqrt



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



ROOT = Path(__file__).resolve().parents[1] / 'study_tables'
COMMON = ['population', 'estimation_plan', 'comparison', 'pt']
GROUPS = [
    ('Joint', ['analysis_id', 'event'], 48, 0),
    ('Core', ['cohort', 'window', 'spec', 'model', 'event'], 4458, 302),
    ('XML', COMMON, 48, 0),
    ('Therapy', ['analysis']+COMMON, 720, 117)
]


def read(f):
    with gzip.open(f, 'rt', encoding='utf-8', newline='') as inp:
        yield from csv.DictReader(inp, delimiter='\t')


def check(value, expected):
    if value == 'NA' and expected == 'NA':
        return
    if 'NA' in (value, expected) or not isclose(float(value), float(expected),
                                              abs_tol=2e-12, rel_tol=1e-10):
        raise ValueError(f'Observed {value} does not match {expected}')


def replay(out):
    if not __debug__:
        raise SystemExit('Run without Python optimization.')
    out.mkdir(mode=0o700, exist_ok=False)
    for name, keys, total, missing in GROUPS:
        group = defaultdict(list)
        for r in read(ROOT / (name+'_strata.tsv.gz')):
            k = tuple(r[z] for z in keys)
            cells = [int(r[col]) for col in 'abcd']
            assert min(cells)>=0 and int(r['stratum']) == len(group[k])+1
            group[k].append(cells)
        results = {k:estimate(v) for k,v in group.items()}
        assert len(results) == total and sum(v[0]=='NA' for v in results.values()) == missing
        q = adjust(results) if name=='Joint' else {}
        seen = set()
        for row in read(ROOT / (name+'_reference.tsv.gz')):
            k = tuple(row[z] for z in keys)
            assert k not in seen
            seen.add(k)
            a,b,c,p = results[k]
            for key,x in [('ror_mh',a),('ci_low',b),('ci_high',c),
                          ('log_p',log(p) if p!='NA' else p)]:
                check(x,row[key])
            if name=='Joint':
                check(q.get(k,'NA'),row['q_joint_bh12'])
        assert set(results)==seen
        with (out / (name+'_estimates.tsv')).open('x', newline='') as f:
            w = csv.writer(f,delimiter='\t',lineterminator='\n')
            w.writerow(keys+['ROR','lower95','upper95','P','BH12'])
            for k,v in results.items():
                w.writerow([*k,*v,q.get(k,'NA')])
        print(f'{name}: {total} rows, {missing} not estimable. PASS')


if __name__=='__main__':
    if len(sys.argv)!=2:
        raise SystemExit('Usage: python3 code/replay_strata.py NEW_DIRECTORY')
    replay(Path(sys.argv[1]))
