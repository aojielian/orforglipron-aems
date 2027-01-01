"""Sensitivity of the eight ACHIEVE-3 symptom contrasts to the source used.

Compare distinct, overlapping endpoints. No pooling of counts across sources.
The risk ratios are calculations from counts, not publisher-reported tests.
"""
import csv
import sys
from pathlib import Path
from verify_achieve3 import estimate, METRICS

DATA = Path(__file__).resolve().parents[1]/'study_tables/achieve3_counts.tsv'
PAIRS = [('12 mg Orforglipron','7 mg Semaglutide'),
         ('36 mg Orforglipron','14 mg Semaglutide')]


def main():
    with DATA.open(encoding='utf-8') as stream:
        rows = list(csv.DictReader(stream, delimiter='\t'))
    tab = {(r['term'],r['arm']):r for r in rows}
    if len(rows)!=16 or len(tab)!=16 or any(
        int(x['table2_teae'])!=int(x['sponsor_teae']) for x in rows):
        raise ValueError('Check the evidence table.')
    if sum(int(x['table2_teae'])!=int(x['registry_nonserious']) for x in rows)!=10:
        raise ValueError('Unexpected number of source differences.')
    w = csv.writer(sys.stdout, delimiter='\t', lineterminator='\n')
    w.writerow(['term','orforglipron','oral_semaglutide','endpoint','a','N1',
                'c','N0',*METRICS,'RR_interval_contains_1'])
    changed = []
    for term in dict.fromkeys(r['term'] for r in rows):
        for drug, ref in PAIRS:
            x,y = tab[term,drug], tab[term,ref]
            limits = []
            for source in ('table2_teae','registry_nonserious'):
                c = [int(z[f]) for z in (x,y) for f in (source,'N')]
                rr = estimate(*c)
                includes = rr[1] <= 1 <= rr[2]
                limits.append(includes)
                w.writerow([term, drug,ref,source,*c,*rr,int(includes)])
            if limits[0]!=limits[1]:
                changed.append((term,drug,ref))
    if changed != [('Nausea', *PAIRS[1])]:
        raise ValueError('Unexpected source sensitivity')
    print('PASS: 16 source-specific RRs. One pair changed interval status.',file=sys.stderr)


if __name__=='__main__':
    main()
