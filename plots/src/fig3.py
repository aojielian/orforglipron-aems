"""Build an editable 22-point forest plot directly from the revised tables.
Run python3 src/fig3.py. Python 3.9+, standard library.
"""
from pathlib import Path
from xml.sax.saxutils import escape
from math import log
import csv

ROOT = Path(__file__).resolve().parents[1]
DEST = ROOT / 'figures'
def read(sheet):
    with (ROOT/'data'/(sheet+'.tsv')).open(encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))

raw = read('Fig3_data')
data = {(r['comparison'], r['display_setting'], r['pt']):r for r in raw}
joint = {(r['analysis_id'],r['event']):r for r in read('Joint_estimates')}
assert len(raw)==len(data)==16 and len(joint)==48
settings = ['All indications','Weight management','Weight management + sex','Expanded indications']
ids = ['US_WM_SEMA','US_WM_ORAL','US_WM_INJECTABLE']
events = ['NAUSEA','CONSTIPATION']
for event in events:
    assert [int(joint[q,event]['selected_comparator_n']) for q in ids]==[6733,1337,5327]
    assert [int(joint[q,event]['both_arm_comparator_n']) for q in ids]==[6729,1335,5325]
    assert {int(joint[q,event]['selected_target_n']) for q in ids}=={2311}
    assert {int(joint[q,event]['both_arm_target_n']) for q in ids}=={2311}
    assert all(joint[q,event]['status']=='ESTIMABLE' for q in ids)
for r in raw:
    assert r['estimation_plan']==('reporter_quarter_sex' if r['display_setting']==settings[2] else 'reporter_quarter')

groups = [
 ('a','Orforglipron vs semaglutide','semaglutide',settings,110),
 ('b','Orforglipron vs tirzepatide','tirzepatide',settings,361),
 ('c','Orforglipron vs semaglutide formulations in US weight-management reports','semaglutide',ids,612)
]
ink='#162F44'; mid='#466073'; grid='#D6E1E6'; teal='#006C70'; violet='#5D488A'
W,H=1270,903
s=[f'<svg xmlns="http://www.w3.org/2000/svg" width="174mm" height="{174*H/W:.3f}mm" viewBox="0 0 {W} {H}">',
   '<title>Orforglipron reporting odds relative to two active comparators</title>',
   '<desc>Twenty-two estimates for nausea and constipation. Intervals are nominal 95% confidence intervals. Panel c restricts both groups to US weight management reports and varies the semaglutide formulation.</desc>',
   '<rect width="100%" height="100%" fill="white"/>']
add=s.append
def label(x,y,t,size=21,bold=False,c=ink,anchor='start'):
    add(f'<text x="{x}" y="{y}" font-family="Arial, Liberation Sans, sans-serif" font-size="{size}" font-weight="{700 if bold else 400}" fill="{c}" text-anchor="{anchor}" style="font-variant-numeric:tabular-nums">{escape(str(t))}</text>')
def line(x,y,u,v,c=grid,w=1.4,dash=''):
    d=f' stroke-dasharray="{dash}"' if dash else ''
    add(f'<line x1="{x:.3f}" y1="{y}" x2="{u:.3f}" y2="{v}" stroke="{c}" stroke-width="{w}"{d}/>')
def scale(x,r):
    assert .89<=r<=3.4
    return x+201*log(r/.89)/log(3.4/.89)
def point(x,y,square,c):
    if square: add(f'<rect x="{x-6:.3f}" y="{y-6}" width="12" height="12" fill="{c}" stroke="white" stroke-width="1.3"/>')
    else: add(f'<circle cx="{x:.3f}" cy="{y}" r="6.9" fill="{c}" stroke="white" stroke-width="1.3"/>')
starts=[442,855]
terms=['Nausea','Constipation']
label(16,46,'Analysis',22,True)
label(339,30,'Selected reports',21,True,ink,'middle')
label(339,56,'OFG vs comparator',21,False,mid,'middle')
for x,name in zip(starts,terms):
    label(x+100,46,name,23,True,ink,'middle')
    label(x+398,46,'ROR (95% CI)',21,True,ink,'end')
line(14,72,1254,72,ink,2)
n=0
for panel,title,drug,keys,top in groups:
    add(f'<g id="panel_{panel}">')
    label(16,top,panel,27,True,teal)
    label(50,top,title,23,True)
    bottom=top+15+46*len(keys)
    for i in range(1,len(keys),2):
        add(f'<rect x="14" y="{top+15+46*i}" width="1240" height="46" fill="#EFF5F5"/>')
    line(14,top+15,1254,top+15)
    for x in starts:
        for tick in [1,1.5,2,3]:
            pos=scale(x,tick)
            line(pos,top+15,pos,bottom,mid if tick==1 else grid,1.9 if tick==1 else 1.1,'5 4' if tick==1 else '')
            if panel=='c':label(round(pos,3),bottom+26,tick,21,False,mid,'middle')
    for i,key in enumerate(keys):
        y=top+38+46*i
        name=(['All formulations','Oral evidence','Injectable evidence'][i] if panel=='c'
              else ['All indications','Weight management','WM stratified by sex','Expanded indications'][i])
        label(16,y+7,name,21)
        count=set()
        for event,x,col in zip(events,starts,[teal,violet]):
            r=joint[key,event] if panel=='c' else data[drug,key,event]
            a,b,d=[float(r[v]) for v in ['ror_mh','ci_low','ci_high']]
            count.add((int(r['selected_target_n']),int(r['selected_comparator_n'])))
            assert b<=a<=d
            u,m,v=scale(x,b),scale(x,a),scale(x,d)
            add(f'<g id="{panel}_{i+1}_{event}">')
            line(u,y,v,y,col,3.5)
            for pos in [u,v]:line(pos,y-5,pos,y+5,col,2.3)
            point(m,y,key==settings[2],col)
            label(x+398,y+7,f'{a:.2f} ({b:.2f}–{d:.2f})',21,False,ink,'end')
            add('</g>')
            n+=1
        assert len(count)==1
        a,b=count.pop()
        label(339,y+7,f'{a:,} vs {b:,}',21,False,ink,'middle')
    line(14,bottom,1254,bottom)
    add('</g>')
for x in starts:label(x+100,bottom+55,'ROR (log scale)',21,False,mid,'middle')
line(14,835,1254,835)
label(16,872,'Stratification',21,True)
point(180,865,False,ink);label(197,872,'Reporter and quarter',21)
point(432,865,True,ink);label(449,872,'Reporter, quarter and sex',21)
label(1253,872,'OFG, orforglipron. WM, weight management.',21,False,mid,'end')
add('</svg>')
assert n==22
DEST.mkdir(parents=True,exist_ok=True)
(DEST/'Fig_3.svg').write_text('\n'.join(s)+'\n',encoding='utf-8')
