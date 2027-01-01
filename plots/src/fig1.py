"""JEI Fig. 1. Regenerate from the frozen aggregate report counts in Fig1_data.tsv."""
from pathlib import Path
from xml.sax.saxutils import escape
import csv, math

ROOT = Path(__file__).resolve().parents[1]
with (ROOT / 'data' / 'Fig1_data.tsv').open(encoding='utf-8', newline='') as src:
    rows = list(csv.DictReader(src, delimiter='\t'))
sel = {r['variable']: int(r['n']) for r in rows if r['panel'] == 'selection'}
groups = ['orforglipron','semaglutide','tirzepatide']
categories = ['consumer','known_hcp','other_or_missing']
months = ['Apr','May','Jun','Jul','Aug','Sep']
assert len(rows)==34 and len(sel)==7
def values(panel, drug, keys):
    part = {r['category']:r for r in rows if r['panel']==panel and r['group']==drug}
    assert set(part)==set(keys)
    total = sum(int(r['n']) for r in part.values())
    for r in part.values():
        assert int(r['denominator'])==total
        assert math.isclose(100*int(r['n'])/total,float(r['percent']),abs_tol=1e-7)
    return total, [100*int(part[k]['n'])/total for k in keys]
reporter = [values('reporter_composition',g,categories) for g in groups]
monthly = [values('monthly_receipt',g,[f'2026{i:02d}' for i in range(4,10)]) for g in groups]
assert [r[0] for r in monthly]==[r[0] for r in reporter]==[sel['target_ps_spont'],23257,36798]
other=sel['spontaneous_reports']-sel['target_ps_spont']-sel['background_spont']
assert other==8

W,H=1270,906
ink='#162F44'; mid='#466073'; grid='#D6E1E6'; teal='#006C70'; purple='#5D488A'; orange='#BA581F'
out=[f'<svg xmlns="http://www.w3.org/2000/svg" width="174mm" height="{174*H/W:.3f}mm" viewBox="0 0 {W} {H}">',
     '<title>Report selection, reporter composition and month of first FDA receipt</title>',
     '<desc>Selection of orforglipron reports and a target-free reporting background in April to September 2026. Stacked bars and lines describe the distribution of reports within each cohort.</desc>',
     '<rect width="100%" height="100%" fill="white"/>']
add=out.append
def text(x,y,val,size=21,c=ink,bold=False,align='start',rotate=None):
    tr='' if rotate is None else f' transform="rotate({rotate} {x} {y})"'
    add(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{700 if bold else 400}" font-family="Arial, Liberation Sans, sans-serif" fill="{c}" text-anchor="{align}"{tr}>{escape(str(val))}</text>')
def line(x,y,x2,y2,c=grid,w=1.4,dash=None):
    d='' if not dash else f' stroke-dasharray="{dash}"'
    add(f'<line x1="{x:.3f}" y1="{y:.3f}" x2="{x2:.3f}" y2="{y2:.3f}" stroke="{c}" stroke-width="{w}"{d}/>')
def rect(x,y,w,h,f,stroke='none',sw=1.5):
    add(f'<rect x="{x:.3f}" y="{y}" width="{w:.3f}" height="{h}" fill="{f}" stroke="{stroke}" stroke-width="{sw}"/>')
def head(x,y,x2,key,name):
    text(x,y,key,27,teal,True)
    text(x+34,y,name,23,ink,True)
    line(x,y+18,x2,y+18,ink,2)
def arrow(x,y,y2):
    line(x,y,x,y2-8,mid,2)
    add(f'<path d="M{x},{y2} l-6,-10 h12 Z" fill="{mid}"/>')
def marker(i,x,y):
    color=[teal,purple,orange][i]
    if i==0:
        add(f'<circle cx="{x}" cy="{y}" r="7" fill="{color}" stroke="white" stroke-width="1.4"/>')
    elif i==1:
        rect(x-6.7,y-6.7,13.4,13.4,color,'white',1.4)
    else:
        add(f'<path d="M{x},{y-9} l9,9 -9,9 -9,-9 Z" fill="{color}" stroke="white" stroke-width="1.4"/>')

# Counts track frozen versions up to spontaneous-report eligibility.
add('<g id="a_selection">')
head(16,39,500,'a','Report selection')
stage=[('demo_rows','Quarterly report versions'),
       ('latest_caseids','Latest version per case'),
       ('after_deletion','After FDA deletions'),
       ('eligible_initial_window','First FDA receipt, Apr–Sep 2026'),
       ('spontaneous_reports','Spontaneous reports')]
for i,(key,caption) in enumerate(stage):
    y=83+116*i
    add(f'<g id="{key}">')
    rect(50,y,416,80,'white' if i<4 else '#EFF4F6','#9DB1BD',1.6)
    text(258,y+32,caption,21,ink,False,'middle')
    text(258,y+62,f"{sel[key]:,}",24,ink,True,'middle')
    if i<4: arrow(258,y+81,y+114)
    add('</g>')
line(258,628,258,646,mid,2)
line(133,646,383,646,mid,2)
for x in [133,383]: arrow(x,645,671)
for x,key,lines in [(133,'target_ps_spont',['Orforglipron as','primary suspect']),
                    (383,'background_spont',['No orforglipron','mention'])]:
    rect(x-117,673,234,117,'#EBF6F5' if x==133 else '#F4F7F8',teal if x==133 else '#9DB1BD',1.8)
    for j,t in enumerate(lines):text(x,705+j*25,t,21,ink,False,'middle')
    text(x,768,f"{sel[key]:,}",25,teal if x==133 else ink,True,'middle')
text(16,837,f'{other} reports mentioned orforglipron without a',21,mid)
text(16,865,'qualifying primary-suspect role.',21,mid)
add('</g>')
# Exact denominators set bar widths. Only printed percentages are rounded.
add('<g id="b_reporter">')
head(554,39,1254,'b','Reporter composition')
colors=['#254860','#81ACBB','#E1E9ED']
for x,name,col in zip([557,750,896],['Consumer','HCP','Other or unknown'],colors):
    rect(x,87,22,18,col)
    text(x+33,104,name,21)
start=721; width=515
for i,(n,parts) in enumerate(reporter):
    y=164+77*i
    add(f'<g id="reporter_{groups[i]}">')
    text(555,y-5,groups[i].capitalize(),21)
    text(555,y+20,f'n = {n:,}',21,mid)
    x=start
    for j,part in enumerate(parts):
        w=width*part/100
        rect(x,y-22,w,44,colors[j])
        if j:line(x,y-22,x,y+22,'white',2)
        text(x+w/2,y+7,f'{part:.1f}',21,'white' if not j else ink,False,'middle')
        x+=w
    add('</g>')
line(start,363,start+width,363,mid,1.7)
for v in range(0,101,20):
    x=start+width*v/100
    line(x,363,x,370,mid,1.7)
    text(x,393,v,21,mid,False,'middle')
text(start+width/2,425,'Reports within each group (%)',21,ink,False,'middle')
add('</g>')
# Monthly shares use the full cohort denominator rather than the month's total.
add('<g id="c_monthly">')
head(554,478,1254,'c','Month of first FDA receipt')
styles=[(teal,None),(purple,'12 6'),(orange,'4 5')]
for i,x in enumerate([558,781,1021]):
    line(x,538,x+49,538,styles[i][0],3.5,styles[i][1])
    marker(i,x+24.5,538)
    text(x+60,545,groups[i].capitalize(),21)
left,right,top,base=643,1235,579,839
X=lambda i: left+21+(right-left-42)*i/5
Y=lambda val: base-(base-top)*val/50
for v in range(0,51,10):
    y=Y(v)
    line(left,y,right,y,grid if v else mid,1.4 if v else 1.7)
    text(left-15,y+7,v,21,mid,False,'end')
for i,m in enumerate(months):
    text(X(i),872,m,21,ink,False,'middle')
text(574,709,'Reports within group (%)',21,ink,False,'middle',-90)
# Put all paths behind all symbols, including those from other groups.
for i,(_,series) in enumerate(monthly):
    add(f'<g id="monthly_lines_{groups[i]}">')
    col,dash=styles[i]
    dx=(i-1)*15   # Dodge within each categorical month without altering the y values.
    for j in range(5):
        line(X(j)+dx,Y(series[j]),X(j+1)+dx,Y(series[j+1]),col,3.5,dash)
    add('</g>')
for i,(_,series) in enumerate(monthly):
    add(f'<g id="monthly_{groups[i]}">')
    dx=(i-1)*15
    for j,v in enumerate(series):
        marker(i,X(j)+dx,Y(v))
    add('</g>')
add('</g></svg>')
dest=ROOT/'figures'/'Fig_1.svg'
dest.parent.mkdir(exist_ok=True,parents=True)
dest.write_text('\n'.join(out)+'\n',encoding='utf8')
