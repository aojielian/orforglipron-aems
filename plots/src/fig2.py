"""Write a 174-mm, text-editable forest plot and count matrix using only revised values."""
from csv import DictReader
from math import exp, sqrt, isclose, log, log2
from pathlib import Path
from xml.sax.saxutils import escape

base = Path(__file__).resolve().parents[1]
with (base / 'data' / 'Fig2_data.tsv').open(encoding='utf-8', newline='') as fp:
    rows = list(DictReader(fp, delimiter='\t'))
left = {r['pt'].capitalize(): r for r in rows if r['panel'] == 'main_forest'}
right = {(r['pt'].capitalize(),r['drug']): r for r in rows if r['panel']=='profile'}
terms = ['Nausea', 'Constipation', 'Vomiting', 'Diarrhoea', 'Dehydration', 'Acute kidney injury']
groups = ['orforglipron', 'semaglutide', 'tirzepatide']
assert len(rows)==24 and set(left)==set(terms)
assert set(right)=={(term,drug) for term in terms for drug in groups}
n0 = int(left[terms[0]]['n_target'])
n1 = int(left[terms[0]]['n_background'])
n2 = int(right[terms[0],groups[0]]['n_background'])
sizes = [int(right[terms[0],drug]['n_drug']) for drug in groups]
assert [n0,n1,n2]+sizes==[3047,579742,514309,3040,22997,36591]
for row in rows:
    a,b,c,d = (int(row[k]) for k in 'abcd')
    assert a+b==int(row['n_target'] or row['n_drug']) and c+d==int(row['n_background'])
    ror = (a*d)/(b*c)
    h = exp(1.959963984540054*sqrt(1/a+1/b+1/c+1/d))
    assert all(isclose(float(row[k]),v,rel_tol=5e-6) for k,v in
               [('ror',ror), ('ci_low',ror/h), ('ci_high',ror*h)])
    if row['panel']=='profile':
        assert isclose(float(row['log2_ror']), log2(ror),abs_tol=1e-10)
        assert a+b==sizes[groups.index(row['drug'])] and c+d==n2
    else:
        assert a+b==n0 and c+d==n1
        assert (int(row['sparse'])==1)==(row['pt']=='ACUTE KIDNEY INJURY')
# Keep the monochrome description in the caption tied to this exact matrix.
assert {term for (term, drug),r in right.items() if float(r['ror'])<1}=={'Acute kidney injury'}
assert all(float(right['Acute kidney injury',drug]['ror'])<1 for drug in groups)
W,H=1270,608
ink,mid,grid,teal='#162F44','#466073','#D6E1E6','#006C70'
s=[f'<svg xmlns="http://www.w3.org/2000/svg" width="174mm" height="{174*H/W:.3f}mm" viewBox="0 0 {W} {H}">',
   '<title>Reporting profiles of six adverse-event terms</title>',
   '<desc>Panel a shows reporting odds ratios for orforglipron. Panel b compares three mutually exclusive primary-suspect report groups against a different, common background. Each matrix cell displays a count and is shaded by the log base 2 reporting odds ratio.</desc>',
   '<defs><linearGradient id="scale"><stop offset="0" stop-color="#215887"/><stop offset="0.5" stop-color="#F8F9F6"/><stop offset="1" stop-color="#A33C13"/></linearGradient></defs>',
   f'<rect width="{W}" height="{H}" fill="white"/>']
add = s.append
def label(x,y,t,size=21,bold=False,c=ink,anchor='start'):
    add(f'<text x="{x:.3f}" y="{y}" font-family="Arial, Liberation Sans, sans-serif" font-size="{size}" font-weight="{700 if bold else 400}" fill="{c}" text-anchor="{anchor}" style="font-variant-numeric:tabular-nums">{escape(str(t))}</text>')
def line(x,y,u,v,c=grid,w=1.4,dash=''):
    d=f' stroke-dasharray="{dash}"' if dash else ''
    add(f'<line x1="{x:.3f}" y1="{y}" x2="{u:.3f}" y2="{v}" stroke="{c}" stroke-width="{w}"{d}/>')
def rect(x,y,w,h,color):
    add(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{color}"/>')
def scale(x):
    assert 0.01<=x<=20
    return 284 + 311*log(x/.01)/log(2000)
def fill(z):
    # Piecewise sRGB interpolation, matching the SVG gradient with saturation at ±4.
    t=min(1,abs(z)/4)
    rgb=[round(a+(b-a)*t) for a,b in zip((248,249,246),(33,88,135) if z<0 else (163,60,19))]
    v=[k/255 for k in rgb]
    lum=sum(w*(c/12.92 if c<=.04045 else ((c+.055)/1.055)**2.4) for w,c in zip([.2126,.7152,.0722],v))
    return '#%02X%02X%02X'%tuple(rgb),'#081824' if lum>.203 else 'white'
def diamond(x,y):
    add(f'<path d="M{x:.3f} {y-8} l8 8 -8 8 -8 -8 Z" stroke="{ink}" fill="white" stroke-width="2.5"/>')

top,step=147,60
bottom=top+6*step
add('<g id="orforglipron-forest">')
label(16,35,'a',27,True,teal)
label(51,35,'Orforglipron vs background',23,True)
label(16,70,f'{n0:,} primary-suspect reports vs {n1:,} reports without orforglipron',21,False,mid)
line(16,87,811,87,ink,2)
label(16,124,'Reported event',21,True)
label(248,124,'n',21,True,ink,'end')
label(440,124,'ROR',21,True,ink,'middle')
label(811,124,'ROR (95% CI)',21,True,ink,'end')
for i in range(7):
    line(16,top+step*i,811,top+step*i)
for tick in [.01,.1,1,10]:
    x=scale(tick)
    line(x,top,x,bottom,mid if tick==1 else grid,2 if tick==1 else 1.15,'6 5' if tick==1 else '')
    line(x,bottom,x,bottom+6,mid,1.6)
    label(x,bottom+30,tick,21,tick==1,mid,'middle')
for i,term in enumerate(terms):
    r=left[term]
    y=top+step*i+step//2
    lo,v,hi=[float(r[k]) for k in ('ci_low','ror','ci_high')]
    a,x,b=[scale(k) for k in (lo,v,hi)]
    assert a<=x<=b
    sparse=int(r['sparse'])
    col=ink if sparse else teal
    add(f'<g id="estimate-{i+1}">')
    label(16,y+7,term.replace('Diarrhoea','Diarrhea'))
    label(248,y+7,r['a'],21,False,ink,'end')
    line(a,y,b,y,col,2.6)
    # Use slim extended end caps so short CIs remain visible beside the symbol.
    for u in [a,b]: line(u,y-8.5,u,y+8.5,col,1.7)
    if sparse: diamond(x,y)
    else: add(f'<circle cx="{x:.3f}" cy="{y}" r="3.5" fill="{col}"/>')
    label(811,y+7,f'{v:.2f} ({lo:.2f}–{hi:.2f})',21,False,ink,'end')
    add('</g>')
line(scale(.01),bottom,scale(20),bottom,mid,1.6)
label(440,574,'ROR (log scale)',21,False,mid,'middle')
diamond(26,565)
sparse_count, = [int(r['a']) for r in left.values() if int(r['sparse'])]
label(45,572,f'Sparse estimate (n = {sparse_count})',21,False,mid)
add('</g>')
add('<g id="three-drug-matrix">')
label(849,35,'b',27,True,teal)
label(883,35,'Shared background',23,True)
label(849,70,f'{n2:,} reports without any study drug',21,False,mid)
line(849,87,1254,87,ink,2)
for j,(drug,abbr) in enumerate(zip(groups,['OFG','SEMA','TZP'])):
    x=849+j*135
    label(x+67.5,111,abbr,21,True,ink,'middle')
    label(x+67.5,136,f'N = {sizes[j]:,}',21,False,mid,'middle')
    for i,term in enumerate(terms):
        r=right[term,drug]
        y=top+step*i
        color,fg=fill(float(r['log2_ror']))
        add(f'<g id="cell-{j+1}-{i+1}">')
        rect(x+1,y+1,133,step-2,color)
        label(x+67.5,y+step//2+8,f'{int(r["a"]):,}',22,True,fg,'middle')
        add('</g>')
rect(868,522,366,13,'url(#scale)')
for i,z in enumerate(['−4','−2','0','2','≥4']):
    label(868+366*i/4,558,z,21,False,mid,'middle')
label(1051,587,'Color by log₂ ROR · Counts in cells',21,False,mid,'middle')
add('</g></svg>')
dest=base/'figures'/'Fig_2.svg'
dest.parent.mkdir(exist_ok=True)
dest.write_text('\n'.join(s)+'\n',encoding='utf-8')
