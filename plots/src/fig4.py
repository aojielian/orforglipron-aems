"""Editable ACHIEVE-3 forest plot from the 12 revised Fig4_data rows. Standard library."""
from pathlib import Path
from math import log, exp, sqrt, isclose
from xml.sax.saxutils import escape
import csv

root = Path(__file__).resolve().parents[1]
with (root / 'data' / 'Fig4_data.tsv').open(encoding='utf-8-sig', newline='') as f:
    source = list(csv.DictReader(f, delimiter='\t'))
groups = [
    ('a', 'Treatment-emergent gastrointestinal adverse events', ['Nausea','Constipation','Vomiting','Diarrhoea']),
    ('b', 'Treatment discontinuation', ['Any AE','GI AE']),
]
pairs = {(12,7):(424,426), (36,14):(423,425)}
data = {}
for row in source:
    assert row['nct']=='NCT06045221'
    a = row['plot_panel']=='lancet_teae_symptoms'
    assert row['event_class']==('TEAE' if a else 'AE_leading_to_treatment_stop')
    name=row['pt' if a else 'display_endpoint']
    drugs = ('treatment_group','comparator_group') if a else ('treatment','comparator')
    pair = tuple(int(row[k].split()[0]) for k in drugs)
    fields = (('a_treatment','n_treatment','a_comparator','n_comparator') if a else
              ('affected_treatment','at_risk_treatment','affected_comparator','at_risk_comparator'))
    x,n,y,m=(int(row[k]) for k in fields)
    assert (n,m)==pairs[pair] and 0<x<=n and 0<y<=m
    rr,lo,hi=(float(row[k]) for k in ('rr','rr_ci_low','rr_ci_high'))
    r=(x/n)/(y/m)
    h=exp(1.959963984540054*sqrt(1/x-1/n+1/y-1/m))
    assert all(isclose(u,v,abs_tol=6e-8) for u,v in zip((r,r/h,r*h),(rr,lo,hi)))
    assert (name,pair) not in data
    data[name,pair]=(x,n,y,m,rr,lo,hi)
assert len(data)==len(source)==12
assert data['Nausea',(36,14)][:4]==(114,423,90,425)
assert 1.002 < data['GI AE',(36,14)][5] < 1.003

W,H=1270,809
ink='#162F44'; secondary='#466073'; rule='#D6E1E6'
teal='#006C70'; rust='#BA581F'
font='Arial, Liberation Sans, sans-serif'
svg=[f'<svg xmlns="http://www.w3.org/2000/svg" width="174mm" height="{174*H/W:.4f}mm" viewBox="0 0 {W} {H}">',
    '<title>Gastrointestinal events and treatment discontinuation in ACHIEVE-3</title>',
    '<desc>Orforglipron compared with oral semaglutide. Circles compare 12 mg with 7 mg and squares compare 36 mg with 14 mg. Intervals represent nominal 95% confidence intervals.</desc>',
    '<rect width="100%" height="100%" fill="#FFFFFF"/>']
put=svg.append
def text(x,y,t,size=21,b=False,colour=ink,anchor='start'):
    put(f'<text x="{x:.3f}" y="{y}" font-family="{font}" font-size="{size}" font-weight="{700 if b else 400}" fill="{colour}" text-anchor="{anchor}" style="font-variant-numeric:tabular-nums">{escape(str(t))}</text>')
def line(x,y,u,v,c=rule,w=1.3,dash=False):
    extra=' stroke-dasharray="5 4"' if dash else ''
    put(f'<line x1="{x:.3f}" y1="{y}" x2="{u:.3f}" y2="{v}" stroke="{c}" stroke-width="{w}"{extra}/>')
def point(x,y,j):
    if j==0:
        put(f'<circle cx="{x:.3f}" cy="{y}" r="7.0" fill="{teal}" stroke="#FFF" stroke-width="1.4"/>')
    else:
        put(f'<rect x="{x-6.5:.3f}" y="{y-6.5}" width="13" height="13" fill="{rust}" stroke="#FFF" stroke-width="1.4"/>')
def sx(z):
    assert 0.8<=z<=5
    return 610+384*log(z/.8)/log(5/.8)
ticks=[1,1.5,2,3,4,5]
text(16,39,'Outcome',22,True)
for x,s in [(284,'Dose pair (mg)'),(425,'OFG, n/N'),(552,'SEMA, n/N'),(802,'Risk ratio')]:
    text(x,39,s,21,True,ink,'middle')
text(1253,39,'RR (95% CI)',21,True,ink,'end')
line(14,57,1255,57,ink,2.3)
for (panel,title,names),top in zip(groups,(96,502)):
    put(f'<g id="panel_{panel}">')
    text(16,top,panel,27,True,teal)
    text(53,top,title,23,True)
    start=top+15
    bottom=start+len(names)*88
    for t in ticks:
        line(sx(t),start,sx(t),bottom,secondary if t==1 else rule,1.8 if t==1 else 1.1,t==1)
    for i,name in enumerate(names):
        sy=start+i*88
        line(14,sy,1255,sy)
        if name=='GI AE':
            text(16,sy+51,'GI adverse event',21,True)
        else:
            text(16,sy+51,'Any adverse event' if name=='Any AE' else name.replace('Diarrhoea','Diarrhea'),21,True)
        for j,pair in enumerate(pairs):
            x,n,y,m,r,lo,hi=data[name,pair]
            cy=sy+24+40*j
            col=teal if j==0 else rust
            put(f'<g id="{panel}_row_{i+1}_pair_{j+1}">')
            text(284,cy+7,f'{pair[0]} vs {pair[1]}',21,False,ink,'middle')
            text(425,cy+7,f'{x}/{n}',21,False,ink,'middle')
            text(552,cy+7,f'{y}/{m}',21,False,ink,'middle')
            line(sx(lo),cy,sx(hi),cy,col,3.5)
            for q in (sx(lo),sx(hi)):
                line(q,cy-5,q,cy+5,col,2.3)
            point(sx(r),cy,j)
            precision = 4 if lo < 1 and round(lo,3)==1 else 3
            text(1253,cy+7,f'{r:.3f} ({lo:.{precision}f}–{hi:.{precision}f})',21,False,ink,'end')
            put('</g>')
    line(14,bottom,1255,bottom)
    put('</g>')
for t in ticks:
    text(sx(t),bottom+26,t,21,False,secondary,'middle')
text(802,bottom+54,'RR (log scale)',21,False,secondary,'middle')
text(16,734,'OFG vs SEMA',21,True)
for j,(ofg,sema) in enumerate(pairs):
    px = 190+195*j
    point(px,727,j)
    text(px+18,734,f'{ofg} mg vs {sema} mg',21)
line(14,760,1255,760)
text(16,787,'OFG, orforglipron. SEMA, oral semaglutide. GI, gastrointestinal. n/N, affected participants / safety population.',21,False,secondary)
put('</svg>')
out=root/'figures'/'Fig_4.svg'
out.parent.mkdir(exist_ok=True)
out.write_text('\n'.join(svg)+'\n',encoding='utf-8')
