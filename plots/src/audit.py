"""Read back final vector marks and compare to the locked revised TSVs. No fitted model."""
from pathlib import Path
import csv, re, math, hashlib
from collections import Counter
from xml.etree import ElementTree as ET
from functools import lru_cache

ROOT=Path(__file__).resolve().parents[1]
QA=ROOT/'qa'
FIGS='1 2 3 4 S1 S2 S3 S4 S5 S6 S7 S8'.split()
DRUGS=['orforglipron','semaglutide','tirzepatide']
def table(path):
    with path.open(encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))
def save(name, records):
    with (QA/name).open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=records[0].keys(),delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(records)
def hashfile(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def check_inputs():
    items=table(ROOT/'data'/'index.tsv')
    assert len(items)==15
    for row in items:
        p=ROOT/'data'/row['file']
        assert hashfile(p)==row['sha256'], p.name
        with p.open(encoding='utf-8',newline='') as f:
            src=list(csv.reader(f,delimiter='\t'))
        assert len(src)==int(row['logical_rows']) and {len(r) for r in src}=={int(row['columns'])}
    return items

@lru_cache(None)
def source(name):
    return table(ROOT/'data'/name)
def figpath(k):
    return ROOT/'figures'/f'Fig_{k}.svg'
@lru_cache(None)
def art(k):
    doc=ET.parse(figpath(k)).getroot()
    for e in doc.iter():
        e.tag=e.tag.split('}')[-1]
        assert e.tag in ['svg','title','desc','g','path','rect','polygon','line','circle','text','defs','linearGradient','stop']
    ids=[e.get('id') for e in doc.iter() if e.get('id')]
    assert len(ids)==len(set(ids)) and doc.get('width')=='174mm'
    assert len(doc.findall('.//text'))>0
    return doc
def group(k,s):
    e=art(k).find(f'.//g[@id="{s}"]')
    assert e is not None, (k,s)
    return e
def texts(el):
    return [' '.join(t.text.split()) for t in el.iter('text')]
def coord(el,attr):
    return float(el.get(attr))
def near(a,b):
    assert abs(a-b)<.0011,(a,b)
def center(el):
    if el.tag=='rect':
        return [coord(el,a)+coord(el,v)/2 for a,v in zip('xy',('width','height'))]
    if el.tag=='circle':
        return [coord(el,'c'+a) for a in 'xy']
    if el.tag=='polygon':
        pts=[list(map(float,p.split(','))) for p in el.get('points').split()]
        return [sum(v)/4 for v in zip(*pts)]
    assert el.tag=='path'
    x,y=map(float,re.findall(r'[\d.]+',el.get('d'))[:2])
    return [x,y+(9 if ',' in el.get('d') else 8)]
def checkrow(k,y,*ss):
    row=[t.text for t in art(k).iter('text') if abs(coord(t,'y')-y)<.01]
    for s in ss: assert s in row,(k,s,row)
def colormap(v,cap):
    other=(33,88,135) if v<0 else (163,60,19)
    ch=[round(x+(y-x)*min(abs(v)/cap,1)) for x,y in zip((248,249,246),other)]
    return '#%02X%02X%02X'%tuple(ch)
def mat(k,g,v,limit,vals):
    e=group(k,g)
    assert texts(e)==vals and e.find('rect').get('fill').upper()==colormap(v,limit),(k,g,vals)
intervals=[]
def interval(k,ident,name,index,fields,axis,scale,fixed,shape,hollow,dp):
    r=source(name)[index-2]
    vals=[r[f] for f in fields]
    a,l,h=map(float,vals)
    lo,hi,p0,p1=scale
    assert lo<=l<=a<=h<=hi and lo<1<hi
    def convert(t): return p0+(p1-p0)*(math.log(t)-math.log(lo))/(math.log(hi)-math.log(lo))
    other='y' if axis=='x' else 'x'
    g=group(k,ident)
    line,c1,c2=g.findall('line')
    mark,=[t for t in g if t.tag in ('rect','circle','polygon','path')]
    assert mark.tag==shape and (mark.get('fill')=='white')==hollow,(k,ident,shape)
    actual=[coord(line,axis+'1'),center(mark)['xy'.index(axis)],coord(line,axis+'2')]
    expected=list(map(convert,[l,a,h]))
    for x,y in zip(actual,expected):near(x,y)
    near(center(mark)['xy'.index(other)],fixed)
    for i,cap in enumerate((c1,c2)):
        near(coord(line,other+str(i+1)),fixed)
        for j in '12':near(coord(cap,axis+j),expected[i*2])
        assert coord(cap,other+'1')<fixed<coord(cap,other+'2')
    refs=[u for u in art(k).iter('line') if u.get('stroke-dasharray') and
          all(abs(coord(u,axis+j)-convert(1))<.0011 for j in '12') and
          min(coord(u,other+j) for j in '12')<=fixed<=max(coord(u,other+j) for j in '12')]
    assert len(refs)==1,(k,ident)
    label=f'{a:.{dp}f} ({l:.{dp}f}–{h:.{dp}f})' if dp else ''
    if k=='4' and l < 1 and round(l,3)==1: label=f'{a:.3f} ({l:.4f}–{h:.4f})'
    if dp: assert label in texts(g),(ident,label)
    intervals.append(dict(figure=k,svg_id=ident,table=name,source_row=index,measure=fields[0],
           estimate=vals[0],ci_low=vals[1],ci_high=vals[2],ci_includes_1=int(l<=1<=h),display=label,
           axis=axis,low_coord=actual[0],point_coord=actual[1],high_coord=actual[2],
           max_abs_error_svg_units=f'{max(abs(x-y) for x,y in zip(actual,expected)):.8f}',
           reference_line=round(convert(1),5),mark=shape,open_symbol=int(hollow),check='PASS'))

def verify_main():
    rows=table(QA/'main_values.tsv')
    assert len(rows)==92
    def panel(p):return [r for r in rows if r['panel']==p]
    assert [r['display'] for r in panel('1a')]==[s for s in texts(group('1','a_selection')) if re.fullmatch('[0-9,]+',s)]
    assert any(s.startswith('8 reports') for s in texts(art('1')))
    for i,d in enumerate(DRUGS):
        vals=[r for r in panel('1b') if r['group']==d]
        g=group('1','reporter_'+d)
        assert texts(g)==[d.title(),f"n = {int(vals[0]['N']):,}"]+[f"{float(r['percent']):.1f}" for r in vals]
        left=721
        for e,r in zip(g.findall('rect'),vals):
            near(coord(e,'x'),left)
            delta=515*int(r['n'])/int(r['N'])
            near(coord(e,'width'),delta)
            left+=delta
        near(left,1236)
        pts=list(group('1','monthly_'+d))
        links=list(group('1','monthly_lines_'+d))
        assert len(pts)==6 and len(links)==5
        for j,r in enumerate(sorted([r for r in panel('1c') if r['group']==d],key=lambda r:r['outcome'])):
            x,y=center(pts[j])
            near(x,664+110*j+15*(i-1))
            near(y,839-520*int(r['n'])/int(r['N']))
            for a,u in zip('xy',[x,y]):
                if j>0:near(coord(links[j-1],a+'2'),u)
                if j<5:near(coord(links[j],a+'1'),u)
    terms=[r['outcome'] for r in panel('2a')]
    for i,r in enumerate(panel('2a')):
        gid=f'estimate-{i+1}'
        assert texts(group('2',gid))[:2]==[r['outcome'].replace('Diarrhoea','Diarrhea'),r['n']]
        interval('2',gid,'Fig2_data.tsv',int(r['sheet_row']),['ror','ci_low','ci_high'],'x',
                 (.01,20,284,595),177+60*i,'path' if i==5 else 'circle',i==5,2)
    for r in panel('2b'):
        gid=f"cell-{DRUGS.index(r['group'])+1}-{terms.index(r['outcome'])+1}"
        mat('2',gid,float(r['log2_ror']),4,[f"{int(r['n']):,}"])
        assert f"N = {int(r['N']):,}" in texts(art('2'))
    for p,top in zip('abc',(110,361,612)):
        for j,r in enumerate(panel('3'+p)):
            row,col=divmod(j,2)
            y=top+38+46*row
            x=(442,855)[col]
            checkrow('3',y+7,f"{int(r['N']):,} vs {int(r['comparator_N']):,}")
            interval('3',f"{p}_{row+1}_{r['outcome'].upper()}",r['source_sheet']+'.tsv',
                 int(r['sheet_row']),['ror_mh','ci_low','ci_high'],'x',(.89,3.4,x,x+201),y,
                 'rect' if r['setting']=='Weight management + sex' else 'circle',False,2)
    for p,top in zip('ab',(96,502)):
        for j,r in enumerate(panel('4'+p)):
            row,pair=divmod(j,2)
            gid=f'{p}_row_{row+1}_pair_{pair+1}'
            assert texts(group('4',gid))==[r['setting'][:-3],r['n']+'/'+r['N'],r['comparator_n']+'/'+r['comparator_N'],r['display']]
            interval('4',gid,'Fig4_data.tsv',int(r['sheet_row']),['rr','rr_ci_low','rr_ci_high'],
                    'x',(.8,5,610,994),top+39+row*88+pair*40,('circle','rect')[pair],False,3)
    return rows

def verify_supp(k):
    rows=table(QA/f'Fig_{k}_values.tsv')
    used=Counter()
    for a in rows:
        gid=a['svg_id']
        g=group(k,gid)
        file=a.get('source_table',a.get('source'))
        i=int(a['source_row'])
        used[file,i]+=1
        r=source(file)[i-2]
        if k in ('S2','S5','S6','S7'):
            ref=a['role']=='reference'
            prefix='reference_' if ref else ''
            keys=[prefix+t for t in ('ror' if k=='S2' else 'ror_mh','ci_low','ci_high')]
            assert all(r[f]==a[j] for f,j in zip(keys,['ror','ci_low','ci_high']))
            scale=[float(a[s]) for s in ['scale_min','scale_max','start','end']]
            y=float(a['fixed'])
            marker='polygon' if ref else ('rect' if k=='S7' and r['event']=='CONSTIPATION' else 'circle')
            interval(k,gid,file,i,keys,a['orientation'],scale,y,
                     marker,ref or r['sparse']=='1',0 if k=='S6' else 2)
            if k=='S7':
                checkrow(k,y+7,r['receipt'],r['model'],f"{int(r['selected_target_n']):,} vs {int(r['selected_comparator_n']):,}")
            if k=='S6':
                assert y==104+95*(int(r['cutoff_date'][5:7])-4)+(639 if r['comparator']=='tirzepatide' else 0)
            if k=='S2' and r['plot_key']=='primary':
                b,=[z for z in source('Fig2_data.tsv') if z['panel']=='main_forest' and z['pt']==r['pt'].upper()]
                assert all(b[f]==r[f] for f in ('a','b','c','d','ror','ci_low','ci_high'))
        if k in ('S1','S3'):
            b=k=='S3'
            n=int(r['observed' if b else 'a'])
            val=float(r['value' if b else 'ror'])
            z=math.log2(val)
            mat(k,gid,z,6 if b else 10,[f'{n:,}'+('*' if b and n<3 else ''),format(val,'.3f' if b else '.2f')])
            assert a['term_display'] in texts(art(k)) and a['term_display']==r['pt'].capitalize().replace('Diarrhoea','Diarrhea')
            assert gid.endswith('c'+str(DRUGS.index(r['drug'])+1))
            assert f"N = {int(r['group_n' if b else 'n_drug']):,}" in texts(art(k))
        if k=='S4':
            n=int(r['n'])
            N=int(r['denominator'])
            pct=100*n/N
            near(coord(g.find('rect'),'width'),665*pct/(2.5 if a['panel']=='a' else 100))
            assert texts(g)[1:]==[f'{n:,}/{N:,}',f'{pct:.2f}']
        if k=='S8':
            n=int(a['blank'])
            N=int(r['N'])
            assert n==int(r.get('occp_blank',r.get('n')))
            if a['panel']=='b':
                assert texts(g)==[' '.join(a['display'].split())]
                assert f'{n:,}/{N:,}' in texts(g)[0] and f'{100*n/N:.1f}%' in texts(g)[0]
            else:
                bars=g.findall('rect')
                assert len(bars)==8
                expected=[r['first_receipt_quarter']]
                for j,left in enumerate((240,670)):
                    pos=left
                    for ii,t in enumerate(['consumer','known_hcp','lawyer','other_unknown']):
                        v=int(r[('filled_' if j else '')+t])
                        expected.append(f'{v:,}')
                        rect=bars[j*4+ii]
                        near(coord(rect,'x'),pos)
                        near(coord(rect,'width'),402*v/N)
                        pos+=402*v/N
                    near(pos,left+402)
                assert texts(g)==expected+[f'{n:,}/{N:,}']
    files=[f'Fig{k}_data.tsv']+(['FigS8_archive.tsv'] if k=='S8' else [])
    assert used==Counter({(p,i):2 if k=='S5' else 1 for p in files for i in range(2,2+len(source(p)))})
    return len(rows)

def crosscheck():
    # Check the time partitions of the same pairwise population across figures.
    s7=source('FigS7_data.tsv')
    s6=source('FigS6_data.tsv')
    s8=source('FigS8_data.tsv')
    for drug in DRUGS[1:]:
        for event in ['NAUSEA','CONSTIPATION']:
            d=[r for r in s7 if r['comparator'].lower()==drug and r['event']==event]
            monthly=sorted((r for r in d if r['model']=='R'),key=lambda r:int(r['row']))
            cum=sorted((r for r in s6 if r['comparator']==drug and r['event']==event),key=lambda r:r['cutoff_date'])
            assert len(monthly)==len(cum)==6
            for i,r in enumerate(cum):
                for key in ('selected_target_n','selected_comparator_n','selected_target_events','selected_comparator_events'):
                    assert sum(int(s[key]) for s in monthly[:i+1])==int(r[key])
            for q,block in zip(('Q2','Q3'),[monthly[:3],monthly[3:]]):
                for arm in ('target','comparator'):
                    rec,=[r for r in s8 if r['comparison']==drug and r['arm']==arm and r['panel']=='a' and r['first_receipt_quarter']==q]
                    assert int(rec['N'])==sum(int(r['selected_'+arm+'_n']) for r in block)
    assert sum(int(r['N']) for r in source('FigS8_archive.tsv'))==int(source('Fig1_data.tsv')[0]['n'])
    assert len({(r['analysis_id'],r['event']) for r in source('Joint_estimates.tsv')})==48
    # S5 US-WM semaglutide coincides with the all-formulations row in Fig. 3c.
    for r in source('FigS5_data.tsv'):
        if r['analysis_id'] in ('US_WM_SEMA','ROUTE_WM_ORAL','ROUTE_WM_INJECTABLE'):
            j,=[z for z in source('Joint_estimates.tsv') if all(z[t]==r[t] for t in ['analysis_id','event'])]
            assert all(math.isclose(float(r[t]),float(j[t]),rel_tol=1e-12) for t in
                       ['selected_target_n','selected_comparator_n','ror_mh','ci_low','ci_high'])
    assert 0.9933<float(next(r for r in s6 if r['cutoff_date']=='2026-05-31' and
          r['event']=='CONSTIPATION' and r['comparator']=='semaglutide')['ci_low'])<0.9934

def run():
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    check_inputs()
    main=verify_main()
    result=[]
    for k in FIGS:
        n=verify_supp(k) if k.startswith('S') else sum(r['panel'][0]==k for r in main)
        entries=[u for u in intervals if u['figure']==k]
        cap=(ROOT/'legends'/f'Fig_{k}.txt').read_text(encoding='utf-8')
        assert cap.startswith(f'Fig. {k} ')
        result.append(dict(figure=k,records=n,ci_glyphs=len(entries),
          ci_including_1=sum(q['ci_includes_1'] for q in entries),editable_text=len(texts(art(k))),
          svg_sha256=hashfile(figpath(k)),numeric_check='PASS'))
    assert [r['records'] for r in result]==[34,24,22,12,51,28,18,9,32,24,44,22]
    assert len(intervals)==168 and sum(x['ci_includes_1'] for x in intervals if x['figure']=='4')==3
    crosscheck()
    save('interval_geometry.tsv',intervals)
    save('numeric_summary.tsv',result)
    print('SVG and source checks passed:',sum(r['records'] for r in result),'plotted records,',
          len(intervals),'intervals including',sum(r['ci_includes_1'] for r in intervals),'covering 1.')
if __name__=='__main__':run()
