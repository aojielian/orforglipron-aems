#!/usr/bin/env python3
"""Render editable R6 Figures S7 and S8 using only verified aggregate tables."""
from pathlib import Path
import argparse, csv, hashlib, itertools, math
from collections import defaultdict
from xml.etree.ElementTree import parse
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
from statsmodels.stats.contingency_tables import StratifiedTable

ROOT = Path(__file__).resolve().parents[1]
PAIR = {"ALL_SEMA": "Semaglutide", "ALL_TIRZ": "Tirzepatide"}
TERMS = ("NAUSEA", "CONSTIPATION")
WINDOWS = [(f"M{j}", "R", label) for j,label in enumerate(
    ["April", "May", "June", "July", "August", "September"], 4)] + [
    ("full","RQ","Apr–Sep"), ("May_Sep","RQ","May–Sep"),
    ("Jun_Sep","RQ","Jun–Sep"), ("Q3","RQ","Jul–Sep"), ("full","RM","Apr–Sep")]
FACES = ("consumer", "known_hcp", "lawyer", "other_unknown")
BLANK = "occp_blank"
SOURCES = ("core/estimates.tsv","core/strata.tsv","reporter/reporter_mix.tsv",
           "reporter/source_by_month.tsv","reporter/archive_occupations.tsv")
INK, SOFT, RULE, TINT = "#172C3C", "#405664", "#CBD6DD", "#F2F6F8"
HUES = ("#0B648A","#A94C1B")
MIX = ("#206D93","#42A995","#595067","#E3B466")
mpl.rcParams.update({"svg.fonttype":"none","svg.hashsalt":"R6-S7-S8",
    "font.family":"DejaVu Sans","text.color":INK,"figure.facecolor":"white",
    "savefig.facecolor":"white","figure.dpi":120,"axes.unicode_minus":False})

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def tsv(path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        yield from csv.DictReader(f,delimiter="\t")

def export(path,rows):
    with path.open("x",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t",lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

def source7(src):
    expected = {(k,win,m,pt) for k in PAIR for win,m,label in WINDOWS for pt in TERMS}
    def key(x):
        return x["cohort"],x["window"],x["model"],x["event"]
    def subset(name):
        return (x for x in tsv(src/name) if x["spec"]=="baseline" and key(x) in expected)
    effects = list(subset(SOURCES[0]))
    lookup = {key(x):x for x in effects}
    assert len(effects)==len(lookup)==44 and set(lookup)==expected
    groups=defaultdict(list)
    for x in subset(SOURCES[1]):
        groups[key(x)].append(x)
    result,errors=[],[]
    for k,drug in PAIR.items():
        for index,(w,m,label) in enumerate(WINDOWS):
            for pt in TERMS:
                ix=(k,w,m,pt)
                x=lookup[ix]
                ss=groups[ix]
                assert x["status"]=="estimable"
                assert len(ss)==len({(c['reporter'],c['period']) for c in ss})=={"R":4,"RQ":8,"RM":24}[m]
                raw=[[int(s[c]) for c in "abcd"] for s in ss]
                assert min(min(a) for a in raw)>=0
                both=[a for a in raw if sum(a[:2]) and sum(a[2:])]
                info=[a for a in both if sum(a[::2]) and sum(a[1::2])]
                for prefix,rows in (("selected",raw),("both_arm",both),("event_informative",info)):
                    a,b,c,d=map(sum,zip(*rows))
                    for key2,v in zip(("target_n","comparator_n","target_events","comparator_events","strata"),
                                       (a+b,c+d,a,c,sum(bool(sum(t)) for t in rows))):
                        assert int(x[prefix+"_"+key2])==v
                assert int(x["sparse"])==int(min(sum(t[j] for t in both) for j in [0,2])<5)
                st=StratifiedTable([[[float(a),float(b)],[float(c),float(d)]] for a,b,c,d in info])
                diffs=[abs(a-float(x[c])) for a,c in zip(
                    (st.oddsratio_pooled,*st.oddsratio_pooled_confint()), ("ror_mh","ci_low","ci_high"))]
                assert max(diffs)<1e-9
                errors.extend(diffs)
                assert 0.32<float(x["ci_low"])<float(x["ror_mh"])<float(x["ci_high"])<6.25
                result.append(dict(panel="a" if k=="ALL_SEMA" else "b",comparator=drug,
                    row=index+1,receipt=label,**{f:v for f,v in x.items() if f not in
                    {"log_p","crude_low","crude_high","crude_ror"}}))
    assert sum(int(x["sparse"]) for x in result)==2
    assert all(x["event"]=="CONSTIPATION" and x["window"]=="M4" and
               int(x["selected_target_events"])==3 for x in result if int(x["sparse"]))
    return result, max(errors),sum(map(len,groups.values()))

def source8(src,eff):
    parts=[x for x in tsv(src/SOURCES[2]) if x['analysis_set']=='ALL' and x['first_receipt_quarter']!='All']
    month=[x for x in tsv(src/SOURCES[3]) if x['analysis_set']=='ALL']
    for x in month:
        assert int(x["first_receipt_month"]) in range(202604,202610)
        assert x["first_receipt_quarter"]==("Q2" if int(x["first_receipt_month"])<=202606 else "Q3")
    rows=[]
    for k,drug in PAIR.items():
        for a in ('target','comparator'):
            for q in ("Q2","Q3"):
                arm="Orforglipron" if a=="target" else drug
                part=[x for x in parts if x['comparison']==drug.lower() and x['arm']==a and x["first_receipt_quarter"]==q]
                by_archive={x['archive_quarter']:x for x in part}
                assert set(by_archive)==({'All','2026Q2','2026Q3'} if q=='Q2' else {'All','2026Q3'})
                for arc,x in sorted(by_archive.items()):
                    assert x['drug']==arm.lower()
                    blocks=[y for y in month if y['comparison']==drug.lower() and y['arm']==a and
                        y['first_receipt_quarter']==q and (arc=="All" or y["archive_quarter"]==arc)]
                    assert len(blocks)==(6 if q=="Q2" and arc=="All" else 3)
                    for col in ['N',BLANK,*FACES,*['filled_'+i for i in FACES],
                                'fill_qual_5','fill_qual_1_2_3','fill_qual_4','unresolved_qualification',
                                'unresolved_metadata_conflict']:
                        assert int(x[col])==sum(int(y[col]) for y in blocks)
                    n,b=int(x['N']),int(x[BLANK])
                    assert b==int(x['other_unknown']) and int(x['occp_other'])==0
                    assert math.isclose(float(x['occp_blank_pct']),100*b/n,abs_tol=1e-9)
                    assert b==sum(int(x[i]) for i in ('fill_qual_5','fill_qual_1_2_3','fill_qual_4',
                        'unresolved_qualification','unresolved_metadata_conflict'))
                    for c,t in zip(FACES[:3],('fill_qual_5','fill_qual_1_2_3','fill_qual_4')):
                        assert int(x['filled_'+c])==int(x[c])+int(x[t])
                    for pre in ('','filled_'):
                        assert sum(int(x[pre+i]) for i in FACES)==n
                    if arc=='All':
                        assert n==sum(int(e['selected_'+a+'_n']) for e in eff if e['cohort']==k and
                            e['model']=='R' and e['event']=='NAUSEA' and
                            e['window'] in (('M4','M5','M6') if q=='Q2' else ('M7','M8','M9')))
                    rows.append(dict(panel='a' if arc=='All' else 'b',cohort=k,**x))
    raw=[x for x in tsv(src/SOURCES[4]) if x['scope']=='raw_DEMO_rows']
    blank=[x for x in raw if x['occp_code']=='missing']
    for x in blank:
        assert sum(int(y['n']) for y in raw if y['archive_quarter']==x['archive_quarter'])==int(x['N'])
        assert math.isclose(float(x['pct']),100*int(x['n'])/int(x['N']),abs_tol=1e-9)
    assert len(blank)==2 and len(rows)==20 and len(month)==36
    return rows,blank

class Page:
    def __init__(self,height):
        self.h=height
        self.fig=plt.figure(figsize=(510/72,height/72))
        self.ax=self.fig.add_axes((0,0,1,1),xlim=(0,510),ylim=(height,0),frameon=False)
        self.ax.set_axis_off()
    def text(self,x,y,s,size=8,ha='left',bold=False,color=INK):
        return self.ax.text(x,y,s,va='center',ha=ha,fontsize=size,
            color=color,fontweight='bold' if bold else 'normal',zorder=4)
    def line(self,x,y,x1,y1,color=RULE,lw=.6,style='-'):
        self.ax.add_line(Line2D([x,x1],[y,y1],color=color,lw=lw,linestyle=style,
            solid_capstyle='butt',zorder=2))
    def rect(self,x,y,w,h,c,z=1):
        self.ax.add_patch(Rectangle((x,y),w,h,facecolor=c,edgecolor='none',zorder=z))
    def header(self,num,title,sub):
        self.text(9,15,"Fig. "+num,10.6,bold=True,color=HUES[0])
        self.text(60,15,title,11.7,bold=True)
        self.text(9,32,sub,8.2,color=SOFT)
    def panel(self,y,a,title):
        self.text(9,y,a,11.5,bold=True,color=HUES[0])
        self.text(24,y,title,10,bold=True)
        self.line(9,y+10,501,y+10,SOFT,.75)
    def save(self,d,name):
        self.fig.canvas.draw()
        boxes=[(x.get_text(),x.get_window_extent()) for x in self.ax.texts]
        edges=self.fig.bbox
        for i,(s,b) in enumerate(boxes):
            assert b.x0>=0 and b.y0>=0 and b.x1<=edges.x1 and b.y1<=edges.y1, s
            for t,c in boxes[:i]:
                if b.overlaps(c):
                    raise ValueError("Overlapping labels: "+s+" / "+t)
        self.fig.savefig(d/(name+'.png'),dpi=300)
        path=d/(name+'.svg')
        self.fig.savefig(path,metadata={'Date':None,'Title':name})
        plt.close(self.fig)
        root=parse(path).getroot()
        text=[''.join(x.itertext()) for x in root.iter('{http://www.w3.org/2000/svg}text')]
        assert len(text)==len(boxes) and not root.findall('.//{http://www.w3.org/2000/svg}image')
        assert sorted(text)==sorted(s for s,b in boxes)
        return len(text)

def draw7(d,rows):
    p=Page(624)
    p.header('S7','Reporting odds by month of first FDA receipt',
        'Worldwide spontaneous reports across all indications, April–September 2026')
    for j,(k,drug) in enumerate(PAIR.items()):
        top=55+261*j
        p.panel(top,'ab'[j],'Orforglipron vs '+drug.lower())
        p.text(9,top+29,'Receipt',7.6,bold=True)
        p.text(127,top+22,'Reports selected',7.4,'right',True)
        p.text(127,top+35,'OFG / comparator',7.3,'right',color=SOFT)
        p.line(9,top+44,501,top+44)
        p.rect(8,top+145,494,68,TINT)
        p.line(9,top+145,501,top+145)
        p.line(9,top+213,501,top+213)
        for l,pt in enumerate(TERMS):
            hue=HUES[l]; a=142+184*l; b=a+88; mid=b+45
            p.text((a+mid+41)/2,top+22,pt.title(),8.6,'center',True,hue)
            p.text((a+b)/2,top+35,'ROR (log scale)',7.3,'center',color=SOFT)
            p.text(mid,top+35,'ROR (95% CI)',7.3,'center',color=SOFT)
            def xp(v):
                return a+(b-a)*math.log(v/.32)/math.log(6.25/.32)
            for tick in (.5,1,2,4):
                xx=xp(tick)
                p.line(xx,top+45,xx,top+231,SOFT if tick==1 else RULE,
                       .85 if tick==1 else .45,'--' if tick==1 else '-')
                p.text(xx,top+241,str(tick),7.4,'center',color=SOFT)
            p.line(a,top+231,b,top+231,SOFT,.6)
            for i,(w,m,label) in enumerate(WINDOWS):
                y=top+54+15.8*i+8*(i>=6)+6*(i>=10)
                r=next(x for x in rows if x['cohort']==k and x['event']==pt and x['row']==i+1)
                if not l:
                    p.text(9,y,label+('†' if m=='RM' else ''),8)
                    p.text(127,y,f"{int(r['selected_target_n']):,} / {int(r['selected_comparator_n']):,}",7.6,'right')
                point,low,high=[float(r[f]) for f in ['ror_mh','ci_low','ci_high']]
                p.line(xp(low),y,xp(high),y,hue,1.15)
                for t in (low,high):
                    p.line(xp(t),y-1.95,xp(t),y+1.95,hue,.85)
                p.ax.plot(xp(point),y,marker='os'[l],markersize=4.1,
                    markerfacecolor='white' if int(r['sparse']) else hue,
                    markeredgecolor=hue,markeredgewidth=1.05,linestyle='none',zorder=5)
                p.text(mid,y,f'{point:.2f} ({low:.2f}–{high:.2f})',7.8,'center')
    p.line(9,572,501,572)
    for i,line in enumerate([
        'OFG, orforglipron. Single months use reporter strata. Shaded windows use reporter and receipt quarter.',
        '† The final row uses reporter and receipt month. Pooled windows overlap. Intervals are nominal.',
        'Open squares mark sparse April estimates. Three of 34 OFG reports listed constipation in each pair.']):
        p.text(9,585+i*13,line,7.9,color=SOFT)
    return p.save(d,'Fig_S7')

def draw8(d,rows,raw):
    p=Page(552)
    p.header('S8','Reporter categories and missing occupation codes',
        'Worldwide spontaneous reports across all indications, April–September 2026')
    p.panel(53,'a','Reporter composition by quarter of first FDA receipt')
    for i,(x,label) in enumerate(zip([9,148,309,384],('Consumer or non-HCP','Healthcare professional','Lawyer','Other or unknown'))):
        p.rect(x,73,8,8,MIX[i]);p.text(x+12,77,label,7.8)
    starts=[131,279]; width=135
    p.text(9,98,'Drug',7.8,bold=True)
    p.text(109,98,'Quarter',7.6,'center',True)
    for i,s in enumerate(starts):
        p.text(s+width/2,98,['Original classification','With XML supplementation'][i],7.7,'center',True)
        for pct in [0,50,100]:
            p.text(s+width*pct/100,111,str(pct)+'%',7.2,['left','center','right'][pct//50],color=SOFT)
    p.text(501,98,'Blank / total',7.7,'right',True)
    p.text(501,111,'Original code',7.3,'right',color=SOFT)
    p.line(9,119,501,119)
    def get(k,a,q,arc='All'):
        return next(x for x in rows if x['cohort']==k and x['arm']==a and
            x['first_receipt_quarter']==q and x['archive_quarter']==arc)
    for j,(k,drug) in enumerate(PAIR.items()):
        y0=130+95*j
        p.text(9,y0,drug+' comparison',8.4,bold=True,color=HUES[0])
        for l,(a,q) in enumerate(itertools.product(('target','comparator'),('Q2','Q3'))):
            r=get(k,a,q); y=y0+16+l*17+(l>=2)*3
            n=int(r['N'])
            if l==2:p.line(9,y-10,501,y-10)
            if l%2==0:p.text(9,y+8.5,r['drug'].capitalize(),8)
            p.text(109,y,q,7.8,'center')
            for s,pre in zip(starts,('','filled_')):
                left=s
                for col,color in zip(FACES,MIX):
                    w=int(r[pre+col])/n*width
                    if w:p.rect(left,y-5.5,w,11,color)
                    left+=w
                assert abs(left-s-width)<1e-6
            p.text(501,y,f"{int(r[BLANK]):,} / {n:,}",7.8,'right')
    p.text(9,313,'XML supplementation applies only to blank codes with a unique, eligible primary source.',7.9,color=SOFT)
    p.panel(336,'b','Blank occupation codes by first receipt and archive quarter')
    p.text(9,358,'First receipt',7.5,bold=True)
    p.text(9,371,'Archive',7.5,bold=True)
    groups=(('Q2','2026Q2'),('Q2','2026Q3'),('Q3','2026Q3'))
    for l,(q,arc) in enumerate(groups):
        x=174+129*l
        if l==1:p.rect(x-63,349,126,135,TINT)
        p.text(x,358,q,8,'center',True)
        p.text(x,371,arc[-2:],8,'center')
    p.line(9,381,501,381)
    for j,(k,drug) in enumerate(PAIR.items()):
        base=392+50*j
        p.text(9,base,drug+' comparison',8.4,bold=True,color=HUES[0])
        for m,a in enumerate(('target','comparator')):
            y=base+15+15*m
            p.text(9,y,'Orforglipron' if m==0 else drug,8)
            for l,(q,arc) in enumerate(groups):
                r=get(k,a,q,arc); n=int(r['N']); b=int(r[BLANK])
                p.text(174+129*l,y,f'{b:,} / {n:,} ({100*b/n:.1f}%)',7.9,'center')
    p.line(9,484,501,484)
    seq=sorted(raw,key=lambda x:x['archive_quarter'])
    p.text(9,497,'All raw DEMO rows, including superseded versions',8.1,bold=True)
    for i,x in enumerate(seq):
        p.text(9+249*i,511,f"{x['archive_quarter'][-2:]} archive    {int(x['n']):,} / {int(x['N']):,} blank ({float(x['pct']):.1f}%)",8)
    p.text(9,532,'Q2, April–June. Q3, July–September. HCP, healthcare professional. Pairwise cohorts overlap.',7.8,color=SOFT)
    return p.save(d,'Fig_S8')

LEGENDS = """# Supplementary figure legends

**Fig. S7 Reporting odds by month of first FDA receipt.** Orforglipron was compared with semaglutide (a) and tirzepatide (b) in worldwide, all-indication spontaneous primary-suspect reports first received in April–September 2026. For each drug pair, co-mentions in any role were excluded. Circles denote nausea and squares denote constipation. Points and horizontal lines show Mantel–Haenszel reporting odds ratios (RORs) and nominal 95% Robins–Breslow–Greenland confidence intervals (CIs). The dashed line marks ROR = 1. Open symbols indicate fewer than five reports with the term in either arm on shared support. The report totals precede removal of strata without both drugs. The first six rows show non-overlapping months with stratification by reporter. Shaded rows use reporter by first-receipt quarter, starting with the full period and successively excluding April, April–May and April–June in both arms. The last row (†) uses reporter by month for the full period. These analyses share reports. Month refers to initial FDA receipt of the case in the frozen latest-version extract. Treatment duration and time to onset cannot be inferred. OFG, orforglipron. FDA, US Food and Drug Administration.

**Fig. S8 Reporter categories and missing occupation codes.** (a) Bars show the distribution of reporter categories for each arm of the two all-indication comparisons by quarter of first FDA receipt. The original classification uses the ASCII occupation code (OCCP_COD) with the verified health-professional mapping for HP. The sensitivity analysis supplements only blank codes using a single valid qualification on one primary source in a uniquely linked XML report version. Unresolved records retain their original classification. The first category includes original consumer reports and, in the sensitivity analysis, records supplemented from code 5 (consumer or non-health professional). Small segments can be narrower than a screen pixel. Counts at right are original blanks among selected reports. (b) The same blank counts are split by archive quarter of the selected version. The shaded column contains cases first received in Q2 whose retained version came from the Q3 archive. The final two counts describe the entire raw demographic files, before version selection or cohort restrictions. The quarters cover April–June (Q2) and July–September (Q3) 2026. Differences in field completeness limit inference about changes in the actual reporter population. The two comparisons exclude different co-mentions and should not be summed. HCP, healthcare professional. XML, Extensible Markup Language. DEMO, demographic and administrative file.
"""

def main():
    if not __debug__: raise RuntimeError("Use Python without -O")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results',type=Path,default=ROOT/'results')
    parser.add_argument('--out',type=Path,default=ROOT/'results/figures')
    args=parser.parse_args()
    d=args.out
    if d.exists() and any(d.iterdir()):raise FileExistsError('Specify a fresh output directory')
    d.mkdir(parents=True,exist_ok=True)
    rr,err,ncells=source7(args.results)
    rs,raw=source8(args.results,rr)
    print('Verified aggregate inputs',len(rr),len(rs),len(raw),flush=True)
    t7=draw7(d,rr);t8=draw8(d,rs,raw)
    export(d/'Fig_S7_source.tsv',rr)
    export(d/'Fig_S8_source.tsv',rs)
    export(d/'Fig_S8_archive_source.tsv',raw)
    (d/'legends.md').write_text(LEGENDS,encoding='utf-8')
    export(d/'source_checks.tsv',[dict(file=f,sha256=sha(args.results/f)) for f in SOURCES])
    export(d/'numeric_QA.tsv',[dict(check=k,value=v,status='PASS') for k,v in [
        ('S7 RORs and both nominal confidence limits',len(rr)),
        ('S7 four-cell strata checked',ncells),
        ('S7 maximum absolute discrepancy',err),
        ('S7 sparse April constipation estimates',2),
        ('S8 original and supplemented rows by pair and receipt quarter',8),
        ('S8 receipt and archive quarter combinations across arms',12),
        ('S8 monthly source rows reconciled',36),
        ('S8 raw demographic-file denominators',2),
        ('S7 editable, non-overlapping SVG text elements',t7),
        ('S8 editable, non-overlapping SVG text elements',t8)]])
    print('Figure source checks passed; visual review of exports required.')
if __name__=='__main__':main()
