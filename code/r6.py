"""Report-based R6 analyses. Run without -O."""
import argparse,sys,csv,json,math
from pathlib import Path
from collections import Counter,defaultdict
from itertools import product
import numpy as np
from scipy.special import log_ndtr
from scipy.stats import false_discovery_control
from statsmodels.stats.contingency_tables import StratifiedTable
if not __debug__:raise RuntimeError('Do not use -O')
D=Path(__file__).resolve().parents[1]
ap=argparse.ArgumentParser()
for flag,path in [('project-root',D.parents[1]),('out',D/'results/core'),('aggregate',D/'results/aggregate'),('plan',D/'plan'),('joint',D/'results/joint')]:
 ap.add_argument('--'+flag,type=Path,default=path)
args=ap.parse_args()
P=args.project_root.resolve();O=args.out
S=P/'stage5_targeted_supplement/run_20261120_132031'
sys.path[:0]=[str(S/'analysis_code'),str(P/'STAGE4_TARGETED_REVISION/code')]
import stage5_core as m, formulation_composition as fc, fields_ascii as fa
O.mkdir(exist_ok=False,parents=True)
def read(p):
 with p.open(encoding='utf-8-sig') as f:return list(csv.DictReader(f,delimiter='\t'))
def out(name,rows):
 with (O/(name+'.tsv')).open('w') as f:
  w=csv.DictWriter(f,rows[0].keys(),delimiter='\t',lineterminator='\n')
  w.writeheader()
  for r in rows:w.writerow({k:'NA' if v is None else v for k,v in r.items()})
QA=Counter()
def ok(k,val):
 assert val,k
 QA[k]+=1
def near(x,y,tol=1e-9):
 if x in ('NA','',None) or y in ('NA','',None):return x in ('NA','',None) and y in ('NA','',None)
 return math.isclose(float(x),float(y),abs_tol=tol,rel_tol=tol)
C,G,H,E,T=m.load_cohorts();m.baseline(H,E,G,T);F=m.read_route(H)
ok('frozen baselines',all(x['status']=='PASS' for x in m.CHECKS))
sem,tir=m.PAIR
us={p for p in C if C[p][4]=='US'}
mo={p:int(C[p][2][4:6]) for p in C}
period={f'M{i}':{p for p,j in mo.items() if j==i} for i in range(4,10)}
period.update(full=set(C),Q2={p for p,j in mo.items() if j<=6},Q3={p for p,j in mo.items() if j>=7},
              May_Sep={p for p,j in mo.items() if j>=5},Jun_Sep={p for p,j in mo.items() if j>=6})
uk='Unknown/missing'
def subset(pair,ps):return tuple(arm & ps for arm in pair)
def subname(pop,drug):return ('ALL' if pop==m.BASE[0] else 'WM')+'_'+drug[:4].upper()
pairs={subname(*k):v for k,v in H.items()}
pairs.update({'US_'+k:subset(v,us) for k,v in list(pairs.items())})
for key in ('ALL','WM'):
 a,b=pairs[key+'_SEMA']
 for tag,f in zip(['ORAL','INJECTABLE'],m.FORM):
  v=(a,{p for p in b if F[p]==f})
  pairs['ROUTE_'+key+'_'+tag]=v
  if key=='WM':pairs['US_WM_'+tag]=subset(v,us)
arms=('target','comparator')
with m.open_db() as con:
 demo={p:(age,unit,sex or '') for p,age,unit,sex in con.execute('select pid,age,age_cod,sex from cases') if p in C}
 wm=defaultdict(set)
 terms=[x['pt'] for x in read(P/'STAGE1_ANALYSIS/config/indication_dictionary.tsv') if x['category']=='weight_management']
 for p,seq in con.execute("select pid,seq from indi where seq<>'' and pt in (?,?,?,?,?)",terms):
  if p in F:wm[p].add(seq)
 semas={p:{sem} for p in F};keys={p:(C[p][1],C[p][0],None) for p in F}
 raw=fc.reread_drug_members(P,keys,fc.matched_ps_rows(con,semas))[0][sem]
 rx=defaultdict(set)
 for p,pt in con.execute('select pid,pt from reac'):
  if p in C and pt:rx[p].add(pt)
 bg={p for p, in con.execute("select pid from cases join source using(pid) where reporttype='1' and init_fda_dt between '20260401' and '20260930'")}
 bg-={p for p, in con.execute("select distinct pid from drug where molecule='orforglipron'")}
 common=bg-set(C)
 ok('background N',(len(bg),len(common))==(579742,514309))
 bgs={'background':bg,'common_background':common}
 ep={pt:{p for p, in con.execute("select pid from reac where pt=?",(pt,))} for pt in E}
xml=json.loads((P/'STAGE4_TARGETED_REVISION/local_only/fields_xml_selected_for_route.json').read_bytes())
def classify(rows,x):
 evidence=fa.sema_evidence(rows,x)
 return fc.classification({k for v in evidence.values() for k in v})
strict={};links=Counter();flow=Counter()
for p,records in raw.items():
 x=xml[str(p)];ok('recovered formulation',classify(records,x)==F[p])
 keep=[r for r in records if r['seq'] in wm[p]]
 ok('own PS WM status',bool(keep)==(p in pairs['WM_SEMA'][1]))
 if not keep:continue
 xi=x if len(records)==1 else {'drug_link_status':'no_unique_ASCII_row'}
 strict[p]=classify(keep,xi)
 for scope in ['global']+(['US'] if p in us else []):
  links[scope,F[p],strict[p],len(records),len(keep),len({classify([r],xi) for r in records})>1]+=1
out('same_sequence',[dict(region=a,report_class=b,same_sequence_class=c,ps_rows=d,wm_ps_rows=e,row_classes_differ=int(f),reports=n) for (a,b,c,d,e,f),n in sorted(links.items())])
for a,arm in zip(arms,pairs['ALL_SEMA']):
 for p in arm:
  reason=('no_linked_WM' if p not in pairs['WM_SEMA'][arms.index(a)] else 'country_blank' if not C[p][4] else 'non_US' if p not in us else 'retained_target' if a=='target' else F[p])
  flow[a,*G[p],reason]+=1
out('US_WM_flow',[dict(arm=a,reporter=b,quarter=c,disposition=d,n=n) for (a,b,c,d),n in sorted(flow.items())])
for form,tag in zip(m.FORM,['ORAL','INJECTABLE']):
 for region in ('ROUTE','US'):
  key=region+'_WM_'+tag;a,b=pairs[key]
  pairs['STRICT_'+key]=(a,{p for p in b if strict[p]==form})
age={p:fa.CASE_FEATURES.age_band(a,u) for p,(a,u,s) in demo.items()}
known={p for p in age if age[p]!=uk}
sex={p:s if s in ('F','M') else 'unknown_other' for p,(a,u,s) in demo.items()}
ok('age anchors',[len(x&known) for x in [T,*pairs['ALL_SEMA'],*pairs['ALL_TIRZ']]]==[616,616,11726,614,20032])
attrs={'age_stage3_R6':age,'sex_R5':sex,'OCCR_COUNTRY':{p:C[p][4] or 'blank' for p in C},'reporter':{p:G[p][0] for p in C},
       'age_record':{p:'valid' if p in known else 'blank' if not a and not u else 'incomplete_or_invalid' for p,(a,u,s) in demo.items()},
       'sex_raw':{p:s or 'blank' for p,(_,_,s) in demo.items()},'OCCP_COD':{p:C[p][3] or 'blank' for p in C}}
coverage=[]
for key,pair in [('TARGET',(T,)),*pairs.items()]:
 for a,arm in zip(arms,pair):
  for field,v in attrs.items():
   for val,n in sorted(Counter(v[p] for p in arm).items()):
    coverage.append(dict(cohort=key,arm=a,field=field,value=val,n=n,N=len(arm),pct=100*n/len(arm)))
out('coverage',coverage)
print('Eligibility, age and route verified',flush=True)
ages=['<18','18-44','45-64','65-74','75+',uk]
classes={'RQ':['all'],'RQ_age':ages,'RQ_sex':['F','M','unknown_other'],'RM':['all'],'R':['all']}
def split(pair,model,window):
 buckets={};tiers=classes[model]
 times=list(range(4,10)) if model=='RM' else [window] if model=='R' else ['Q2','Q3']
 for k in product(m.CATS,times,tiers):buckets[k]=(set(),set())
 for j,arm in enumerate(pair):
  for p in arm:
   cat,q=G[p];tm=mo[p] if model=='RM' else window if model=='R' else q
   lev=age[p] if model=='RQ_age' else sex[p] if model=='RQ_sex' else 'all'
   buckets[cat,tm,lev][j].add(p)
 return buckets
def support(buckets):
 return tuple(set().union(*(v[i] for v in buckets.values() if all(v))) for i in range(2))
def crude(a,b,c,d):
 if not min(a,b,c,d):return (None,None,None)
 r=a*d/(b*c);s=math.exp(1.959963984540054*math.sqrt(sum(1/v for v in (a,b,c,d))))
 return r,r/s,r*s
def effect(mat):
 use=[v for v in mat if sum(v[:2])*sum(v[2:])>0]
 info=[(a,b,c,d) for a,b,c,d in use if (a+c)*(b+d)]
 r={}
 for label,s in zip(['selected','both_arm','event_informative'],[mat,use,info]):
  a,b,c,d=[sum(x[j] for x in s) for j in range(4)]
  for k,x in zip(('target_n','comparator_n','target_events','comparator_events','strata'),[a+b,c+d,a,c,sum(bool(sum(x)) for x in s)]):r[label+'_'+k]=x
 A=B=V1=V2=V3=U=V=0.
 for a,b,c,d in info:
  n=a+b+c+d;ad=a*d/n;bc=b*c/n
  A+=ad;B+=bc
  V1+=(a+d)*ad/n;V2+=((a+d)*bc+(b+c)*ad)/n;V3+=(b+c)*bc/n
  U+=(a*d-b*c)/n;V+=(a+b)*(a+c)*(b+d)*(c+d)/(n*n*(n-1))
 est=lo=hi=p=None
 if A*B>0:
  est=A/B
  sd=math.sqrt((V1/A**2+V2/(A*B)+V3/B**2)/2)
  lo,hi=[math.exp(math.log(est)+z*sd) for z in [-1.959963984540054,1.959963984540054]]
  p=math.log(2)+float(log_ndtr(-abs(U)/math.sqrt(V)))
  st=StratifiedTable([np.array(x,dtype=float).reshape(2,2) for x in use])
  ok('independent statsmodels RBG',all(near(x,y,1e-8) for x,y in zip((est,lo,hi),(st.oddsratio_pooled,*st.oddsratio_pooled_confint()))))
  ok('independent statsmodels CMH',near(st.test_null_odds().statistic,U**2/V,1e-8))
 else:ok('not estimable verified',not info or not any(a*d for a,b,c,d in use) or not any(b*c for a,b,c,d in use))
 return dict(**r,ror_mh=est,ci_low=lo,ci_high=hi,log_p=p,sparse=int(min(r['both_arm_target_events'],r['both_arm_comparator_events'])<5),status='estimable' if est else 'no_shared_strata' if not use else 'no_variation' if not info else 'zero_cross_product')
rows=[];cells=[];idx={};sc={}
def fit(key,pair,window='full',spec='baseline',model='RQ',events=E,buck=None):
 if buck is None:buck=split(pair,model,window)
 assert not pair[0]&pair[1]
 for pt,y in events.items():
  hdr=dict(cohort=key,window=window,spec=spec,model=model,event=pt)
  ix=tuple(hdr.values())
  assert ix not in idx
  mat=[]
  for (cat,tm,lev),(t,c) in buck.items():
   a=len(t&y);b=len(t)-a;cc=len(c&y);d=len(c)-cc
   mat.append((a,b,cc,d))
   cells.append(dict(**hdr,reporter=cat,period=tm,level=lev,a=a,b=b,c=cc,d=d,both=int(bool(t and c)),informative=int(bool(t and c and a+cc and b+d))))
   sc[ix+(cat,tm,lev)]=mat[-1]
  vals=tuple(map(sum,zip(*mat)));a,b,c,d=vals
  ok('selected cells totals',min(vals)>=0 and (a+b,c+d)==tuple(map(len,pair)) and (a,c)==tuple(len(v&y) for v in pair))
  cr,cl,ch=crude(*vals);r=effect(mat)
  r=dict(**hdr,**r,crude_ror=cr,crude_low=cl,crude_high=ch)
  idx[ix]=r;rows.append(r)
def get(key,pt,w='full',s='baseline',model='RQ'):return idx[key,w,s,model,pt]
def checkest(r,ref,src,tol=1e-9):
 for v in ('ror_mh','ci_low','ci_high'):ok(src+' effects',near(r[v],ref[v],tol))
 for k in r.keys()&ref.keys():
  if k.startswith(('selected_','both_arm_','event_informative_')):ok(src+' supports',int(ref[k])==r[k])
def fromkit(n):return read(args.aggregate/(n+'.tsv'))
kr={p for p in C if G[p][0] in ('consumer','known_hcp')}
cn={p for p in kr if G[p][0]=='consumer'}
for key,pair in pairs.items():
 fit(key,pair)
 if key.startswith('STRICT'):continue
 for w in ['full','Q2','Q3']:
  v=subset(pair,period[w])
  if w!='full':fit(key,v,w)
  fit(key,subset(v,kr),w,'known_reporters')
  fit(key,subset(v,cn),w,'consumer_only')
 for w in ['May_Sep','Jun_Sep',*[f'M{i}' for i in range(4,10)]]:
  fit(key,subset(pair,period[w]),w,model='R' if w in ('M4','M5','M6','M7','M8','M9') else 'RQ')
 fit(key,pair,model='RM')
 if key.startswith('ALL_'):
  for i in range(4,10):fit(key,subset(pair,{p for p in C if mo[p]<=i}),'Apr_to_'+str(i),events={pt:E[pt] for pt in m.CORE})
 ka=subset(pair,known)
 fit(key,ka,spec='known_age')
 for sp,v,mod in [('known_age',ka,'RQ_age'),('age_unknown_retained',pair,'RQ_age'),('sex_unknown_retained',pair,'RQ_sex')]:
  buck=split(v,mod,'full');both=support(buck)
  fit(key,v,spec=sp,model=mod,buck=buck)
  fit(key,both,spec=sp+'_same_support')
  for pt in E:
   u=get(key,pt,'full',sp,mod);z=get(key,pt,'full',sp+'_same_support')
   ok('same-support reports and events',all(u['both_arm_'+q]==z['selected_'+q]==z['both_arm_'+q] for q in ['target_n','comparator_n','target_events','comparator_events']))
print('Time, reporter and demographic models complete',flush=True)
# Compare source cells, support and unrounded estimates.
def basekey(x):
 return x.get('analysis_id') or subname(x.get('population','original_spontaneous_ps'),x.get('comparison') or x['comparator'])
def chkcell(x,k,w='full',model='RQ',label='archived'):
 tm=x['first_receipt_quarter'] if model=='RQ' else w
 ok(label+' abcd',sc[k,w,'baseline',model,x.get('event') or x['pt'],x['reporter_category'],tm,'all']==tuple(int(x[c]) for c in 'abcd'))
s4=P/'STAGE4_TARGETED_REVISION'
for file,src in [(s4/'17A_BASELINE_REPORTER_MH_STRATUM_COUNTS.tsv','S4'),(S/'STRATA_COUNTS_STAGE5.tsv','S5'),(S/'CUMULATIVE_STRATA_COUNTS.tsv','S6')]:
 for x in read(file):
  if src=='S4' and x['estimation_plan']!='HP_corrected_reporter_quarter':continue
  w='Apr_to_'+x['cutoff_date'][6] if src=='S6' else 'full'
  chkcell(x,basekey(x),w,label=src)
  if src=='S6':
   monthly=[sc[basekey(x),'M'+str(i),'baseline','R',x['event'],x['reporter_category'],'M'+str(i),'all'] for i in range(4,int(x['cutoff_date'][6])+1) if ('Q2' if i<=6 else 'Q3')==x['first_receipt_quarter']]
   ok('S6 reconstructed from monthly',all(sum(row[j] for row in monthly)==int(x[c]) for j,c in enumerate('abcd')))
for file,src in [(s4/'03B_HP_CORRECTED_REPORTER_QUARTER_EFFECTS.tsv','S4'),(S/'TABLE_S5_02_TARGETED_SENSITIVITY.tsv','S5'),(S/'CUMULATIVE_CORE_ROR.tsv','S6')]:
 for x in read(file):
  w='Apr_to_'+x['cutoff_date'][6] if src=='S6' else 'full'
  checkest(get(basekey(x),x.get('event') or x['pt'],w),x,src)
assert [QA[k+' abcd'] for k in ('S4','S5','S6')]==[192,384,192]
for x in fromkit('monthly_cells'):chkcell(x,basekey(x),'M'+x['month'],'R','monthly')
for x in fromkit('time'):
 w='M'+x['from_month'] if x['strata']=='reporter' else {'4':'full','5':'May_Sep','6':'Jun_Sep','7':'Q3'}[x['from_month']]
 model={'reporter':'R','reporter_by_quarter':'RQ','reporter_by_month':'RM'}[x['strata']]
 checkest(get(basekey(x),x['event'],w,model=model),x,'kit time')
for x in fromkit('cohorts'):
 k=x['analysis']
 if k in ('ALL','WM'):k+='_'+x['comparator'][:4].upper()
 checkest(get(k,x['event'],x['time'],'baseline' if x['reporters']=='all' else 'known_reporters'),x,'kit subsets')
for x in fromkit('reporter_mix'):
 k=basekey(x);v=pairs[k][0 if x['arm']=='orforglipron' else 1]
 y=[p for p in v if int(x['from_month'])<=mo[p]<=int(x['through_month'])]
 ok('reporter mix',len(y)==int(x['N']) and sum(G[p][0]==x['reporter'] for p in y)==int(x['n']))
for file,mode in [(s4/'06_SEX_STRATIFIED_CORE_ESTIMATES.tsv','sex'),(P/'STAGE2_SIGNAL_EVALUATION/tables/reporter_mh_summary.tsv','consumer')]:
 if file.exists():
  for x in read(file):
   if mode=='consumer' and x['estimation_plan']!='consumer_quarter':continue
   r=get(basekey(x),x['pt'].upper(),'full','consumer_only' if mode=='consumer' else 'sex_unknown_retained','RQ' if mode=='consumer' else 'RQ_sex')
   checkest(r,x,mode,1e-6)
   if mode=='sex':
    checkest(get(basekey(x),x['pt'],s='sex_unknown_retained_same_support'),{k.removeprefix('same_support_rq_'):v for k,v in x.items() if k.startswith('same_support_rq_')},'sex shared')
def jointkey(x):
 k=x['analysis_id']
 return k.removeprefix('Q3_'),'Q3' if k.startswith('Q3_') else 'full'
for x in read(args.joint/'joint_strata.tsv'):chkcell(x,*jointkey(x),label='bridge')
joint=[]
for x in read(args.joint/'joint_estimates.tsv'):
 k,w=jointkey(x);r=get(k,x['event'],w)
 checkest(r,x,'bridge')
 ok('bridge logp',near(r['log_p'],x['log_p']))
 if k in ['US_WM_ORAL','US_WM_INJECTABLE'] and w=='full':joint.append((r,x))
assert len(joint)==12
qs=false_discovery_control([math.exp(r['log_p']) if r['log_p'] is not None else 1 for r,x in joint])
jqa=[]
for (r,x),q in zip(joint,qs):
 if r['log_p'] is None:q=None
 ok('scipy BH fixed 12',near(q,x['q_joint_bh12'],1e-12))
 jqa.append(dict(cohort=r['cohort'],event=r['event'],ror_abs_error=abs(float(x['ror_mh'])-r['ror_mh']) if q is not None else None,q_from_bridge=x['q_joint_bh12'],q_independent=q))
out('joint_BH_QA',jqa)
print('Historical and joint estimates verified',flush=True)
out('first_replay_QA',[dict(check=k,n=v) for k,v in QA.items()])
# Validate both backgrounds at fixed orforglipron membership.
back=[]
for label,v in bgs.items():
 for pt,y in ep.items():
  a=len(T&y);b=len(T)-a;c=len(v&y);d=len(v)-c
  r,l,h=crude(a,b,c,d)
  back.append(dict(background=label,event=pt,a=a,b=b,c=c,d=d,crude_ror=r,ci_low=l,ci_high=h))
out('fixed_target_backgrounds',back)
gi={pt:E[pt] for pt in m.PT[:4]}
union=set().union(*gi.values())
combo={p:tuple(int(p in y) for y in gi.values()) for p in C}
compete=read(args.plan/'competition.tsv')
compterms={x['pt'] for x in compete}
comp_only={p for p in C if rx[p] and rx[p]<=compterms}
with_comp={p for p in C if rx[p]&compterms}
assert not comp_only&union
fqs=[];overlap=[];compflow=[]
for key,pair in pairs.items():
 if key.startswith('STRICT'):continue
 for w,v in period.items():
  sub=subset(pair,v)
  model='R' if w in ('M4','M5','M6','M7','M8','M9') else 'RQ'
  for name,members in zip(arms,sub):
   hd=dict(cohort=key,window=w,arm=name)
   n=len(members)
   freq=Counter(combo[p] for p in members)
   for z in product([0,1],repeat=4):
    overlap.append(dict(**hd,**dict(zip(gi,z)),reports=freq[z],N=n))
   any4=len(members&union)
   ok('union reconciliation',sum(freq.values())==n and n-freq[(0,0,0,0)]==any4 and all(sum(x[j]*nn for x,nn in freq.items())==len(members&y) for j,y in enumerate(gi.values())))
   compflow.append(dict(**hd,N=n,any_four=any4,none_four=n-any4,multi_GI=sum(nn for x,nn in freq.items() if sum(x)>1),any_competitor=len(members&with_comp),exclusive_excluded=len(members&comp_only),mixed_retained=len(members&(with_comp-comp_only)),mixed_with_four=len(members&with_comp&union),no_PT=sum(not rx[p] for p in members),kept=n-len(members&comp_only)))
   if w=='full':
    for r in compete:
     pts={p for p in members if r['pt'] in rx[p]}
     fqs.append(dict(**hd,**r,mentions=len(pts),exclusive_set=len(pts&comp_only),mixed=len(pts-comp_only),N=n))
  fit(key,sub,w,'union',model,{'ANY_FOUR':union})
  fit(key,subset(sub,v-comp_only),w,'exclude_competing_only',model)
  fit(key,subset(sub,union),w,'within_four',model,gi)
  for pt,y in gi.items():
   fit(key,tuple((z-union)|(z&y) for z in sub),w,'versus_none_four',model,{pt:y})
   base=get(key,pt,w,'baseline',model)
   for spec in ['within_four','versus_none_four','exclude_competing_only']:
    z=get(key,pt,w,spec,model)
    ok('all GI index positive retained',all(z['selected_'+a+'_events']==base['selected_'+a+'_events'] for a in arms))
    if spec!='exclude_competing_only':
     for arm,vv in zip(arms,sub):
      expected=len(vv&union) if spec=='within_four' else len(vv-union)+len(vv&y)
      ok('noncase definition',z['selected_'+arm+'_n']==expected)
for x in fromkit('composition_diagnostics'):
 k=basekey(x);pt=x['event']
 if x['contrast']=='background_change_fixed_target':
  z=next(y for y in back if y['background']==x['comparator'] and y['event']==pt)
  vals=[z[u] for u in 'abcd'];est=[z[u] for u in ['crude_ror','ci_low','ci_high']]
 else:
  s={'any_of_four_vs_none':'union','original_crude':'baseline','term_vs_none_of_four':'versus_none_four','term_among_any_of_four':'within_four'}[x['contrast']]
  r=get(k,pt,s=s)
  vals=[]
  for arm in arms:
   n=r['selected_'+arm+'_events'];vals.extend([n,r['selected_'+arm+'_n']-n])
  est=[r[v] for v in ['crude_ror','crude_low','crude_high']]
 ok('kit composition 2x2 and intervals',vals==[int(x[u]) for u in 'abcd'] and all(near(y,x[u]) for y,u in zip(est,['crude_ror','ci_low','ci_high'])))
out('competition_terms',fqs);out('overlap16',overlap);out('composition_flow',compflow)
out('estimates',rows);out('strata',cells)
out('QA',[dict(check=k,n=v,status='PASS') for k,v in QA.items()])
out('specifications',[dict(cohort=k,window=w,spec=s,model=b,tests=len(v),events=' | '.join(v)) for (k,w,s,b),v in
    ((key,[r['event'] for r in rows if (r['cohort'],r['window'],r['spec'],r['model'])==key]) for key in sorted({x[:4] for x in idx}))])
print('PASS',len(rows),'models',len(cells),'cells',flush=True)
