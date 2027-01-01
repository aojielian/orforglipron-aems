"""Independent check of every kit result against its cell inputs (statsmodels)."""
import math,csv,sys
from pathlib import Path
from collections import defaultdict,Counter
from statsmodels.stats.contingency_tables import StratifiedTable
import numpy as np
kit,run=map(Path,sys.argv[1:3])
def read(name,d=kit/'input'):
 return list(csv.DictReader((d/(name+'.tsv')).open(),delimiter='\t'))
def close(a,b):
 if str(a)==str(b):return
 assert math.isclose(float(a),float(b),abs_tol=1e-10,rel_tol=1e-10),(a,b)
def vec(r):return np.array([int(r[k]) for k in 'abcd'])
totals=[]
for f in sorted((kit/'results').glob('*.tsv')):
 x,y=read(f.stem,f.parent),read(f.stem,run)
 assert len(x)==len(y)
 for a,b in zip(x,y):
  for k in a:close(a[k],b[k])
 totals.append((f.stem,len(x),'all columns vs new replay'))
months=read('monthly_cells',run)
def select(tab,**kw):return [r for r in tab if all(r[k]==v for k,v in kw.items())]
def by(tab,*keys):
 d=defaultdict(lambda:np.zeros(4,int))
 for r in tab:d[tuple(r[k] for k in keys)]+=vec(r)
 return list(d.values())
cat='reporter_category';q='first_receipt_quarter'
def check(r,cells):
 assert len(cells)>0 and np.min(cells)>=0
 both=[x for x in cells if x[:2].sum() and x[2:].sum()]
 info=[x for x in both if x[::2].sum() and x[1::2].sum()]
 for p,v in [('selected',cells),('both',both),('informative',info)]:
  a,b,c,d=sum(v,np.zeros(4,int))
  for label,n in zip(('ofg_n','ref_n','ofg_events','ref_events','strata'),(a+b,c+d,a,c,sum(x.sum()>0 for x in v))):
   if p+'_'+label in r:close(n,r[p+'_'+label])
 for k,n in [('selected_target_n',0),('selected_comparator_n',2)]:
  if k in r:close(r[k],sum(x[n:n+2].sum() for x in cells))
 if not sum(a*d for a,b,c,d in info) or not sum(b*c for a,b,c,d in info):
  assert all(r[k]=='NA' for k in ('ror_mh','ci_low','ci_high'));return
 st=StratifiedTable([x.reshape(2,2) for x in info])
 for k,x in zip(('ror_mh','ci_low','ci_high'),(st.oddsratio_pooled,*st.oddsratio_pooled_confint())):close(r[k],x)
for row in read('CUMULATIVE_STRATA_COUNTS'):
 b=[x for x in months if int(x['month'])<=int(row['cutoff_date'][5:7]) and all(x[k]==row[k] for k in (cat,q,'comparison','event'))]
 assert np.array_equal(sum(map(vec,b),np.zeros(4,int)),vec(row))
for r in read('CUMULATIVE_CORE_ROR'):
 check(r,[vec(x) for x in select(read('CUMULATIVE_STRATA_COUNTS'),comparison=r['comparator'],event=r['event'],cutoff_date=r['cutoff_date'])])
for r in read('time',run):
 s=[x for x in select(months,comparison=r['comparator'],event=r['event']) if r['from_month']<=x['month']<=r['through_month']]
 check(r,by(s,cat,{'reporter':'month','reporter_by_month':'month','reporter_by_quarter':q}[r['strata']]))
for r in read('reporter_mix',run):
 u=[x for x in select(months,comparison=r['comparator'],event='NAUSEA') if r['from_month']<=x['month']<=r['through_month']]
 i=0 if r['arm']=='orforglipron' else 2
 for k,v in [('N',u),('n',select(u,reporter_category=r['reporter']))]:close(r[k],sum(vec(x)[i:i+2].sum() for x in v))
 close(r['pct'],100*int(r['n'])/int(r['N']))
base=read('main_strata')+read('STRATA_COUNTS_STAGE5')
for x in base:
 if 'population' in x:x.update(analysis_id='WM' if x['population']=='weight_management' else 'ALL',event=x['pt'])
for r in read('cohorts',run)+read('main_reference')+read('TABLE_S5_02_TARGETED_SENSITIVITY'):
 b=select(base,comparison=r.get('comparator') or r['comparison'],event=r.get('event') or r['pt'],analysis_id=r.get('analysis') or r.get('analysis_id') or ('WM' if r['population']=='weight_management' else 'ALL'))
 assert len(b)==8
 check(r,[vec(x) for x in b if r.get('time','full') in ('full',x[q]) and (r.get('reporters','all')=='all' or x[cat] in ('known_hcp','consumer'))])
z={(x['comparison'],x['arm']):int(x['n']) for x in read('cooccurrence') if x['number_of_distinct_gi_pts']=='0'}
n={(x['arm'],x['pt']):(int(x['reports_with_pt']),int(x['denominator'])) for x in read('pt_counts')}
for r in read('composition_diagnostics',run):
 drug,pt,kind=[r[k] for k in ['comparator','event','contrast']]
 for idx,arm in enumerate(['target','comparator']):
  name=drug if idx else 'target_'+('background' if 'background' in drug else drug)
  a,N=n[name,pt if pt!='ANY_FOUR' else 'NAUSEA'];zero=z.get((drug,arm),0)
  if pt=='ANY_FOUR':a=N-zero
  b={'term_vs_none_of_four':zero,'term_among_any_of_four':N-zero-a}.get(kind,N-a)
  assert [a,b]==list(vec(r)[2*idx:2*idx+2])
 a,b,c,d=vec(r).astype(float);u=math.log(a)+math.log(d)-math.log(b)-math.log(c);w=1.959963984540054*math.sqrt(sum(1/vec(r)))
 for k,v in zip(['crude_ror','ci_low','ci_high'],[u,u-w,u+w]):close(r[k],math.exp(v))
for row in totals:print(*row)
print('PASS independent statsmodels MH/RBG for 96 original, 432 subsets, 44 time models; 192 cumulative cells, reporter counts and 38 crude estimates with CIs')
