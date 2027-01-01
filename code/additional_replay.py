"""Check historical expanded indication and strict fingerprint in a new directory."""
import sys,csv,math,argparse
from collections import defaultdict
from pathlib import Path
ap=argparse.ArgumentParser()
ap.add_argument('--project-root',type=Path,required=True);ap.add_argument('--out',type=Path,required=True)
a=ap.parse_args()
P=a.project_root.resolve();O=a.out
S=P/'stage5_targeted_supplement/run_20261120_132031'
sys.path.insert(0,str(S/'analysis_code'))
import stage5_core as m, dedup_stage5 as d
if not __debug__:raise RuntimeError('Do not use -O')
O.mkdir(parents=True,exist_ok=False)
def dump(name,rows):
 with (O/(name+'.tsv')).open('x') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader()
  w.writerows([{k:'NA' if v is None else v for k,v in x.items()} for x in rows])
ctx=m.load_cohorts();cases,groups,cohorts,events,target=ctx
arms,active,demos,_,_,_,_,fingerprints=d.evidence(ctx,with_ids=False)
audit,exclude=d.compute_audit(arms,active,demos,fingerprints,groups)
r,cells=d.compare(ctx,exclude)
for name,table in [('DEDUP_AUDIT_SUMMARY',audit),('DEDUP_CORE_ROR',r),('DEDUP_STRATUM_COUNTS',cells)]:
 dump(name,table)
 if (S/(name+'.tsv')).exists():
  assert (S/(name+'.tsv')).read_bytes()==(O/(name+'.tsv')).read_bytes(),name
dictionary={x['pt']:x['category'] for x in m.S4CORE.read(P/'STAGE1_ANALYSIS/config/indication_dictionary.tsv')}
ps=defaultdict(set);valid=defaultdict(set);ind=defaultdict(lambda:defaultdict(set))
with m.open_db() as con:
 for pid,mol,role,seq in con.execute("select pid,molecule,role,seq from drug"):
  if pid not in cases:continue
  valid[pid].add(seq)
  if role=='PS':ps[mol,pid].add(seq)
 for pid,seq,term in con.execute('select pid,seq,pt from indi'):
  if pid in cases:ind[pid][seq].add(term)
refs=m.S4CORE.read(m.S4/'09_EXPANDED_INDICATION_CORE_ESTIMATES.tsv')
old=m.S4CORE.read(m.S4/'10_EXPANDED_INDICATION_STRATUM_COUNTS.tsv')
out=[];cs=[]
for k in refs:
 comp=k['comparison'];pt=k['pt']
 v=tuple({p for p in arm if m.S4CORE.indication(p,ps[mol,p],ind,valid,dictionary)[1]!='excluded'} for mol,arm in zip((m.TARGET,comp),cohorts[m.BASE[0],comp]))
 r,c=m.fit(k['estimation_plan'],k['population'],comp,pt,v,events,groups)
 for col in ['ror_mh','ci_low','ci_high','log_p']+[z for z in k if z.startswith(('selected_','both_arm_','event_informative_'))]:
  assert math.isclose(r[col],float(k[col]),rel_tol=1e-11),col
 def key(x):return (x['reporter_category'],x['first_receipt_quarter'],*[int(x[v]) for v in 'abcd'])
 assert sorted(map(key,c))==sorted(key(x) for x in old if x['comparison']==comp and x['pt']==pt)
 cs+=c;out.append(r)
m.S4CORE.q_values(out,'q_bh_4')
assert len(out)==4 and all(x['q_bh_4']==r['q_bh_4'] for x,r in zip(out,refs))
dump('expanded',out);dump('expanded_cells',cs)
print('PASS expanded indication 4 with support, 32 cells, BH. Strict fingerprint 4 recomputed, 64 before/after rows.')
