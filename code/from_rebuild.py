"""Use a newly rebuilt tree after its 96-row reconciliation, retaining the byte-locked local bridge separately."""
from pathlib import Path
import csv,hashlib,argparse,sys,importlib.util
import local_joint as j
ap=argparse.ArgumentParser()
ap.add_argument('--project-root',type=Path,required=True)
ap.add_argument('--out',type=Path,required=True)
a=ap.parse_args()
P=a.project_root.resolve()
if not __debug__:raise RuntimeError('Do not use -O')
with (P/'rebuild_qa/reconciliation.tsv').open() as f:qa=list(csv.DictReader(f,delimiter='\t'))
assert len(qa)==96 and all(x['check']=='PASS' and int(x['cell_rows'])==8 and float(x['max_abs_error'])<1e-9 for x in qa)
rows=[]
for f,sha in j.HASHES.items():
 with (P/f).open('rb') as stream:h=hashlib.file_digest(stream,'sha256').hexdigest()
 if f.suffix!='.sqlite':assert h==sha,f
 rows.append(dict(input=str(f),frozen=sha,rebuilt=h,byte_equal=int(h==sha)))
spec=importlib.util.spec_from_file_location('regenerated',P/j.S5)
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
assert m.ROOT==P
est,cells=j.compute(m,P)
a.out.mkdir(parents=True,exist_ok=False)
for name,r in [('joint_estimates',est),('joint_strata',cells),('rebuilt_checks',rows)]:j.write(a.out/(name+'.tsv'),r)
print('Rebuilt joint models',len(est),'strata',len(cells))
