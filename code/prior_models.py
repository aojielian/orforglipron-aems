"""Replay historical statistics in a new tree from a reconstructed project."""
from pathlib import Path
import csv,shutil,sys,subprocess,hashlib,argparse,datetime,os
p=argparse.ArgumentParser()
p.add_argument('--rebuilt',type=Path,required=True)
p.add_argument('--out',type=Path,required=True)
p.add_argument('--compare',type=Path)
a=p.parse_args()
src=a.rebuilt.resolve();o=a.out.resolve()
s1,s2,s3=map(Path,('STAGE1_ANALYSIS','STAGE2_SIGNAL_EVALUATION','STAGE3_CASE_BAYES'))
o.mkdir(parents=True,exist_ok=False)
for st in [s1,s2,s3]:
 for name in ['tables','reports','provenance','work']:(o/st/name).mkdir(parents=True)
 shutil.copytree(src/st/'scripts',o/st/'scripts')
shutil.copytree(src/s1/'config',o/s1/'config')
(o/'data').symlink_to(src/'data',target_is_directory=True)
shutil.copyfile(src/s1/'work/analysis.sqlite',o/s1/'work/analysis.sqlite')
def run(stage,name,*extra):
 script=stage/'scripts'/name
 print(datetime.datetime.now(datetime.timezone.utc).isoformat(),script,*extra,flush=True)
 subprocess.run([sys.executable,'-B',str(script),*extra],cwd=o,check=True)
for f in ('03_describe','04_disproportionality','05_sensitivity','09_descriptive_audit'):run(s1,f+'.py')
run(s2,'03_reporter_analysis.py')
for mode in ('freeze','analyze'):run(s2,'04_pt_profile.py',mode)
run(s3,'02_bayes_analysis.py')
# Verify factual gates for the new tree before the case script. Do not copy the old gate.
def read(f):
 with f.open() as stream:return list(csv.DictReader(stream,delimiter='\t'))
b=read(o/s1/'tables/primary_six_pt.tsv')
assert len(b)==6 and sorted(int(r['a']) for r in b)==[2,22,212,282,331,714]
assert all(int(r['a'])+int(r['b'])==3047 and int(r['c'])+int(r['d'])==579742 for r in b)
with (o/s3/'tables/00_GATE0_REPRO.tsv').open('x') as f:
 f.write('check\tstatus\nR6 reconstructed six-PT counts and both denominators\tPASS\n')
run(s3,'01_case_features.py')
if a.compare:
 with (o/'replay.tsv').open('w') as h:
  w=csv.writer(h,delimiter='\t',lineterminator='\n');w.writerow(['file','rows','byte_equal','sorted_rows_equal','frozen_sha','rebuilt_sha'])
  for st in [s1,s2,s3]:
   for f in sorted((o/st/'tables').glob('*.tsv')):
    old=a.compare/f.relative_to(o)
    if not old.exists() or f.name=='00_GATE0_REPRO.tsv':continue
    x,y=old.read_bytes(),f.read_bytes()
    w.writerow([f.relative_to(o),len(read(f)),x==y,sorted(x.splitlines())==sorted(y.splitlines()),hashlib.sha256(x).hexdigest(),hashlib.sha256(y).hexdigest()])
print('Historical replay completed',flush=True)
