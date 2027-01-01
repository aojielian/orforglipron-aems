from pathlib import Path
from collections import Counter,defaultdict
from xml.etree import ElementTree as X
import csv,re,math,hashlib
import sys
D=Path(sys.argv[1]) if len(sys.argv)>1 else Path('results');F=D/'figures'
def read(n):
 with (D/n).open(encoding='utf8') as h:return list(csv.DictReader(h,delimiter='\t'))
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
for r in read('figures/source_checks.tsv'):
 assert sha(D/r['file'])==r['sha256']
def svg(n):
 a=X.parse(F/f'Fig_S{n}.svg')
 def tags(name):return a.findall('.//{*}'+name)
 txt=[(x.text,float(x.attrib['x']),float(x.attrib['y'])) for x in tags('text')]
 paths=[(list(map(float,re.findall(r'[-\d.]+',x.attrib['d']))),x.attrib.get('style','')) for x in tags('path')]
 return txt,paths,tags('use')
txt,paths,uses=svg(7)
S=read('figures/Fig_S7_source.tsv')
def key(x):return tuple(x[k] for k in ['cohort','window','spec','model','event'])
est={key(x):x for x in read('core/estimates.tsv')}
cell=defaultdict(list)
for r in read('core/strata.tsv'):cell[key(r)].append(list(map(int,(r[c] for c in 'abcd'))))
assert len(S)==len(uses)==len(set(map(key,S)))==44
assert len(txt)==132
assert sum(len(cell[key(r)]) for r in S)==320
err=[];coerr=[]
for n,r in enumerate(S):
 k=key(r);row=int(r['row'])
 assert r['cohort']==('ALL_SEMA' if r['panel']=='a' else 'ALL_TIRZ')
 assert r['window']==['M4','M5','M6','M7','M8','M9','full','May_Sep','Jun_Sep','Q3','full'][row-1]
 assert r['model']==(['R']*6+['RQ']*4+['RM'])[row-1]
 assert r['spec']=='baseline' and r['event']==(['NAUSEA','CONSTIPATION'][n%2])
 e=est[k]
 assert all(r[q]==e[q] for q in e.keys()&r.keys())
 a,b,c,d=(sum(x) for x in zip(*cell[k]))
 assert [a+b,c+d,a,c]==[int(r[q]) for q in ['selected_target_n','selected_comparator_n','selected_target_events','selected_comparator_events']]
 assert all(min(x)>=0 for x in cell[k])
 shared=[x for x in cell[k] if sum(x[:2])*sum(x[2:])]
 assert (min(sum(x[0] for x in shared),sum(x[2] for x in shared))<5)==(r['sparse']=='1')==(row==1 and r['event']=='CONSTIPATION')
 # Scalar RBG variance on shared support
 A=B=P=Q=T=0
 for i,j,g,h in shared:
  N=i+j+g+h
  A+=i*h/N;B+=j*g/N;P+=(i+h)*i*h/(N*N);Q+=(j+g)*j*g/(N*N);T+=((i+h)*j*g+(j+g)*i*h)/(N*N)
 se=math.sqrt((P/A**2+Q/B**2+T/(A*B))/2)
 expected=[A/B,A/B*math.exp(-1.959963984540054*se),A/B*math.exp(1.959963984540054*se)]
 values=[float(r[c]) for c in ['ror_mh','ci_low','ci_high']]
 err.extend(abs(x-y) for x,y in zip(expected,values))
 label=f'{values[0]:.2f} ({values[1]:.2f}–{values[2]:.2f})'
 X0=0 if n%2==0 else 184
 xp=[x for s,x,y in txt if s=='1' and x>140+X0 and x<230+X0][0]
 xp2=[x for s,x,y in txt if s=='2' and x>140+X0 and x<230+X0][0]
 calc=lambda v:xp+(xp2-xp)*math.log2(v)
 sy=sorted([float(t.attrib['y']) for t in uses if float(t.attrib['x'])<270])[row-1+(0 if r['panel']=='a' else 11)]
 refs=[x.attrib for x in uses if float(x.attrib['y'])==sy and 140+X0<float(x.attrib['x'])<230+X0]
 assert len(refs)==1 and ('fill: #ffffff' in refs[0]['style'])==(r['sparse']=='1')
 ci=[t for t,s in paths if len(t)==4 and t[1]==t[3]==sy and 140+X0<t[0]<t[2]<230+X0 and 'stroke-width: 1.15' in s]
 assert len(ci)==1
 coerr.extend([abs(v-calc(h)) for v,h in zip([float(refs[0]['x']),ci[0][0],ci[0][2]],values)])
 assert any(s==label and abs(y-sy)<3 and x==275+X0 for s,x,y in txt)
 assert any(s==f'{a+b:,} / {c+d:,}' and abs(y-sy)<3 for s,x,y in txt)
 assert any(s==r['receipt']+('†' if row==11 else '') and abs(y-sy)<3 for s,x,y in txt)
assert max(err)<1e-12 and max(coerr)<1e-5
print('S7 max MH/RBG numerical error',max(err),'max plotted vs expected point/CI discrepancy (pt)',max(coerr))
txt,paths,uses=svg(8)
assert len(txt)==76
D8=read('figures/Fig_S8_source.tsv');d8a=read('figures/Fig_S8_archive_source.tsv')
mix=read('reporter/reporter_mix.tsv');months=read('reporter/source_by_month.tsv')
labels=Counter(t for t,x,y in txt)
segments=[(p[0],p[2],p[1],s) for p,s in paths if len(p)==8 and p[5]-p[1]==11]
ys=sorted(set(t[2] for t in segments));assert len(ys)==8
cols=['consumer','known_hcp','lawyer','other_unknown']
colors=['#206d93','#42a995','#595067','#e3b466']
diff=[];nseg=0;j=0
for r in D8:
 keys=['comparison','analysis_set','arm','drug','archive_quarter','first_receipt_quarter']
 def sel(z,op=False):return all(z[k]==r[k] for k in keys if not (op and k=='archive_quarter' and r[k]=='All'))
 m=[x for x in mix if sel(x)];assert len(m)==1 and all(r[q]==v for q,v in m[0].items())
 b=[x for x in months if sel(x,True)]
 assert all(sum(int(x[k]) for x in b)==int(r[k]) for k in ['N','occp_blank',*cols,*['filled_'+c for c in cols]])
 N=int(r['N']);blank=int(r['occp_blank']);s=f'{blank:,} / {N:,}'
 if r['panel']=='a':
  yy=ys[j];j+=1
  assert any(t==s and abs(y-yy-7.5)<1.0 for t,x,y in txt)
  for org,prefix in [(131,''),(279,'filled_')]:
   zz=[a for a in segments if a[2]==yy and org<=a[0]<org+135]
   k=0
   for c,col in zip(cols,colors):
    v=int(r[prefix+c])
    if v:
     z=[a for a in zz if col in a[3]];assert len(z)==1
     diff.extend([abs(z[0][0]-org-135*k/N),abs(z[0][1]-org-135*(k+v)/N)])
     nseg+=1
    k+=v
   assert k==N
 else:s+=f' ({100*blank/N:.1f}%)'
 labels[s]-=1
assert min(labels.values())>=0
assert len(D8)==20 and len(d8a)==2 and nseg==len(segments) and max(diff)<1e-5
for r in d8a:
 assert r in read('reporter/archive_occupations.tsv') and r['scope']=='raw_DEMO_rows' and r['occp_code']=='missing'
 n,N=int(r['n']),int(r['N'])
 assert any(f'{n:,} / {N:,} blank ({100*n/N:.1f}%)' in t and r['archive_quarter'][-2:] in t for t,x,y in txt)
print('S8 nonzero stacked segments',len(segments),'max absolute plotted boundary discrepancy (pt)',max(diff))
for f in sorted(F.iterdir()):print(f,sha(f))
