"""Recompute aggregate JEI diagnostics. Use Python 3.10+ with numpy and pandas."""
import sys
from pathlib import Path
from statistics import NormalDist
import numpy as np
import pandas as pd

here=Path(__file__).resolve().parent
out=Path(sys.argv[1]) if len(sys.argv)==2 else here/'new_results'
if len(sys.argv)>2 or not __debug__: raise SystemExit('Run without -O, specifying at most one fresh output path')
Z=NormalDist().inv_cdf(.975)
C=list('abcd')
def read(file):
    return pd.read_csv(here/'input'/(file+'.tsv'),sep='\t',keep_default_na=False)
def mh(tab):
    # a,b orforglipron with, without term. c,d comparator with, without term.
    assert len(tab)>0 and (tab[C]>=0).all().all()
    tab=tab[C]
    both=tab[(tab.a+tab.b>0)&(tab.c+tab.d>0)]
    info=both[(both.a+both.c>0)&(both.b+both.d>0)]
    ret={}
    for label,g in [('selected',tab),('both',both),('informative',info)]:
        a,b,c,d=g.sum()
        for key,val in zip(('ofg_n','ref_n','ofg_events','ref_events','strata'),(a+b,c+d,a,c,(g.sum(axis=1)>0).sum())):
            ret[label+'_'+key]=int(val)
    a,b,c,d=info.to_numpy(float).T
    n=a+b+c+d
    r,s=a*d/n,b*c/n
    p,q=(a+d)/n,(b+c)/n
    R,S=r.sum(),s.sum()
    if min(R,S)<=0: return dict(**ret,ror_mh=np.nan,ci_low=np.nan,ci_high=np.nan,flag='not estimable')
    se=np.sqrt((p@r/R**2+(p@s+q@r)/(R*S)+q@s/S**2)/2)
    return dict(**ret,ror_mh=R/S,ci_low=R/S*np.exp(-Z*se),ci_high=R/S*np.exp(Z*se),
                flag='sparse' if min(ret['both_ofg_events'],ret['both_ref_events'])<5 else 'ok')

checks=[]
def check(tag,y,x):
    assert int(x.selected_target_n)==y['selected_ofg_n'] and int(x.selected_comparator_n)==y['selected_ref_n']
    delta=0.
    for k in ('ror_mh','ci_low','ci_high'):
        if np.isnan(y[k]):assert str(x[k]) in ('','NA','nan','None')
        else:delta=max(delta,abs(float(x[k])-y[k]))
    assert delta<1e-9,(tag,delta)
    checks.append(dict(contrast=tag,max_abs_error=delta,check='PASS'))

def periods():
    # Overlapping cutoffs, each drawn from the SAME frozen latest-version extract.
    keys=['comparison','event','reporter_category','first_receipt_quarter']
    u=read('CUMULATIVE_STRATA_COUNTS').sort_values(keys+['cutoff_date']).reset_index(drop=True)
    u['month']=u.cutoff_date.str[5:7].astype(int)
    assert len(u)==192 and u.groupby(keys).size().eq(6).all() and not u.duplicated(keys+['month']).any()
    t=u.copy()
    t[C]=u.groupby(keys)[C].diff().fillna(u[C]).astype(int)
    assert (t[C]>=0).all().all() and t.groupby(keys)[C].cumsum().equals(u[C])
    assert (t.assign(x=t.a+t.b,y=t.c+t.d).groupby([*keys[:1],*keys[2:],'month'])[['x','y']].nunique()==1).all().all()
    valid=(t.month<=6)==(t.first_receipt_quarter=='Q2')
    assert (t.loc[~valid,C]==0).all().all()
    t=t[valid].drop(columns='cutoff_date')
    assert len(t)==96
    for _,x in read('CUMULATIVE_CORE_ROR').iterrows():
        g=t[(t.comparison==x.comparator)&(t.event==x.event)&(t.month<=int(x.cutoff_date[5:7]))]
        check(' '.join([x.comparator,x.event,x.cutoff_date]),mh(g.groupby(keys[2:])[C].sum()),x)
    est,rep=[],[]
    for (drug,pt),g in t.groupby(keys[:2],sort=False):
        for start,end,mode in [(4,9,'quarter'),(5,9,'quarter'),(6,9,'quarter'),(7,9,'quarter'),(4,9,'month')]+[(j,j,'single') for j in range(4,10)]:
            s=g[g.month.between(start,end)]
            v=s if mode=='month' else s.groupby(keys[2:])[C].sum()
            est.append(dict(comparator=drug,event=pt,from_month=start,through_month=end,
                            strata='reporter' if mode=='single' else 'reporter_by_'+mode,**mh(v)))
        if pt=='NAUSEA':
            for start,end in [(4,6),(7,9)]+[(i,i) for i in range(4,10)]:
                s=g[g.month.between(start,end)].groupby('reporter_category')[C].sum()
                for arm,vals in [('orforglipron',s.a+s.b),(drug,s.c+s.d)]:
                    for cat,n in vals.items():
                        rep.append(dict(comparator=drug,arm=arm,from_month=start,through_month=end,
                                        reporter=cat,n=n,N=vals.sum(),pct=100*n/vals.sum()))
    return pd.DataFrame(est),t,pd.DataFrame(rep)

def forms():
    res=[]
    for base,ref in [('main_strata','main_reference'),('STRATA_COUNTS_STAGE5','TABLE_S5_02_TARGETED_SENSITIVITY')]:
        v,x=read(base),read(ref)
        if base=='main_strata':
            for z in [v,x]:
                z['analysis_id']=z.population.map({'original_spontaneous_ps':'ALL','weight_management':'WM'})
                z['event']=z.pt
            x['comparator']=x.comparison
        for _,row in x.iterrows():
            name,drug,pt=row.analysis_id,row.comparator,row.event
            sub=v[(v.analysis_id==name)&(v.comparison==drug)&(v.event==pt)]
            assert len(sub)==8 and not sub.duplicated(['reporter_category','first_receipt_quarter']).any()
            for time in ('full','Q2','Q3'):
                s=sub if time=='full' else sub[sub.first_receipt_quarter==time]
                for reporters in ('all','consumer_and_hcp'):
                    b=s if reporters=='all' else s[s.reporter_category.isin(['consumer','known_hcp'])]
                    val=mh(b)
                    if time=='full' and reporters=='all':check(' '.join([name,drug,pt]),val,row)
                    res.append(dict(analysis=name,comparator=drug,event=pt,time=time,reporters=reporters,**val))
    return pd.DataFrame(res)

def composition():
    counts={(t.arm,t.pt):(t.reports_with_pt,t.denominator) for t in read('pt_counts').itertuples()}
    zero={(t.comparison,t.arm):(t.n,t.denominator) for t in read('cooccurrence').itertuples() if t.number_of_distinct_gi_pts==0}
    gi=('NAUSEA','CONSTIPATION','VOMITING','DIARRHOEA')
    rows=[]
    def crude(name,drug,pt,a,b,c,d):
        assert min(a,b,c,d)>0
        r=a*d/(b*c)
        spread=np.exp(Z*np.sqrt(sum(1/j for j in (a,b,c,d))))
        rows.append(dict(contrast=name,comparator=drug,event=pt,a=a,b=b,c=c,d=d,crude_ror=r,ci_low=r/spread,ci_high=r*spread))
    for drug in ('semaglutide','tirzepatide'):
        z,n=zero[drug,'target']
        w,m=zero[drug,'comparator']
        crude('any_of_four_vs_none',drug,'ANY_FOUR',n-z,z,m-w,w)
        for pt in gi:
            a,na=counts['target_'+drug,pt]
            c,nc=counts[drug,pt]
            assert (na,nc)==(n,m)
            crude('original_crude',drug,pt,a,n-a,c,m-c)
            crude('term_vs_none_of_four',drug,pt,a,z,c,w)
            crude('term_among_any_of_four',drug,pt,a,n-z-a,c,m-w-c)
    for pt in gi+('DEHYDRATION','ACUTE KIDNEY INJURY'):
        a,n=counts['target_background',pt]
        assert n==3047
        for ref in ('background','common_background'):
            c,m=counts[ref,pt]
            assert m==(579742 if ref=='background' else 514309)
            crude('background_change_fixed_target',ref,pt,a,n-a,c,m-c)
    return pd.DataFrame(rows)
if __name__=='__main__':
    t,r,c=periods()
    f=forms()
    d=composition()
    assert len(checks)==96 and len(t)==44 and len(f)==432 and len(d)==38
    out.mkdir(parents=True,exist_ok=False)
    for k,x in [('time',t),('monthly_cells',r),('reporter_mix',c),('cohorts',f),('composition_diagnostics',d),('replication_checks',pd.DataFrame(checks))]:
        x.to_csv(out/(k+'.tsv'),sep='\t',index=False,na_rep='NA',float_format='%.13g')
    print('Reproduced',len(checks),'reference estimates and intervals. Max absolute discrepancy',max(x['max_abs_error'] for x in checks))
