"""revised main-figure checks. Python 3 standard library.
Run python3 src/verify_main.py --out check_main
Input is ../data relative to this script unless --data is specified.
The 92 main rows include the Fig. 3c. S49_RR is a separate file.
Fig. 3 uses supplied stratified estimates. It is not re-estimated from marginal totals.
"""
from pathlib import Path
from math import exp, sqrt, log2, isclose
from collections import Counter
from hashlib import sha256
import argparse
import csv
import io

# The checks concern the frozen revised export only. Normalize newlines for macOS/Windows.
EXPECTED = {
    'Fig1_data':'baf30b00a4a716e15e8d826164290b903952095b23289b0d01fbbd649a1ed821',
    'Fig2_data':'9d02258b719a30a0641326f55b3d77897c3c9951409dcc959f52ae980540540b',
    'Fig3_data':'7e5c28b49c809340db5172daf175a355838098adb06f9dc8a13c54f6a43bb957',
    'Fig4_data':'73407f1d87988299ff44165bf56881098bbf77997636ae981e40f8510ffde499',
    'Joint_estimates':'c036ee6684bc6045015a5b2c7f44466be27444e0cc13e1c0e77d0c8348897c6c',
    'S49_RR':'1050da1b87204b258a23f2b9df49c4ed522e7e55871103a05760285ad883079c'
}
Z = 1.959963984540054
FIELDS = ('panel source_sheet sheet_row group comparator setting outcome unit '
          'n N comparator_n comparator_N shared_N shared_comparator_N '
          'measure estimate ci_low ci_high percent log2_ror display note').split()

def require(expr, what):
    if not expr:
        raise ValueError(what)

def read(directory, name):
    raw = (directory/(name+'.tsv')).read_bytes().replace(b'\r\n',b'\n')
    require(sha256(raw).hexdigest() == EXPECTED[name], name+' differs from frozen export')
    src = io.StringIO(raw.decode('utf-8'), newline='')
    if name=='S49_RR':
        return list(csv.reader(src,delimiter='\t'))[1:17]
    return list(csv.DictReader(src,delimiter='\t'))

def values(record, fields):
    return [int(record[x]) for x in fields.split()]

def check_effect(rr, low, high, ratio, se, tol, label):
    h = exp(Z*se)
    require(all(isclose(float(x), y, rel_tol=tol)
                for x,y in zip([rr,low,high],[ratio,ratio/h,ratio*h])), label)

def entry(panel, sheet, row, **kw):
    if 'estimate' in kw:
        e,l,h = [float(kw[k]) for k in ['estimate','ci_low','ci_high']]
        require(0 < l <= e <= h, f'{sheet} row {row} has invalid interval')
        if 'display' not in kw:
            precision = 4 if l < 1 and round(l,3)==1 else 3
            kw['display']=(f'{e:.3f} ({l:.{precision}f}–{h:.{precision}f})' if panel.startswith('4')
                           else f'{e:.2f} ({l:.2f}–{h:.2f})')
    return dict(panel=panel,source_sheet=sheet,sheet_row=row,**kw)

def reports(rows):
    selection = ['demo_rows','latest_caseids','after_deletion','eligible_initial_window',
                 'spontaneous_reports','target_ps_spont','background_spont']
    order = {name:rank for rank,name in enumerate(selection)}
    drugs = dict(orforglipron=3047,semaglutide=23257,tirzepatide=36798)
    result, counts, sums = [], {}, Counter()
    for i,r in enumerate(rows,2):
        k=r['panel']
        n=int(r['n'])
        if k=='selection':
            key=r['variable']
            counts[key]=n
            result.append(entry('1a','Fig1_data',i,setting=key,n=n,display=f'{n:,}',
                                unit='DEMO rows' if key=='demo_rows' else 'reports',
                                note=r['definition']))
        else:
            panel={'reporter_composition':'1b','monthly_receipt':'1c'}[k]
            name=r['group']
            N=drugs[name]
            sums[panel,name]+=n
            require(N==int(r['denominator']) and
                    isclose(float(r['percent']),100*n/N,abs_tol=1e-7),f'Fig1 row {i}')
            result.append(entry(panel,'Fig1_data',i,group=name,setting=k,
                                outcome=r['category'],n=n,N=N,unit='reports',percent=r['percent'],
                                display=f'{n:,}/{N:,} ({100*n/N:.1f}%)'))
    require([counts[k] for k in selection]==[843863,810346,809442,713466,582797,3047,579742],
            'Selection counts')
    require(all(sums[p,drug]==N for p in ['1b','1c'] for drug,N in drugs.items()),'Denominators')
    # The last two groups are not an exhaustive partition.
    return sorted(result,key=lambda r:(r['panel'],order.get(r['setting'],0)))

def background(rows):
    result=[]
    for i,r in enumerate(rows,2):
        a,b,c,d=values(r,'a b c d')
        main=r['panel']=='main_forest'
        group='orforglipron' if main else r['drug']
        N=3047 if main else {'orforglipron':3040,'semaglutide':22997,'tirzepatide':36591}[group]
        require(a+b==N and c+d==(579742 if main else 514309),f'Fig2 denominators row {i}')
        ratio=a*d/(b*c)
        check_effect(r['ror'],r['ci_low'],r['ci_high'],ratio,
                     sqrt(1/a+1/b+1/c+1/d),5e-6 if main else 1e-12,f'Fig2 row {i}')
        if not main:
            require(isclose(log2(ratio),float(r['log2_ror']),rel_tol=1e-12),f'Heatmap row {i}')
        row=entry('2a' if main else '2b','Fig2_data',i,group=group,
                  comparator='target-free' if main else 'study-drug-free',setting=r['panel'],
                  outcome=r['pt'].capitalize(),unit='reports',n=a,N=N,comparator_n=c,
                  comparator_N=c+d,measure='ROR',estimate=r['ror'],ci_low=r['ci_low'],
                  ci_high=r['ci_high'],log2_ror=r['log2_ror'])
        if not main:
            row.update(display=f'{a:,}',note='Cell text = n. Colour = log2(ROR), upper cap 4.')
        elif a<3:
            row.update(note='Sparse. Mark with a diamond.')
        result.append(row)
    order=['Nausea','Constipation','Vomiting','Diarrhoea','Dehydration','Acute kidney injury']
    return sorted(result,key=lambda r:(r['panel'],order.index(r['outcome'])))

def active(rows,joint):
    us=['US_WM_SEMA','US_WM_ORAL','US_WM_INJECTABLE']
    base=['All indications','Weight management','Weight management + sex','Expanded indications']
    order=base+us
    result=[]
    require(len(joint)==48,'Joint input length')
    for supplemental,source in [(False,rows),(True,joint)]:
        for i,r in enumerate(source,2):
            if supplemental:
                k,event=r['analysis_id'],r['event']
                if k not in us or event not in ('NAUSEA','CONSTIPATION'):
                    continue
                drug,panel,sheet='semaglutide','3c','Joint_estimates'
                require(values(r,'selected_target_n both_arm_target_n')==[2311,2311] and
                        tuple(values(r,'selected_comparator_n both_arm_comparator_n'))==
                        [(6733,6729),(1337,1335),(5327,5325)][us.index(k)],f'US counts row {i}')
            else:
                k,event=r['display_setting'],r['pt']
                drug,sheet=r['comparison'],'Fig3_data'
                panel={'semaglutide':'3a','tirzepatide':'3b'}[drug]
            for arm in ['target','comparator']:
                require(0<int(r['event_informative_'+arm+'_n'])<=int(r['both_arm_'+arm+'_n'])
                        <=int(r['selected_'+arm+'_n']),f'Support {panel} row {i}')
            result.append(entry(panel,sheet,i,group='orforglipron',comparator=drug,
                                setting=k,outcome=event.capitalize(),unit='reports',
                                n=r['selected_target_events'],N=r['selected_target_n'],
                                comparator_n=r['selected_comparator_events'],
                                comparator_N=r['selected_comparator_n'],shared_N=r['both_arm_target_n'],
                                shared_comparator_N=r['both_arm_comparator_n'],measure='MH ROR',
                                estimate=r['ror_mh'],ci_low=r['ci_low'],ci_high=r['ci_high'],
                                note='Selected counts. Stratified estimates from source table.'))
    require(len(set((r['panel'],r['setting'],r['outcome']) for r in result))==22,
            'Fig3 duplicates')
    return sorted(result,key=lambda r:(r['panel'],order.index(r['setting']),r['outcome']!='Nausea'))

def trial_effect(nums,stats,tol,label):
    a,n,b,m=nums
    require(0<a<=n and 0<b<=m,label)
    check_effect(*stats,(a/n)/(b/m),sqrt(1/a-1/n+1/b-1/m),tol,label)

def trial(rows,sens):
    main,extra,published,checks=[],[],{},{}
    arms={'12 vs 7':(424,426),'36 vs 14':(423,425)}
    for i,r in enumerate(rows,2):
        symptom=r['plot_panel']=='lancet_teae_symptoms'
        keys='a_treatment n_treatment a_comparator n_comparator' if symptom else (
             'affected_treatment at_risk_treatment affected_comparator at_risk_comparator')
        nums=values(r,keys)
        a,n,b,m=nums
        pair=' vs '.join((r[drug+('_group' if symptom else '')].split()[0]
                          for drug in ['treatment','comparator']))
        require(arms[pair]==(n,m),f'Fig4 row {i} dose pair')
        event=r['pt'] if symptom else r['display_endpoint']
        stats=[r[k] for k in ['rr','rr_ci_low','rr_ci_high']]
        trial_effect(nums,stats,1e-7,f'Fig4 row {i}')
        if symptom:
            published[event,pair]=nums
        main.append(entry('4a' if symptom else '4b','Fig4_data',i,group='orforglipron',
                          comparator='oral semaglutide',setting=pair+' mg',outcome=event,
                          unit='participants',n=a,N=n,comparator_n=b,comparator_N=m,measure='RR',
                          estimate=stats[0],ci_low=stats[1],ci_high=stats[2],
                          note='Published Table 2 TEAEs' if symptom else 'Treatment discontinuation'))
    for i,r in enumerate(sens,2):
        event,pair,definition=r[:3]
        nums=list(map(int,r[3:7]))
        a,n,b,m=nums
        stats=[r[7],r[9],r[10]]
        trial_effect(nums,stats,1e-12,f'S49_RR row {i}')
        includes=float(stats[1])<=1<=float(stats[2])
        require(includes==(r[11]=='Yes') and arms[pair]==(n,m),f'S49_RR status {i}')
        if definition=='Table 2 TEAE':
            require(published[event,pair]==nums,'Published TEAE counts disagree')
        checks[event,pair,definition]=(includes,nums)
        e,l,h=map(float,stats)
        extra.append(entry('definition check','S49_RR',i,group='orforglipron',
                           comparator='oral semaglutide',setting=pair+' mg',outcome=event,
                           unit='participants',n=a,N=n,comparator_n=b,comparator_N=m,measure='RR',
                           estimate=stats[0],ci_low=stats[1],ci_high=stats[2],
                           display=f'{e:.6f} ({l:.6f}–{h:.6f})',note=definition))
    changed=[]
    differences=0
    for event,pair in published:
        base,num1=checks[event,pair,'Registry nonserious']
        other,num2=checks[event,pair,'Table 2 TEAE']
        differences+=sum(num1[k]!=num2[k] for k in [0,2])
        if base!=other:
            changed.append((event,pair))
    require(len(published)==8 and len(extra)==16 and differences==10
            and changed==[('Nausea','36 vs 14')],'S49_RR reconciliation')
    return main,extra

def run():
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument('--data',type=Path,default=Path(__file__).resolve().parents[1]/'data')
    arg.add_argument('--out',type=Path,default=Path('check_main'))
    args=arg.parse_args()
    src={k:read(args.data,k) for k in EXPECTED}
    main=reports(src['Fig1_data'])+background(src['Fig2_data'])+active(src['Fig3_data'],src['Joint_estimates'])
    study,extra=trial(src['Fig4_data'],src['S49_RR'])
    main.extend(study)
    require(Counter(r['panel'] for r in main)=={'1a':7,'1b':9,'1c':18,'2a':6,'2b':18,
            '3a':8,'3b':8,'3c':6,'4a':8,'4b':4},'Panel sizes')
    args.out.mkdir(exist_ok=True,parents=True)
    jobs=[(args.out/'main_values.tsv',main),(args.out/'definition_check.tsv',extra)]
    for path,_ in jobs:
        if path.exists():
            raise FileExistsError(str(path)+' already exists. Choose a fresh --out directory.')
    for path,rows in jobs:
        with path.open('x',encoding='utf-8',newline='') as f:
            w=csv.DictWriter(f,fieldnames=FIELDS,delimiter='\t',lineterminator='\n')
            w.writeheader()
            w.writerows(rows)
        print(path,len(rows),'rows')
    print('Six source tables verified. Plot from numeric fields, never from display.')
    print('Fig. 3 uses original MH estimates. S49_RR reconciles published TEAEs and registry nonserious events.')

if __name__=='__main__':
    run()
