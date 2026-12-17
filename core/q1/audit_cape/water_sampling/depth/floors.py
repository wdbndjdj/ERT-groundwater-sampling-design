"""Evaluate the frozen action families on original water observations; no fit or tuning."""
from pathlib import Path
from fractions import Fraction as F
from statistics import mean
from collections import Counter
from itertools import product
from datetime import timedelta
from hashlib import sha256
import sys,json,csv
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parent))
from source import BOOK,BASE,DECISIONS,START,sha,extract
LOCK='51988c0e375c0f298be40c7aa2bbc6bf57703a0eff0106949cb77b139a64ac50'
def locked():
    assert sha(P/'geometry_lock.json')==LOCK
    metadata=json.loads((P/'geometry_lock.json').read_text())
    assert metadata['all_hulls_equal']
    for n,h in metadata['files'].items():assert sha(P/n)==h,n
    return json.loads((P/'frozen_actions.json').read_text())
def med(x):
    x=sorted(x);n=len(x);assert n
    return (x[(n-1)//2]+x[n//2])/2
def raw_targets(g):
    depths,labels,rows,counts=extract(BOOK)
    assert tuple(100*d for d in depths)==tuple(g['depth_cm'])
    ref=[med(v for d in BASE for v in rows.get((d,j),[])) for j in range(13)]
    return {t:tuple(med(rows[t+timedelta(days=1),j])-ref[j] for j in range(13)) for t in DECISIONS}
def expected(y,f):
    maxima=[max(y[i-1] for i in q) for q in f]
    m=sum(maxima,F(0))/len(maxima)
    return m,F(maxima.count(max(y)),len(maxima))
def write(n,rows):
    with (P/n).open('w',encoding='utf8',newline='') as h:
        w=csv.DictWriter(h,fieldnames=rows[0].keys(),lineterminator='\n');w.writeheader()
        for r in rows:w.writerow({k:float(v) if isinstance(v,F) else v for k,v in r.items()})
def run():
    g=locked();bank=raw_targets(g);families=g['families'];detail=[];summaries=[];choices=[]
    for k,clip in product((1,2,4),(True,False)):
        groups=g['classes'][str(k)]
        assert set(groups['single'])<=set(groups['split']) and set(groups['exact'])<=set(groups['split'])
        for d,signed in bank.items():
            vals=tuple(max(v,F(0)) for v in signed) if clip else signed
            best=max(vals);n_top=vals.count(best)
            ids=dict(k=k,clip=clip,date=d,day=(d-START).days,target=d+timedelta(days=1))
            u={j:expected(vals,families[j]) for j in groups['split']}
            for j,(util,hit) in u.items():
                choices.append(dict(**ids,id=j,utility=util,regret=best-util,hit=hit,subsets=len(families[j])))
            row=dict(**ids,best=best,n_top=n_top)
            for scope in ('single','exact','split'):
                peak=max(u[j][0] for j in groups[scope])
                winners=sorted(j for j in groups[scope] if u[j][0]==peak)
                row[scope+'_ceiling']=peak;row[scope+'_floor']=best-peak
                row[scope+'_n_optima']=len(winners);row[scope+'_optima']=';'.join(winners)
                assert peak<=best
            row['reduction']=row['single_floor']-row['split_floor']
            row['reduction_exact']=row['exact_floor']-row['split_floor']
            assert min(row['reduction'],row['reduction_exact'])>=0
            detail.append(row)
        sub=[r for r in detail if r['k']==k and r['clip']==clip]
        assert len(sub)==15
        stats=dict(k=k,clip=clip,n_dates=len(sub),mean_best=mean(r['best'] for r in sub))
        for scope in ('single','exact','split'):
            stats[scope+'_ceiling']=mean(r[scope+'_ceiling'] for r in sub)
            stats[scope+'_floor']=mean(r[scope+'_floor'] for r in sub)
            stats[scope+'_perfect_dates']=sum(r[scope+'_floor']==0 for r in sub)
            stats[scope+'_tied_orders']=sum(r[scope+'_n_optima']>1 for r in sub)
            assert stats[scope+'_ceiling']+stats[scope+'_floor']==stats['mean_best']
        stats.update(reduction=mean(r['reduction'] for r in sub),improved_dates=sum(r['reduction']>0 for r in sub),
                     reduction_exact=mean(r['reduction_exact'] for r in sub),improved_exact=sum(r['reduction_exact']>0 for r in sub))
        summaries.append(stats)
    # Check the previously frozen 08 summaries only after evaluating all 09 families.
    old=P.parent/'results'/'structural_dates.csv'
    assert sha(old)==json.loads((old.parent/'checked.json').read_text())['hashes'][old.name]
    with old.open(encoding='utf-8',newline='') as fh:prior=list(csv.DictReader(fh))
    ids={(1,True):'one',(2,True):'main',(4,True):'four',(2,False):'signed'}
    checked=[]
    for row in detail:
        v=ids.get((row['k'],row['clip']))
        if not v:continue
        for label,scope in [('rounded','single'),('exact','exact')]:
            a,=[x for x in prior if x['basis']==label and x['variant']==v and x['date']==row['date'].isoformat()]
            checked.append(abs(float(a['irreducible'])-float(row[scope+'_floor'])))
    assert len(checked)==120 and max(checked)<1e-10
    tables=dict(theoretical_dates=detail,theoretical_summary=summaries,policy_dates=choices)
    for n,items in tables.items():write(n+'.csv',items)
    audit=dict(geometry_commit=LOCK,water=sha(BOOK),implementation=sha(Path(__file__)),reader=sha(P.parent/'source.py'),
               n_08_matches=len(checked),max_error=max(checked),n_dates=len(detail),n_policies=len(choices),
               hashes={n+'.csv':sha(P/(n+'.csv')) for n in tables})
    (P/'floor_lock.json').write_text(json.dumps(audit,indent=2)+'\n',encoding='utf8')
    print('Floor SHA256:',sha(P/'floor_lock.json'))
    print((P/'theoretical_summary.csv').read_text())
if __name__=='__main__':run()
