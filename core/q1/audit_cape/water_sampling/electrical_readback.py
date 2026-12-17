"""Join the locked, date-only electrical priority table to original water controls.
Reads only lock.json, geometry.csv, and dates.csv from the electrical experiment.
No training output, fitted coefficient file, or production water score is used.
"""
from pathlib import Path
from datetime import date
from fractions import Fraction as F
from statistics import mean
from collections import Counter,defaultdict
from argparse import ArgumentParser
from hashlib import sha256
from math import comb,isfinite
import csv,json
from source import P,BOOK,PROT,sha,extract,DECISIONS,START
from orders import N,complete,static,z_integrals,evals,stringify,order_histogram
from water_control import SCHEMES,calendar,summarize,write,Z8,ZEX
LOCK='0721d1f71b69218e301a73a96e169d6b42a7be3c835a77c36c4ce26b8ce9259f'
E=P.parents[1]/'sampling'/'electrical'
LOW={'B','F','K'}
def read(p):
    with p.open(encoding='utf-8',newline='') as f:return list(csv.DictReader(f))
def verify(path,depths,names):
    p=path/'lock.json'
    assert sha(p)==LOCK
    lock=json.loads(p.read_text(encoding='utf8'))
    for fn in ('dates.csv','geometry.csv'):assert sha(path/fn)==lock['files'][fn]
    for fn,v in lock['protocol'].items():assert sha(PROT/fn)==v
    geo=read(path/'geometry.csv');meta=['mls_'+v for v in names]
    assert len(geo)==N and meta==[r['channel'] for r in geo]
    cells=z_integrals()
    z=[cells[int((h-6)//4)]['z'] for h in depths]
    for j,row in enumerate(geo):
        assert F(row['depth_m'])==depths[j] and int(row['layer'])==(depths[j]-6)//4
        assert abs(float(row['vertical'])-z[j])<1e-12
    dates=read(path/'dates.csv');bank=defaultdict(dict);modes=defaultdict(dict);survey_counts=defaultdict(set);residuals=[]
    profile=lambda seq:tuple(tuple(sorted(j for j,x in enumerate(seq) if x==u)) for u in sorted(set(seq),reverse=True))
    def match(v,rounded):
        cv=lambda x:round(x,8) if rounded else x
        q=profile([cv(x) for x in v]);candidates={'z_plus':z,'z_minus':[-x for x in z],'uniform':[0]*N}
        return next((k for k,a in candidates.items() if profile([cv(x) for x in a])==q),'other')
    for row in dates:
        t=date.fromisoformat(row['date']);m=row['model']
        assert t in DECISIONS and (t-START).days==int(row['day']) and t not in bank[m]
        y=tuple(float(row[c]) for c in meta)
        assert all(isfinite(x) for x in y)
        for j in range(N):
            for i in range(j):
                if z[i]==z[j]:assert y[i]==y[j]
        bank[m][t]=y;survey_counts[t].add(int(row['n_surveys']))
        mode=match(y,True);native=match(y,False)
        intercept=y[-1];amp=y[5]-y[-1]
        exact='z_plus' if amp>0 else 'z_minus' if amp<0 else 'uniform'
        drift=max(abs(r-(intercept+amp*a)) for r,a in zip(y,z))
        if m in LOW:
            assert drift<1e-11 and mode==exact
            residuals.append(drift)
        modes[m][t]=(mode,native,exact if m in LOW else 'not_applicable',drift)
    assert set(bank)==LOW|{'background','informed','matched','smooth'}
    assert all(set(v)==set(DECISIONS) for v in bank.values()) and len(dates)==105
    assert all(len(c)==1 for c in survey_counts.values()) and sum(next(iter(v)) for v in survey_counts.values())==30
    return bank,modes,max(residuals)
def combinatorial_check(priority,k,target):
    """Exact outcome expectation via CDF: count completions below each threshold."""
    y=tuple(round(v,8) for v in priority);cut=sorted(y)[-k]
    required=[j for j,v in enumerate(y) if v>cut]
    pool=[j for j,v in enumerate(y) if v==cut];r=k-len(required);den=comb(len(pool),r)
    prev=0;u=F(0);hit=None
    for x in sorted(set(target)):
        c=0 if any(target[j]>x for j in required) else comb(sum(target[j]<=x for j in pool),r)
        u+=x*F(c-prev,den);hit=F(c-prev,den);prev=c
    assert prev==den
    return u,hit
def run(folder,book,dest):
    assert sha(folder/'lock.json')==LOCK
    ds,nm,rows,counts=extract(book)
    bank,modes,residual=verify(folder,ds,nm)
    detail=[];summary=[];rates=[];hist=[];selections={}
    for m,r in sorted(bank.items()):
        for d,priority in sorted(r.items()):
            kind,native,ideal,err=modes[m][d]
            for k in (1,2,4):
                classes=static(ds,k)
                a=complete(priority,k);b=complete(priority,k,False)
                names=tuple(n for n in Z8 if classes[n]==a)
                if m in LOW:
                    assert names==(kind,)
                    precise=classes[ideal+'_exact'] if ideal!='uniform' else classes['uniform']
                    assert b==precise
                selections[m,d,k]=a,b
                hist.append(dict(model=m,date=d,budget=k,rounded_order=kind,native_order=native,implied_order=ideal,
                          affine_max_residual=err,rounded_cut_class='+'.join(names) or 'other',same_actions=a==b,
                          rounded_count=len(a),native_count=len(b),rounded_sets=stringify(a),native_sets=stringify(b)))
    for v in SCHEMES:
        days,_,_=calendar(rows,v)
        options=static(ds,v.k)
        for model,entries in sorted(bank.items()):
            out=[];order_times=Counter()
            for dt,day in days.items():
                p=entries[dt];y=day['y'];mx=day['best'];dist=day['distribution']
                q,qn=selections[model,dt,v.k]
                scores=evals(dist,q);unrounded=evals(dist,qn)
                assert (scores['utility'],scores['hit'])==combinatorial_check(p,v.k,y)
                ceiling=max(evals(dist,options[r])['utility'] for r in Z8)
                exact_max=max(evals(dist,options[r])['utility'] for r in ZEX)
                cost=ceiling-scores['utility'];raw_cost=exact_max-unrounded['utility']
                if model in LOW:
                    assert cost>=0 and raw_cost>=0
                    assert mx-ceiling+cost==scores['regret']
                    assert mx-exact_max+raw_cost==unrounded['regret']
                mode,native,ideal,err=modes[model][dt];order_times[mode]+=1
                rec=dict(variant=v.label,model=model,date=dt,day=(dt-START).days,target=day['target'],budget=v.k,best=mx,
                         n_top=day['n_top'],**scores,order=mode,ceiling=ceiling,structural_gap=mx-ceiling,
                         ceiling_minus_utility=cost,native_utility=unrounded['utility'],native_regret=unrounded['regret'],
                         exact_ceiling=exact_max,exact_structural_gap=mx-exact_max,native_gap=raw_cost,
                         different_actions=q!=qn,different_utility=scores['utility']!=unrounded['utility'])
                detail.append(rec);out.append(rec)
            a=summarize(v,out)
            a.update(model=model,n_plus=order_times['z_plus'],n_minus=order_times['z_minus'],
                     n_uniform=order_times['uniform'],n_other=order_times['other'],
                     n_changed_sets=sum(s['different_actions'] for s in out),n_changed_utility=sum(s['different_utility'] for s in out))
            for k in ('ceiling','structural_gap','ceiling_minus_utility','native_utility','native_regret',
                      'exact_ceiling','exact_structural_gap','native_gap'):
                a[k]=mean(s[k] for s in out)
            summary.append(a)
    dest.mkdir(exist_ok=True,parents=True)
    for name,items in [('electrical_dates',detail),('electrical_summary',summary),('order_sets',hist)]:write(dest/(name+'.csv'),items)
    report=dict(lock=LOCK,raw_water=sha(book),date_priorities=sha(folder/'dates.csv'),geometry=sha(folder/'geometry.csv'),
                implementation=sha(Path(__file__)),counts=dict(models=len(bank),dates=len(DECISIONS),designs=len(SCHEMES),
                signed_orders_examined=sum(len(bank[m]) for m in LOW),date_evaluations=len(detail),
                distinct_date_sets=len(hist)),max_affine_error=residual,all_low_sets_agree=True,all_utility_CDF_checks=True,
                numerical_precisions=dict(main='8 decimal places',native='no rounding, as read from frozen CSV'),
                hashes={n:sha(dest/n) for n in ['electrical_dates.csv','electrical_summary.csv','order_sets.csv']})
    (dest/'electrical_check.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf8')
    print(json.dumps(report,indent=2))
if __name__=='__main__':
    x=ArgumentParser(description=__doc__);x.add_argument('--locked',type=Path,default=E);x.add_argument('--workbook',type=Path,default=BOOK)
    x.add_argument('--output',type=Path,default=P/'results');a=x.parse_args();run(a.locked,a.workbook,a.output)
