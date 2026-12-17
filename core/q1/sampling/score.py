"""Water outcomes enter only here, after the electrical profile has been sealed."""
from pathlib import Path
from collections import Counter
import json,csv,itertools,hashlib,datetime as dt
import numpy as np
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
P=HERE/'electrical'
OUT=HERE/'water_score'
def check(t,m):
    if not t:raise ValueError(m)
def rows(path):
    with path.open('r',encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def write(n,items):
    OUT.mkdir(parents=True,exist_ok=True)
    with (OUT/(n+'.csv')).open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(items[0]),lineterminator='\n');w.writeheader();w.writerows(items)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def load():
    a=json.loads((P/'lock.json').read_text())
    for k,h in a['files'].items():check(sha(P/k)==h,'unlocked scores '+k)
    for k,h in a['protocol'].items():check(sha(ROOT/'protocols'/k)==h,'record '+k)
    check(a['script']==sha(HERE/'rank.py'),'unsealed script')
    ar=rows(P/'geometry.csv')
    ports=[r['channel'] for r in ar];depth=np.array([float(r['depth_m']) for r in ar])
    vert=np.array([float(r['vertical']) for r in ar])
    X={}
    for r in rows(P/'dates.csv'):
        t=dt.date.fromisoformat(r['date'])
        X.setdefault(t,{})[r['model']]=np.array([float(r[v]) for v in ports])
    check(len(X)==15 and all(len(val)==7 for val in X.values()),'date coverage')
    return X,ports,depth,vert
def water(ports):
    d={}
    for r in rows(ROOT/'external_na/derived/water.csv'):
        t=dt.datetime.fromisoformat(r['nominal_datetime']).date()
        v=np.array([float(r[c]) if r[c] else np.nan for c in ports])
        if np.isfinite(v).any():d.setdefault(t,[]).append(v)
    return {t:np.array(a) for t,a in d.items()}
def candidates(score,k,precision=8):
    s=np.asarray(score,dtype=float)
    if precision is not None:s=s.round(precision)
    check(np.isfinite(s).all(),'nonfinite rank')
    b=np.sort(s)[-k]
    mandatory=np.flatnonzero(s>b);pool=np.flatnonzero(s==b)
    return sorted(tuple(sorted((*mandatory,*extra))) for extra in itertools.combinations(pool,k-len(mandatory)))
def perf(sets,y):
    v=y[np.array(sets)].max(axis=1)
    regret=y.max()-v
    check(regret.min()>=-1.e-9,'negative regret')
    return float(v.mean()),float(regret.mean()),float((regret<=1.e-9).mean()),float(v.min()),float(v.max())
def score():
    X,ports,z,h=load()
    q=water(ports)
    pre=np.concatenate([d for t,d in q.items() if dt.date(2002,7,11)<=t<=dt.date(2002,7,15)])
    J16=dt.date(2002,7,16)
    cases=['primary','signed','means','same_day','omit_day0','min3','budget1','budget4']
    out=[];breakdown=[];gaps=[];full=[];winner=[];mask=[];control=[]
    for variant in cases:
        k={'budget1':1,'budget4':4}.get(variant,2)
        fun=np.nanmean if variant=='means' else np.nanmedian
        ref=fun(pre,axis=0)
        metric={d:fun(a,axis=0)-ref for d,a in q.items() if np.isfinite(a).any(axis=0).all()}
        counts={d:np.isfinite(a).sum(axis=0) for d,a in q.items()}
        unif=candidates(np.zeros_like(h),k)
        calc=[];daily=[]
        for t,x in X.items():
            t1=t+dt.timedelta(days=int(variant!='same_day'))
            cnt=int(min(counts[t1])) if t1 in counts else 0
            use=(t1 in metric and t in metric and cnt>=(3 if variant=='min3' else 1)
                 and (t!=J16 or variant!='omit_day0'))
            mask.append(dict(variant=variant,decision=t,target=t1,n_min=cnt,eligible=int(use)))
            if not use:continue
            y=metric[t1].copy()
            if variant!='signed':y=np.maximum(y,0)
            scores={**x,'uniform':np.zeros_like(z),'shallow':-z,'centre':-np.abs(z-14.60),
                    'persistence':metric[t],'up':h,'down':-h}
            info=dict(variant=variant,k=k,decision=t,target=t1,day=(t-J16).days,
                      n_min=cnt,oracle=float(y.max()),positive=int(y.max()>0))
            records={}
            for m,v in scores.items():
                f=candidates(v,k)
                util,reg,hit,worst,best=perf(f,y)
                # Store port IDs, not water records, in this private intermediate.
                records[m]=dict(**info,model=m,n_sets=len(f),utility=util,regret=reg,equal_best=hit,
                                worst=worst,best=best)
                if variant=='primary' and m!='uniform':
                    control.append(dict(decision=t,model=m,n_sets=len(f),ports=';'.join('+'.join(ports[i] for i in a) for a in f)))
            order=['up','down','uniform']
            best=min(order,key=lambda j:records[j]['regret'])
            records['ideal_order']=dict(records[best],model='ideal_order')
            for m in ('B','K','F'):
                match=[r for r in order if candidates(x[m],k)==candidates(scores[r],k)]
                gaps.append(dict(**info,model=m,rounded_orders='|'.join(match),envelope=best,
                      order_floor=records[best]['regret'],choice_gap=records[m]['regret']-records[best]['regret'],
                      total=records[m]['regret']))
                check(len(match)==1 and records[m]['regret']>=records[best]['regret']-1e-9,'rounding changes the envelope')
            for j in ('up','down'):
                f=candidates(scores[j],k,None)
                util,reg,hit,lo,hi=perf(f,y)
                records[j+'_exact']=dict(**info,model=j+'_exact',n_sets=len(f),utility=util,regret=reg,equal_best=hit,worst=lo,best=hi)
            records['ideal_exact']=dict(min([records[r] for r in ('up_exact','down_exact','uniform')],key=lambda r:r['regret']),model='ideal_exact')
            daily.extend(records.values())
            calc.append(y)
        mat=np.array(calc)
        U=mat[:,np.asarray(unif)].max(2)
        choice=np.flatnonzero(U.mean(0)>=U.mean(0).max()-1e-10)
        for j in choice:
            winner.append(dict(variant=variant,k=k,ports='+'.join(ports[i] for i in unif[j]),
                     n_tied=len(choice),utility=float(U[:,j].mean()),regret=float(np.mean(mat.max(1)-U[:,j]))))
        check(len(mat)==len({r['decision'] for r in daily}),'alignment')
        base_rows=[r for r in daily if r['model']=='K']
        for i,row in enumerate(base_rows):
            util,reg,hit,lo,hi=perf([unif[j] for j in choice],mat[i])
            daily.append(dict(row,model='best_fixed',n_sets=len(choice),utility=util,regret=reg,equal_best=hit,worst=lo,best=hi))
        out.extend(daily)
        for m in sorted(set(r['model'] for r in daily)):
            rr=[r for r in daily if r['model']==m]
            check(len(rr)==len(mat),'incomplete record')
            agg={k:float(np.mean([r[k] for r in rr])) for k in ('oracle','utility','regret','equal_best','worst','best')}
            check(abs(agg['oracle']-agg['utility']-agg['regret'])<1e-8,'inconsistent scores')
            full.append(dict(variant=variant,k=k,model=m,dates=len(rr),positive_dates=sum(r['positive'] for r in rr),**agg))
        for m in ('B','K','F'):
            zz=[r for r in gaps if r['model']==m and r['variant']==variant]
            breakdown.append(dict(variant=variant,k=k,model=m,n_dates=len(zz),
                   **{c:float(np.mean([r[c] for r in zz])) for c in ('order_floor','choice_gap','total')},
                   **{j:sum(r['rounded_orders']==j for r in zz) for j in ('up','down','uniform')}))
    for n,data in [('actions',control),('daily',out),('summary',full),('order_days',gaps),('decomposition',breakdown),
                   ('eligibility',mask),('fixed',winner)]:write(n,data)
    verify=dict(electrical=sha(P/'lock.json'),water=sha(ROOT/'external_na/derived/water.csv'),n_rows=len(out),
                n_primary=sum(r['variant']=='primary' and r['model']=='K' for r in out),
                min_n=min(r['n_min'] for r in mask if r['variant']=='primary'),
                max_decomposition_error=max(abs(r['order_floor']+r['choice_gap']-r['total']) for r in gaps),
                cases=cases)
    (OUT/'checks.json').write_text(json.dumps(verify,indent=2)+'\n',encoding='utf8')
    print(verify)
    for r in full:
        if r['variant']=='primary':print(r['model'],r['dates'],round(r['regret'],3),round(r['utility'],3),round(r['equal_best'],3))
if __name__=='__main__':score()
