"""Protocol 13. Sharp marginal-inclusion bounds for the tied two-of-four decision."""
from itertools import combinations
from datetime import date,timedelta
import json,csv
import numpy as np
from scipy.optimize import linprog
from score import HERE,ROOT,check,rows,sha,water,load,candidates
OUT=HERE/'completions'
def save(name,rr):
    with (OUT/name).open('w',encoding='utf8',newline='') as f:
        cw=csv.DictWriter(f,fieldnames=list(rr[0]),lineterminator='\n');cw.writeheader();cw.writerows(rr)
def main():
    plan=ROOT/'protocols/13_completions.md'
    check(sha(plan)==(plan.parent/'13.sha256').read_text().split()[0],'plan mismatch')
    X,names,z,h=load();d=sorted(X)
    A=candidates(X[d[0]]['K'],2)
    check(len(A)==6 and all(A==candidates(X[t]['K'],2) for t in d),'pool changed')
    pool=sorted(set().union(*A))
    check(len(pool)==4 and list(combinations(pool,2))==A,'incomplete K')
    P=np.array([[int(j in a) for a in A] for j in pool],dtype=float)
    I=np.eye(6); H=.5*(I[:3]+I[::-1][:3])
    check(np.all(P@H.T==.5),'pair order')
    q=water(names)
    ref=np.nanmedian(np.vstack([a for t,a in q.items() if date(2002,7,11)<=t<=date(2002,7,15)]),axis=0)
    w=np.array([np.maximum(0,np.nanmedian(q[t+timedelta(days=1)],axis=0)-ref) for t in d])
    check(w.shape==(15,13) and np.isfinite(w).all(),'outcome support')
    L=w.max(1)[:,None]-w[:,np.array(A)].max(2)
    means=L.mean(0)
    tab=rows(HERE/'water_score/frontier_summary.csv')
    def base(m):
        r,=[x for x in tab if x['variant']=='primary' and x['model']==m];return float(r['regret'])
    zloss=base('Z')
    check(abs(means.mean()-base('K'))<1.e-9,'K')
    feature=rows(HERE/'depth/features.csv')
    check([r['port'] for r in feature]==names,'feature order')
    upper,=candidates(np.array([float(x['z1']) for x in feature]),2)
    zs=sorted([r for r in rows(HERE/'water_score/frontier_daily.csv') if r['model']=='Z' and r['variant']=='primary'],key=lambda x:x['date'])
    check(len(zs)==len(d) and all(r['date']==str(t) and abs(float(r['regret'])-v)<1.e-9 for r,t,v in zip(zs,d,L[:,A.index(upper)],strict=True)),'static upper')
    check(abs(zloss-means[A.index(upper)])<1.e-9,'Z')
    OUT.mkdir(exist_ok=True)
    def label(s):
        return '+'.join('%.2f'%z[j] for j in A[s])
    rows0=[]
    for j,x in enumerate(means):
        rows0.append(dict(rule='pair',a=label(j),b='',shortfall=x))
    for j,x in enumerate(H@means):
        rows0.append(dict(rule='complements',a=label(j),b=label(5-j),shortfall=x))
    save('fixed.csv',rows0)
    def bound(L,lo=True):
        g=np.min if lo else np.max
        return g(L@H.T,axis=1).mean(),g(L,axis=1).mean()
    def opt(x,dev,s):
        result=linprog(s*x,A_ub=np.vstack([P,-P]),b_ub=np.r_[np.full(4,.5+dev),np.full(4,dev-.5)],
                       A_eq=np.ones((1,6)),b_eq=np.ones(1),method='highs')
        check(result.success and abs(result.x.sum()-1)<1.e-8 and np.abs(P@result.x-.5).max()<=dev+1.e-8,'LP infeasible')
        return s*result.fun
    out=[];err=[];calls=0
    for name,loss in [('fixed',means[None,:]),('daily',L)]:
        fa,ba=bound(loss);fb,bb=bound(loss,False)
        limits=[0,.05,.10,.20,.25,.40,.50]
        if ba<zloss<fa:limits.append((fa-zloss)/(2*(fa-ba)))
        for dev in sorted(set(limits)):
            lb=(1-2*dev)*fa+2*dev*ba;ub=(1-2*dev)*fb+2*dev*bb
            for i,sgn in enumerate([1,-1]):
                f=lambda x:x.argmin() if sgn==1 else x.argmax()
                direct=[]
                for x in loss:
                    pr=(1-2*dev)*H[f(H@x)]+2*dev*I[f(x)]
                    check(abs(P@pr-.5).max()<=dev+1.e-11,'extremal distribution')
                    v=opt(x,dev,sgn);calls+=1;direct.append(v);err.append(abs(v-pr@x))
                err.append(abs(np.mean(direct)-[lb,ub][i]))
            out.append(dict(rule=name,deviation=dev,lower=lb,upper=ub,uniform=means.mean(),Z=zloss))
    check(max(err)<1.e-8,'linear program')
    save('bounds.csv',out)
    result=dict(protocol=sha(plan),n_dates=len(d),distinct_pairs=len(A),programs=calls,max_error=float(max(err)),
                uniform=means.mean(),upper=zloss,fixed=list(bound(means[None,:])),daily=list(bound(L)))
    (OUT/'checks.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(result))
if __name__=='__main__':main()
