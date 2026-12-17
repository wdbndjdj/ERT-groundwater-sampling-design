"""One common additive shift on all labels touching a physical electrode.

The offset is expressed in units of 100*natural log response; it is not an
estimated contact impedance. This script also checks removal of the electrode.
"""
import os,sys
for _k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[_k]='1'
sys.dont_write_bytecode=True
import json
import numpy as np
from decompose import HERE,EPOCHS,load,write,masks

OUT=HERE/'shared_shift'
EL=5


def rank_knots(c,d):
    """Knots sufficient for the sample median of {abs(t-c_i)} union {d_j}.

    At a crossing of lines u and v the count strictly below cannot exceed
    upper median rank minus one; the count at or below must reach the lower
    median rank. Expand the tie interval at machine precision when filtering.
    """
    n=len(c)+len(d)
    lo=(n+1)//2;hi=n//2+1
    out=[c]
    def keep(t,v):
        eps=1.e-11*(1.+abs(t)+v)
        nbelow=(np.searchsorted(d,v-eps,side='left')+np.searchsorted(c,t+v-eps,side='left')
               -np.searchsorted(c,t-v+eps,side='right'))
        nweak=(np.searchsorted(d,v+eps,side='right')+np.searchsorted(c,t+v+eps,side='right')
               -np.searchsorted(c,t-v-eps,side='left'))
        return t[(nbelow<hi)&(nweak>=lo)]
    i,j=np.triu_indices(len(c),1)
    out.append(keep((c[i]+c[j])/2.,(c[j]-c[i])/2.))
    # For d[j] to occur at a median rank, j must be within that rank minus
    # the number of moving terms (ties retain at least one such occurrence).
    mid=d[max(0,lo-len(c)-1):hi]
    for sign in (-1,1):
        t=c[:,None]+sign*mid
        out.append(keep(t,mid))
    return np.unique(np.concatenate(out))


def curve(y,f,bad):
    c=np.sort(f[bad]-y[bad]);d=np.sort(abs(y[~bad]-f[~bad]))
    if 2*len(c)>=len(y):raise ValueError('Expected minority contamination.')
    knots=rank_knots(c,d)
    # Outside the two extreme knots MAE is linear with equal slopes for
    # every model, and MdAE is constant. Only contrasts are extrapolated.
    edge=1.+np.max(abs(c))+np.max(d)
    knots=np.r_[-edge,knots,edge]
    err=np.column_stack((abs(knots[:,None]-c),np.broadcast_to(d,(len(knots),len(d)))))
    return knots,np.median(err,axis=1),err.mean(axis=1)


def values(model,t):
    """Fold means, handling the two MAE tails explicitly."""
    result=np.zeros((2,len(t)))
    for x,md,ma,frac in model:
        result[0]+=np.interp(t,x,md)
        result[1]+=np.interp(t,x,ma)+frac*np.maximum.reduce([x[0]-t,t-x[-1],np.zeros_like(t)])
    return result/len(model)


def model_curve(folds,j):
    return [(*curve(y,F[:,j],bad),bad.mean()) for y,F,bad in folds]


def minimum(a,b):
    t=np.unique(np.concatenate([v[0] for v in a+b]+[np.array([0.])]))
    diff=values(b,t)-values(a,t)
    ans={}
    for i,stat in enumerate(('mdae','mae')):
        d=diff[i]
        minv=min(d)
        j=np.flatnonzero(d<=minv+1.e-12)
        j=j[np.argmin(abs(t[j]))]
        ans[stat+'_observed']=d[np.searchsorted(t,0.)]
        ans[stat+'_worst']=d[j];ans[stat+'_shift']=t[j]
        ans[stat+'_max']=max(d)
        cross=np.flatnonzero((d[:-1]*d[1:]<0))
        zeros=np.r_[t[d==0],t[cross]-d[cross]*(t[cross+1]-t[cross])/(d[cross+1]-d[cross])]
        ans[stat+'_nearest_zero']=zeros[np.argmin(abs(zeros))] if len(zeros) else ''
    return ans


def scores(folds,j,t=0.):
    return np.mean([(np.median(abs(F[:,j]-y-bad*t)),np.mean(abs(F[:,j]-y-bad*t)))
                   for y,F,bad in folds],axis=0)


def subset(folds):
    out={}
    for name,choose in [('all',lambda b:np.ones_like(b)),('without',lambda b:~b),('only',lambda b:b)]:
        errors=[abs(F[choose(b)]-y[choose(b),None]) for y,F,b in folds]
        out[name+'_mdae']=np.mean([np.median(e,axis=0) for e in errors],axis=0)
        out[name+'_mae']=np.mean([e.mean(axis=0) for e in errors],axis=0)
    return out


def test():
    """Compare interpolated curves to direct evaluation on random and tied inputs."""
    gen=np.random.default_rng(123456)
    maxerr=0.;checked=0
    for n in (3,4,5,7,8,10,20,31,48,101,120,411):
        for m in (1,(n-1)//2):
            bad=np.arange(n)<m
            for tied in (True,False):
                y=gen.normal(size=n);f=gen.normal(size=n)
                if tied:y=np.round(y);f=np.round(f)
                cc=(*curve(y,f,bad),bad.mean())
                t=np.r_[gen.uniform(-8.,8.,size=1001),.5*(cc[0][1:]+cc[0][:-1])]
                a=abs(f-y-bad*t[:,None])
                actual=np.array([np.median(a,axis=1),a.mean(axis=1)])
                maxerr=max(maxerr,np.max(abs(actual-values([cc],t))))
                checked+=len(t)
    assert maxerr<1.e-10
    return dict(interpolation_test_points=checked,interpolation_max_abs_error=float(maxerr))


def collect(ep):
    folds=[];listed=[];common=[]
    for k in range(1,6):
        f=load(f'{ep}_f{k}')
        c=set(f['blocked_ids'])
        common.append(c)
        assert EL in c and EL not in f['active_train_electrodes']
        bad=(f['abmn']==EL).any(axis=1)
        listed.append(dict(epoch=ep,fold=k,train=len(f['train_indices']),test=len(bad),
                           training_with_id=0,test_with_id=int(bad.sum()),fraction=bad.mean()))
        folds.append((f['y'],np.column_stack((f['well'],f['base'],f['alt'])),bad))
    assert set.intersection(*common)=={EL}
    return folds,listed


def main():
    audit=test();xyz=load('design')['xyz']
    OUT.mkdir(exist_ok=True)
    rows=[];sizes=[];groups=[];screen=[];maxerr=0.
    for ep in EPOCHS:
        folds,listed=collect(ep);sizes+=listed
        fixed=model_curve(folds,0)
        clean=subset(folds)
        screen.append(dict(epoch=ep,**{k:v[0] for k,v in clean.items()}))
        allrows=[]
        for j in range(1,2+len(xyz)):
            loc=xyz[j-2] if j>1 else ('','','')
            acc=minimum(fixed,model_curve(folds,j))
            for i,stat in enumerate(('mdae','mae')):
                t=acc[stat+'_shift']
                check=(scores(folds,j,t)-scores(folds,0,t))[i]
                maxerr=max(maxerr,abs(check-acc[stat+'_worst']))
                maxerr=max(maxerr,abs(clean['all_'+stat][j]-clean['all_'+stat][0]-acc[stat+'_observed']))
            allrows.append(dict(epoch=ep,index=j-2,x=loc[0],y=loc[1],z=loc[2],**acc,
                       **{k+'_advantage':v[j]-v[0] for k,v in clean.items()}))
            if j%200==1:print(ep,j,'checked',flush=True)
        rows+=allrows
        for name,idx in {'base':[0],**{k:np.flatnonzero(v)+1 for k,v in masks().items()}}.items():
            summary=dict(epoch=ep,group=name,n=len(idx))
            for stat in ('mdae','mae'):
                for field in ('all_'+stat+'_advantage','only_'+stat+'_advantage','without_'+stat+'_advantage',stat+'_worst'):
                    v=np.array([allrows[i][field] for i in idx])
                    summary[field+'_negative']=int((v<0).sum())
                    summary[field+'_min']=min(v)
            groups.append(summary)
        print(ep,allrows[0],groups[-1])
    audit['direct_field_max_abs_error']=float(maxerr)
    assert maxerr<1.e-9
    for name,r in [('positions',rows),('groups',groups),('sizes',sizes),('screen',screen)]:
        write(OUT/f'{name}.csv',r)
    (OUT/'audit.json').write_text(json.dumps(audit,indent=2)+'\n',encoding='utf8')
    print(audit)

if __name__=='__main__':main()
