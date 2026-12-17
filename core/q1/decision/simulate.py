"""Noise study for the nonlinear off-plane discrimination experiment.

For an ideal two-state likelihood calculation the exact 3-D means are supplied.
The practical estimator instead uses a single coarse derivative, a fitted amplitude,
an order effect and training-only contact terms. There is no inversion of a plume.
"""
from __future__ import annotations
from probe import *
from scipy.special import ndtr
from concurrent.futures import ProcessPoolExecutor
from types import SimpleNamespace
from collections import defaultdict
SEED=845330
N=128
REGIMES=['clean','independent_1','independent_3','electrode_and_drift']
BUDGETS=('1','4','12','32','all')
TAGS=['B','I','mid','P','choice','uniform','best_endpoint']
def inputs(grid):
    p=load();d,_,_,_,_,good=design(p)
    with np.load(HOME/'sources'/grid/'outcomes.npz') as f:
        check(np.array_equal(f['q'],p.q) and np.array_equal(f['xyz'],p.xyz),'geometry mismatch')
        labels=f['labels'].tolist();data=f['Y'];use=p.common&f['ok']&good
    check(np.isfinite(data[:,use]).all(),'invalid simulation')
    groups=list(geometry_masks(p,use))
    indices=np.unique(np.concatenate([a[2] for a in groups]))
    aux=[]
    for j,tr,pr,ts in groups:
        rank,raw=rank_geometry(d,pr)
        aux.append((j,pr,ts,np.searchsorted(indices,pr),np.searchsorted(indices,ts),rank))
    return SimpleNamespace(grid=grid,p=p,d=d,labels=labels,responses=data,use=use,groups=groups,
        aux=aux,indices=indices,tr=groups[0][1])
def noise(obj):
    rng=np.random.Generator(np.random.PCG64(SEED));p=obj.p;n=len(p.q)
    # Share the iid sequence to expose the change of noise scale without changing draws.
    Z=rng.standard_normal((N,n));h=rng.standard_normal((N,len(p.xyz)))*4.
    drift=2.*rng.standard_normal((N,1))*p.order[:,0][None,:]
    return [np.zeros((1,n)),Z,3.*Z,Z+h[:,p.q].mean(2)+drift]
def known_means(obj):
    ans=[]
    for kind in ('weak','strong'):
        a,b=[obj.responses[obj.labels.index(side+'_'+kind)] for side in ('I','P')]
        for j,pr,ts,_,_,rank in obj.aux:
            v=abs(a[pr]-b[pr]);opt=np.argsort(-v,kind='stable')
            for val in BUDGETS:
                n=len(pr) if val=='all' else int(val)
                coarse=np.linalg.norm(v[rank[:n]]);best=np.linalg.norm(v[opt[:n]])
                check(coarse<=best+1.e-10,'likelihood ordering')
                for sd in (1.,3.):
                    # Only for iid Gaussian probe error with *known* means.
                    if n==1:q=ndtr(-v/(2*sd))
                    elif n==len(pr):q=np.array([ndtr(-best/(2*sd))])
                    else:q=ndtr(-np.linalg.norm(v[random_order(j,len(pr))[:,:n]],axis=1)/(2*sd))
                    ans.append(dict(mode=kind,design='cross' if j<2 else 'single',direction=DIRS[j],budget=val,count=n,
                        sd=sd,mean_difference_top=coarse,mean_difference_optimal=best,
                        risk_coarse=ndtr(-coarse/(2*sd)),risk_optimal=ndtr(-best/(2*sd)),risk_uniform=np.mean(q)))
    return ans
def start(obj,eps):
    global CONTEXT,EPS
    CONTEXT=obj;EPS=eps
def probabilities(j,obs,probes,rank):
    """Probe-only decision. Fits always supply B/I/P in this order."""
    x=abs(obs-probes[2])-abs(obs-probes[1]);order=random_order(j,len(x))
    answer=np.empty((len(BUDGETS),4))
    lookup=[1,4,12,32,len(x)]
    c=np.cumsum(x[order[:,:32]],axis=1)
    for k,n in enumerate(lookup):
        a=decision(np.array([x[rank[:n]].mean()]))[0]
        sim=decision(x if n==1 else c[:,n-1]/n) if n<len(x) else np.array([a])
        answer[k]=[a,np.mean(sim==1),np.mean(sim==0),np.mean(sim==-1)]
    check(np.allclose(answer[:,1:].sum(1),1.),'uniform counts')
    return answer
def predict(task):
    k,r=task;o=CONTEXT;label=o.labels[k];clean=o.responses[k]
    n=len(EPS[r]);values=np.empty((n,4,5,2,7));flags=np.empty((n,4,5,4))
    separation=np.empty((n,4));checked=False
    for b,err in enumerate(EPS[r]):
        y=clean+err
        pred=templates(o.d,o.tr,o.indices,y[o.tr])
        for j,pr,ts,pp,tt,rank in o.aux:
            act=probabilities(j,y[pr],pred[:,pp],rank)
            flags[b,j]=act
            if not checked:
                oracle=list(choices(j,pred[:,pp],y[pr],rank))
                for m in range(5):
                    qa=oracle[2*m];qb=oracle[2*m+1]
                    check(act[m,0]==qa['select_I']-qa['select_P'],'decision code')
                    check(np.allclose(act[m,1:],[qb['select_I'],qb['select_mid'],qb['select_P']]),'uniform decision')
            predB,u,v=pred[:,tt];mid=(u+v)*.5;separation[b,j]=np.mean(abs(u-v))/2
            for l,targ in enumerate([clean[ts],y[ts]]):
                B,I_,M_,P_=np.mean(abs(np.stack([predB,u,mid,v])-targ),axis=1)
                selected=np.where(act[:,0]>0,I_,np.where(act[:,0]<0,P_,M_))
                comp=act[:,1:]@np.array([I_,M_,P_])
                values[b,j,:,l,:4]=[B,I_,M_,P_]
                values[b,j,:,l,4]=selected;values[b,j,:,l,5]=comp;values[b,j,:,l,6]=min(I_,P_)
        checked=True
    check(np.isfinite(values).all() and np.isfinite(separation).all(),'score')
    return label,REGIMES[r],values,flags,separation
def reduce(label,r,values,flags,sep):
    records=[]
    for name,ix in [('cross',[0,1]),('single',[2,3])]+[(d,[i]) for i,d in enumerate(DIRS)]:
        for b,budget in enumerate(BUDGETS):
            decision=flags[:,ix,b,0];noise_free=values[:,ix,b,0,:]
            for j,target in enumerate(('exact','observed')):
                err=values[:,ix,b,j,:].mean(1);n=len(err)
                mid=err[:,2]-err[:,4];gap=err[:,4]-err[:,6]
                correct=''
                if label in ('I_weak','I_strong','P_weak','P_strong','I_decrease'):
                    sign=1 if label.startswith('I') else -1
                    correct=np.mean(decision==sign)
                rec=dict(case=label,noise=r,design=name,budget=budget,target=target,n=n,
                       frac_I=np.mean(decision==1),frac_P=np.mean(decision==-1),frac_tie=np.mean(decision==0),
                       frac_true_side=correct,mean_D=np.mean(sep[:,ix]),
                       **{'mae_'+key:np.mean(err[:,i]) for i,key in enumerate(TAGS)},
                       mid_minus_choice=np.mean(mid),choice_minus_best=np.mean(gap),
                       sd_mid_minus_choice=mid.std(ddof=1) if n>1 else '',
                       q05_mid_minus_choice=np.quantile(mid,.05),q95_mid_minus_choice=np.quantile(mid,.95),
                       uniform_minus_choice=np.mean(err[:,5]-err[:,4]),B_minus_choice=np.mean(err[:,0]-err[:,4]))
                records.append(rec)
    return records
def main(grid,workers):
    root=HOME/'simulation'/grid;root.mkdir(parents=True,exist_ok=True)
    o=inputs(grid);eps=noise(o);ideal=known_means(o);rows=[]
    table(root/'ideal.csv',ideal)
    order=[(k,r) for k in range(len(o.labels)) for r in range(len(eps))]
    print('jobs',len(order),'noise draws per regime',N,'eligibility',o.use.sum(),flush=True)
    # Workers consume numerical arrays only. Parent keeps the complete per-replicate file.
    with ProcessPoolExecutor(max_workers=workers,initializer=start,initargs=(o,eps)) as pool:
        for k,(label,r,values,flags,sep) in enumerate(pool.map(predict,order)):
            records=reduce(label,r,values,flags,sep);rows.extend(records)
            np.savez_compressed(root/f'{label}_{r}.npz',loss=values,choice=flags,separation=sep)
            if k%4==3:print('completed',label,len(rows),flush=True)
    table(root/'scores.csv',rows)
    table(root/'paired.csv',[r for r in rows if r['design'] in ('cross','single')])
    report(root/'checks.json',dict(grid=grid,seed=SEED,n_realizations=N,n_cases=len(o.labels),
            n_outer_fits=len(o.labels)*(3*N+1)*3,eligibility=int(o.use.sum()),ntrain=len(o.tr),
            selectors=[len(g[2]) for g in o.groups],targets=[len(g[3]) for g in o.groups],order=DIRS,
            risk_columns=TAGS,budgets=BUDGETS,targets_order=['exact','observed'],noise=REGIMES,n_rows=len(rows),
            note='True-side label only for homogeneous generating screen changes. Clean and noisy targets share the same fitted prediction.'))
    print('verified',grid,flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('grid',choices=['coarse','fine']);a.add_argument('--workers',type=int,default=2)
    main(**vars(a.parse_args()))
