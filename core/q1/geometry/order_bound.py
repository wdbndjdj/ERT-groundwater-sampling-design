"""Finite-sample bounds for frozen absolute loss order statistics.

Positive advantage = rival loss minus fixed-screen loss. A single physical
electrode is perturbed across all held-out blocks, including multiple folds.
This file assumes a strict minority of affected rows in every block.
"""
import os,sys
for _k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[_k]='1'
sys.dont_write_bytecode=True
from itertools import combinations
import json
import numpy as np
from decompose import HERE,EPOCHS,load,write,masks

OUT=HERE/'order_bounds'


def worst_rank(k,A,B,D):
    """Exact minimal A_(k)-B_(k) for 1-based order k, over affected labels.

    A = clean rival errors, sorted ascending separately for each rival;
    B = clean source errors, sorted ascending; D = affected |f-g| sorted
    descending by column. r (0..m) records how many changed errors of the
    rival are set to A_(k-r), with the others placed above all clean errors.
    """
    m,p=D.shape
    if not m<k<=len(B):raise ValueError('Order must be protected on both sides.')
    r=np.arange(m+1)[:,None];cols=np.arange(p)
    x=A[k-1-r,cols]
    # For a fixed r, find the kth element of B union (x + first r of D).
    # Taking h from the latter makes the maximum of two boundary values;
    # one decreases and the other increases as h rises. Locate the crossing.
    lo=np.zeros_like(x,dtype=int);hi=lo+r+1
    ext=np.vstack((D,np.full((1,p),np.inf)))
    for _ in range(m.bit_length()):
        h=(lo+hi)//2
        left=(h==0)|(B[k-1-h]-x>=ext[r-h,cols])
        lo=np.where(left,h,lo);hi=np.where(left,hi,h)
    assert np.max(hi-lo)==1
    # When hi=r+1, index -1 intentionally accesses the +infinity sentinel.
    gap=np.minimum(B[k-1-lo]-x,ext[r-hi,cols])
    chosen=np.argmax(gap,axis=0)
    return -gap[chosen,cols],chosen,x[chosen,cols]


def witness(A,B,D,r,x,k1,k2):
    """Average of two order contrasts, for the specified concrete replacement."""
    high=np.maximum(A.max(axis=0),B.max())+1.
    attacked=np.where(np.arange(len(D))[:,None]<r,x,high)
    idx=[k1-1,k2-1]
    a=np.partition(np.vstack((A,attacked)),idx,axis=0)[idx].mean(axis=0)
    b=np.partition(np.vstack((np.broadcast_to(B[:,None],A.shape),attacked+D)),idx,axis=0)[idx].mean(axis=0)
    return a-b


def median_bounds(y,f,g,bad,extra=False):
    """Conservative lower bound; feasible upper bound on the worst advantage.

    The bounds coincide for an odd count. With even n the lower bound allows
    different perturbations for the adjacent order statistics. Feasible attacks:
    y'=g on affected rows, or the optimizer of either individual rank.
    """
    n=len(y);k1=(n+1)//2;k2=n//2+1
    A=np.sort(abs(y[~bad,None]-g[~bad]),axis=0)
    B=np.sort(abs(y[~bad]-f[~bad]))
    D=np.sort(abs(g[bad]-f[bad,None]),axis=0)[::-1]
    p=g.shape[1];cols=np.arange(p)
    if len(D)>=k1:raise ValueError('Expected a strict minority of affected rows.')
    low1,r1,x1=worst_rank(k1,A,B,D)
    if k1==k2:
        low=high=low1;r=r1;x=x1
        if extra:np.testing.assert_allclose(witness(A,B,D,r,x,k1,k2),low,atol=1.e-10)
    else:
        low2,r2,x2=worst_rank(k2,A,B,D)
        low=.5*(low1+low2)
        rs=np.array([r1,r2,np.full(p,len(D),int)])
        xs=np.array([x1,x2,np.zeros(p)])
        samples=np.stack([witness(A,B,D,rr,xx,k1,k2) for rr,xx in zip(rs,xs)])
        pick=samples.argmin(axis=0)
        high=samples[pick,cols];r=rs[pick,cols];x=xs[pick,cols]
        if extra:
            for k,rr,xx,expected in [(k1,r1,x1,low1),(k2,r2,x2,low2)]:
                np.testing.assert_allclose(witness(A,B,D,rr,xx,k,k),expected,atol=1.e-10)
    if np.max(low-high)>1.e-9:raise AssertionError('Infeasible lower bound')
    return low,high,r,x


def witness_labels(y,f,g,bad,r,x):
    """One-column explicit test response achieving the recorded witness score."""
    high=1.+max(abs(y[~bad]-f[~bad]).max(),abs(y[~bad]-g[~bad]).max())
    order=np.flatnonzero(bad)[np.argsort(-abs(f[bad]-g[bad]),kind='stable')]
    a=np.full(len(y),high);a[order[:r]]=x
    z=y.copy()
    z[bad]=g[bad]+np.where(g[bad]<f[bad],-1.,1.)*a[bad]
    return z


def test():
    """Compare binary search to explicit subset enumeration on small tied data."""
    rng=np.random.default_rng(502701)
    checked=0;maxgap=0.
    for n in (1,3,4,5,6,7,8,9,10,11,12,15):
        for m in range((n-1)//2+1):
            bad=np.arange(n)<m
            y=rng.integers(-5,6,size=n).astype(float)
            f=rng.integers(-5,6,size=n).astype(float)
            g=rng.integers(-5,6,size=(n,6)).astype(float)
            low,high,r,x=median_bounds(y,f,g,bad,extra=True)
            for j in range(g.shape[1]):
                z=witness_labels(y,f,g[:,j],bad,r[j],x[j])
                assert abs(np.median(abs(z-g[:,j]))-np.median(abs(z-f))-high[j])<1.e-10
                maxgap=max(maxgap,float(high[j]-low[j]))
            A=np.sort(abs(y[~bad,None]-g[~bad]),axis=0)
            B=np.sort(abs(y[~bad]-f[~bad]))
            D=abs(g[bad]-f[bad,None])
            for k in set(((n+1)//2,n//2+1)):
                search=worst_rank(k,A,B,np.sort(D,axis=0)[::-1])[0]
                brute=np.full(g.shape[1],np.inf)
                for r0 in range(m+1):
                    for ids in combinations(range(m),r0):
                        t=A[k-r0-1]
                        data=np.vstack((np.broadcast_to(B[:,None],A.shape),D[list(ids)]+t))
                        brute=np.minimum(brute,t-np.sort(data,axis=0)[k-1])
                np.testing.assert_allclose(search,brute,atol=1.e-10)
                checked+=len(search)
    return dict(exact_rank_comparisons_to_brute_force=checked,max_even_gap_seen_in_toy_examples=maxgap)


def main():
    audit=test()
    OUT.mkdir(exist_ok=True)
    obj=load('design');xyz=obj['xyz'];nelec=len(obj['xy'])
    rows=[];groups=[];uniform=[];cases=[];maxerr=0.
    for ep in EPOCHS:
        with np.load(HERE/'attribution'/f'{ep}_attacks.npz',allow_pickle=False) as old:
            coarse=old['folds'][:,1:];counts=old['affected']
        allbounds=np.empty_like(coarse)
        opt_r=np.zeros((5,nelec+1,len(xyz)+1),int)
        opt_x=np.zeros_like(opt_r,dtype=float)
        for k in range(1,6):
            F=load(f'{ep}_f{k}')
            y=F['y'];f=F['well'];g=np.column_stack((F['base'],F['alt']))
            clean=np.median(abs(y[:,None]-g),axis=0)-np.median(abs(y-f))
            a=allbounds[k-1];a[:]=clean
            for no in np.unique(F['abmn']):
                bad=(F['abmn']==no).any(axis=1)
                low,high,r,x=median_bounds(y,f,g,bad,extra=False)
                a[0,no]=low;a[1,no]=high
                opt_r[k-1,no]=r;opt_x[k-1,no]=x
                for j in (0,1,210,728):
                    z=witness_labels(y,f,g[:,j],bad,r[j],x[j])
                    diff=np.median(abs(z-g[:,j]))-np.median(abs(z-f))
                    maxerr=max(maxerr,abs(high[j]-diff))
            print(ep,k,'ok',flush=True)
        assert np.min(allbounds[:,0]-coarse[:,0])>=-1.e-9
        assert np.max(allbounds[:,1]-coarse[:,1])<=1.e-9
        assert maxerr<1.e-8
        np.savez_compressed(OUT/f'{ep}.npz',bounds=allbounds,r=opt_r,x=opt_x,affected=counts,
                            xyz=xyz,kind=np.array(['lower','witness']))
        arr=allbounds.mean(axis=0);lb,ub=arr.min(axis=1);ids=arr.argmin(axis=1)
        n=counts.sum(axis=0)
        for j in range(1+len(xyz)):
            coord=xyz[j-1] if j else ('','','')
            rows.append(dict(epoch=ep,index=j-1,x=coord[0],y=coord[1],z=coord[2],
                observed=arr[0,0,j],lower=lb[j],witness=ub[j],gap=ub[j]-lb[j],
                lower_id=ids[0,j],witness_id=ids[1,j],lower_n=n[ids[0,j]],witness_n=n[ids[1,j]]))
        ranges={'base':np.array([0]),**{k:np.flatnonzero(v)+1 for k,v in masks(xyz,obj['centre']).items()}}
        for group,ii in ranges.items():
            summary=dict(epoch=ep,group=group,count=len(ii),observed_positive=sum(arr[0,0,ii]>0),
                protected=sum(lb[ii]>0),defeated=sum(ub[ii]<0),undecided=sum((lb[ii]<=0)&(ub[ii]>=0)),
                exact=sum(abs(ub[ii]-lb[ii])<1.e-10),min_bound=lb[ii].min(),max_bound=lb[ii].max(),
                median_gap=np.median(ub[ii]-lb[ii]),max_gap=np.max(ub[ii]-lb[ii]))
            print(summary);groups.append(summary)
            for j in range(nelec+1):
                uniform.append(dict(epoch=ep,group=group,id=j,n=n[j],count=len(ii),
                    protected=sum(arr[0,j,ii]>0),defeated=sum(arr[1,j,ii]<0),
                    undecided=sum((arr[0,j,ii]<=0)&(arr[1,j,ii]>=0))))
        for no in range(nelec+1):
            cases.append(dict(epoch=ep,id=no,n=n[no],base_lower=arr[0,no,0],base_witness=arr[1,no,0]))
    write(OUT/'positions.csv',rows);write(OUT/'groups.csv',groups)
    write(OUT/'single_id.csv',uniform);write(OUT/'base.csv',cases)
    audit.update(witness_max_abs_error=float(maxerr),kind='test label attacks only, fixed forecasts/support')
    (OUT/'audit.json').write_text(json.dumps(audit,indent=2)+'\n',encoding='utf8')
    print(audit)

if __name__=='__main__':main()
