"""Analytic Gaussian reference; uses only synthetic means and the locked field geometry."""
import argparse,csv,hashlib,json,os,sys
from pathlib import Path
for k in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[k]='1'
sys.dont_write_bytecode=True
from utility import HERE,Q,check_lock,sha,DIRS
from common import table,report,read
from operator_cape import phys
import numpy as np
from scipy.optimize import minimize
from scipy.special import ndtr

GEOMETRY=Q/'decision/field/geometry.csv'
SOURCES=Q/'decision/sources'
ALL_DIRS=('shallow_to_deep','deep_to_shallow',*DIRS)

def check_design():
    check_lock()
    for stem in ('ADDITION','FIELD_ADDITION'):
        assert sha(HERE/(stem+'.md'))==(HERE/(stem+'.sha256')).read_text().split()[0]

def loadings(q,x):
    ids,rev=np.unique(q.ravel(),return_inverse=True)
    incidence=np.zeros((len(q),len(ids)))
    incidence[np.arange(len(q))[:,None],rev.reshape(q.shape)]=1.
    assert np.all(incidence.sum(1)==4.)
    return np.column_stack((incidence,2.*x))

def obj(d,F,jj):
    """Squared matched margin for prewhitened independent noise (unit diagonal floor)."""
    a=d[jj];B=F[jj]
    if F.size==0:return a@a
    return a@np.linalg.solve(np.eye(len(a))+B@B.T,a)

def dual(d,F,jj):
    B=F[jj];a=d[jj]
    z=np.linalg.solve(np.eye(B.shape[1])+B.T@B,B.T@a)
    r=a-B@z
    return r@r+z@z,z

def greedy(d,F,tie_rel=0.):
    """Recursive conditioning on selected coordinates; exact marginal increases, not global optima."""
    M=np.eye(len(d))+F@F.T
    valid=np.ones(len(d),bool)
    order=[];score=[];v=d.copy();gain=0.
    tol=tie_rel*np.max(d**2/np.diag(M))
    for _ in range(len(d)):
        info=np.full(len(d),-np.inf)
        info[valid]=v[valid]**2/np.diag(M)[valid]
        i=np.flatnonzero(info>=max(info)-tol)[0];valid[i]=False
        order.append(i);gain+=info[i];score.append(gain)
        iv=M[:,i]/np.sqrt(M[i,i])
        v-=iv*(v[i]/np.sqrt(M[i,i]))
        M-=np.outer(iv,iv)
    return np.array(order),np.array(score)

def exact_two(d,F):
    M=np.eye(len(d))+F@F.T
    i,j=np.triu_indices(len(d),1)
    scores=(M[j,j]*d[i]**2+M[i,i]*d[j]**2-2*M[i,j]*d[i]*d[j])/(M[i,i]*M[j,j]-M[i,j]**2)
    k=np.argmax(scores)
    ids=np.array([i[k],j[k]])
    assert abs(scores[k]-obj(d,F,ids))<1.e-8
    return scores[k],ids

def capped_simplex(scores,k,temp):
    """Maximizer of w@scores-temp||w||^2/2 with sum k, 0<=w<=1."""
    # Sort all breakpoints of sum clip((score-t)/temp,0,1) = k.
    n=len(scores)
    knots=np.r_[scores,scores-temp]
    order=np.argsort(knots)[::-1];x=knots[order]
    slopes=np.cumsum(np.where(order<n,1.,-1.))
    mass=np.r_[0.,np.cumsum(slopes[:-1]*(x[:-1]-x[1:])/temp)]
    l=np.searchsorted(mass,k-1.e-12)
    if l==0 or l>=len(x):raise ArithmeticError('projection')
    q=l-1
    while q>=0 and slopes[q]==0:q-=1
    assert q>=0
    t=x[q]-temp*(k-mass[q])/slopes[q]
    w=np.clip((scores-t)/temp,0.,1.)
    assert abs(w.sum()-k)<5.e-5
    return w

def upper_bound(d,F,k,witness):
    """Any returned z is valid. Evaluate the unsmoothed primal expression at it."""
    def evaluate(z):
        r=(d-F@z)**2
        return z@z+np.partition(r,len(r)-k)[-k:].sum()
    saved=np.zeros(F.shape[1])
    raw=evaluate(saved)
    if F.size==0:return raw,raw,saved
    z=dual(d,F,witness)[1]
    best=raw
    if evaluate(z)<best:best=evaluate(z);saved=z
    if k==len(d):return raw,best,saved
    # Use a smooth top-k approximation solely to find witnesses. No solver
    # accuracy or rounded support is used to assert the upper bound.
    scale=max(abs(d))
    if scale==0.:return 0.,0.,saved
    a=d/scale;z=z/scale
    for temp in (.02,.0004,.000008,.00000016):
        def smooth(z):
            r=a-F@z
            w=capped_simplex(r*r,k,temp)
            val=z@z+w@(r*r)-temp*(w@w)/2.
            return val,2*(z-F.T@(w*r))
        solution=minimize(smooth,z,jac=True,method='L-BFGS-B',
            options={'maxiter':250,'ftol':2.e-14,'gtol':1.e-10,'maxls':60,'maxcor':25})
        z=solution.x
        new=evaluate(z*scale)
        if new<best:best=new;saved=z*scale
    return raw,best,saved

def layout():
    """Recover the order coordinate from public geometry metadata, not measured labels."""
    source=Q/'external_na/derived/geometry.csv'
    raw=read(source)
    ids=np.array([int(r['key_id'])-1 for r in raw])
    direction=np.array([int(r['direction']) for r in raw])
    seq=np.array([int(r['row_id']) for r in raw])
    assert np.array_equal(seq,np.arange(1,7201))
    earlier=np.minimum.reduce([np.bincount(ids[direction==s],weights=seq[direction==s])/
        np.bincount(ids[direction==s]) for s in (1,-1)])
    x=2.*(earlier-1.)/7199.-1.
    pools={}
    for j,key in enumerate(ALL_DIRS):
        rows=[r for r in read(GEOMETRY) if r['variant']=='primary' and r['direction']==key]
        by_name=sorted(set(r['survey'] for r in rows))
        groups=[[r for r in rows if r['survey']==n] for n in by_name]
        indices=np.array([[int(r['key'])-1 for r in group] for group in groups])
        assert len(groups)==8 and np.all(indices==indices[0])
        gap=np.array([float(r['sensitivity']) for r in groups[0]])
        assert np.array_equal(np.lexsort((indices[0],-np.round(gap,12))),np.arange(len(gap)))
        pools[key]=indices[0]
    return x,pools,source

def simulated(grid):
    if grid!='fine_panel':
        fn=SOURCES/grid/'outcomes.npz'
        with np.load(fn) as z:
            return list(z['labels']),z['Y'],z['q'],z['ok'],[fn]
    # No new forward calculation: use only completed nonlinear fields.
    labels=['unit','I_weak','I_strong','P_weak','P_strong']
    files=[SOURCES/'fine'/(name+'.npz') for name in labels]
    states=[]
    with np.load(Q/'cape/operators/primary.npz') as op:q=op['q'];xyz=op['xyz']
    from buried import halfspace
    geo=halfspace(xyz,q,surface=5.5)[0]
    for file in files:
        with np.load(file) as z:
            assert np.array_equal(q,z['q']) and z['res']<1.e-8 and z['rec']<1.e-9
            states.append(z['R'])
    ok=(np.array(states)*geo>0).all(0)
    Y=100.*np.log(abs(np.array(states)/states[0]))
    return labels,Y,q,ok,files

def compute(grid):
    check_design()
    x,pools,geofile=layout()
    labels,Y,q,ok,simulated_files=simulated(grid)
    op=Q/'cape/operators/primary.npz'
    with np.load(op) as saved:
        assert np.array_equal(q,saved['q'])
        depths=saved['xyz'][q,2]
        _,G,_=phys()
        proxy=saved['S']@(G[:,13]-G[:,103])
    rows=[]
    for j,(direction,idx) in enumerate(pools.items()):
        idx=idx[ok[idx]]
        n=len(idx)
        assert n>=32 and len(np.unique(idx))==n
        if j>=2:assert np.all(q[idx]//24==j-2)
        else:assert np.all((depths[idx]>18.)==j)
        assert np.array_equal(np.lexsort((idx,-np.round(abs(proxy[idx]),12))),np.arange(n))
        V=loadings(q[idx],x[idx])
        prop=greedy(proxy[idx],V,tie_rel=1.e-12)[0]
        for level in ('weak','strong'):
            delta=(Y[labels.index('I_'+level),idx]-Y[labels.index('P_'+level),idx])/2.
            for noise,sd,F in [('iid1',1.,V[:,:0]),('iid3',3.,V[:,:0]),('coupled',1.,V)]:
                d=delta/sd
                order,values=greedy(d,F)
                e2,i2=exact_two(d,F)
                true_order=np.argsort(-abs(d),kind='stable')
                for k in (1,2,4,12,32,n):
                    pre=np.arange(k);step=order[:k];mean=true_order[:k]
                    jp,jg,jm=[obj(d,F,i) for i in (pre,step,mean)]
                    implemented=prop[:k] if noise=='coupled' else pre
                    ji=obj(d,F,implemented)
                    assert np.isclose(values[k-1],jg,atol=1.e-9,rtol=1.e-11)
                    for i,J in ((pre,jp),(step,jg),(mean,jm)):
                        assert np.isclose(dual(d,F,i)[0],J,atol=1.e-9,rtol=1.e-11)
                    jl,ids=max([(jp,pre),(jg,step),(jm,mean),(ji,implemented)],key=lambda item:item[0])
                    exact=True
                    if noise!='coupled':best=jm;ids=mean
                    elif k==1:best=jg;ids=step
                    elif k==2:best=e2;ids=i2
                    elif k==n:best=jp;ids=pre
                    else:exact=False;best=jl
                    if k==2:assert np.isclose(best,e2,atol=1.e-9,rtol=1.e-11)
                    raw,dual_hi,witness=upper_bound(d,F,k,ids)
                    assert best<=dual_hi+1.e-8 and best+1.e-8>=jl and dual_hi<=raw+1.e-8
                    upper=best if exact else dual_hi
                    pref_err=ndtr(-np.sqrt(jp));impl_err=ndtr(-np.sqrt(ji))
                    p_hi=ndtr(-np.sqrt(best));p_lo=ndtr(-np.sqrt(upper))
                    rows.append(dict(grid=grid,direction=direction,level=level,noise=noise,
                        k=k if k<n else 'all',n=n,pre_J=jp,true_gap_J=jm,greedy_J=jg,
                        exact_opt=int(exact),best_feasible=best,diag_upper=raw,dual_upper=dual_hi,
                        upper=upper,eff_lower=jp/upper if upper>0 else '',eff_upper=jp/best if best>0 else '',
                        err_pre=pref_err,err_opt_lower=p_lo,err_opt_upper=p_hi,
                        regret_lower=max(0.,pref_err-p_hi),regret_upper=max(0.,pref_err-p_lo),
                        proxy_J=ji,proxy_eff_lower=ji/upper if upper>0 else '',proxy_eff_upper=ji/best if best>0 else '',
                        err_proxy=impl_err,proxy_regret_lower=max(0.,impl_err-p_hi),proxy_regret_upper=max(0.,impl_err-p_lo),
                        proxy_keys=' '.join(str(k0+1) for k0 in idx[implemented]) if k<n else 'all',
                        upper_witness=' '.join(str(v) for v in witness),
                        first_derivative_key=int(idx[0])+1,first_matched_key=int(idx[order[0]])+1,
                        feasible_keys=' '.join(str(k0+1) for k0 in idx[ids]) if k<n else 'all'))
    assert len(rows)==144
    table(HERE/f'design_{grid}.csv',rows)
    paths=[*simulated_files,geofile,GEOMETRY,HERE/'DESIGN.md',HERE/'design.py',HERE/'utility.py',op,Q/'cape/operator_cape.py',HERE/'ADDITION.md',HERE/'FIELD_ADDITION.md',
        Q/'protocols/05_probe.md',Q/'protocols/06_nonlinear.md']
    info=dict(n=len(rows),exact=sum(r['exact_opt'] for r in rows),sha256={p.relative_to(Q).as_posix():sha(p) for p in paths})
    report(HERE/f'design_{grid}.json',info)
    for r in rows:
        if r['noise']=='coupled' and r['level']=='weak':
            print(grid,r['direction'],r['k'],*[round(r[k],7) for k in ('pre_J','proxy_J','best_feasible','upper','proxy_eff_lower','proxy_eff_upper','err_pre','err_proxy')],flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('grid',choices=('coarse','fine','fine_panel'))
    compute(ap.parse_args().grid)
