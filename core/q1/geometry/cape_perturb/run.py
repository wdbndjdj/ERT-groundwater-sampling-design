"""Two fixed mirror pairs; no held-out responses, no nested searches or operator writes."""
import os, sys, hashlib, gc, json, platform
from pathlib import Path
for name in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[name]='1'
sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
Q1=HERE.parents[1]
sys.path[:0]=[str(Q1/'cape'),str(HERE.parent/'reflection_theory')]
import numpy as np
import scipy
from scipy.sparse import csr_matrix
from scipy.linalg import block_diag
from cape_data import load,split,design
from operator_cape import EDGES,nodes,ALT,I,P,DATA
from common import check,features,huber,table,digest,report,read
from wet_controls import DELTA
from buried import indicator
from spectral import Uniform
from check_reflection import certificate
from verify import independently_bound,verify_tables

SPECS={1:(3,0,(I,P)),6:(1,1,((7.,1.),(7.,9.)))}
OFFSETS=(0,1,5,10)
OPERATOR=Q1/'cape/operators/primary.npz'
BASE=Q1/'cape/runs/fixed_primary_1.25_nested'

def sha(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def inputs():
    sources=[OPERATOR,Q1/'cape/operator_cape.py',Q1/'cape/cape_data.py',Q1/'cape/transfer.py',
             Q1/'physics/spectral.py',Q1/'physics/buried.py',Q1/'challenge/common.py',
             Q1.parent/'ert_stage2/dc3d.py',Q1.parent/'ert_stage2/wet_controls.py',
             Q1/'protocols/02_cape.md',Q1/'protocols/03_orbits.md',
             HERE.parent/'reflection_theory/check_reflection.py',HERE/'PLAN.md',HERE/'run.py',HERE/'verify.py']
    sources.extend(DATA/name for name in ('electrodes.csv','geometry.csv','surveys.csv','resistance.csv'))
    sources.extend(sorted(path for k in SPECS for path in BASE.glob(f'*_f{k}.npz')))
    return {os.path.relpath(p,HERE).replace(os.sep,'/'):sha(p) for p in sources}

def mode_index(xy):
    return np.flatnonzero(np.all(ALT==xy,axis=1)).item()

def forward(p,shapes,k,cm,good):
    """Evaluate four modes only. Cross-check independent tangent solves vs edge Gram products."""
    well,ax,_=SPECS[k]
    xyz=p.xyz.copy()
    xyz[np.arange(96)//24==well-1,ax]+=cm/100.
    model=Uniform(nodes(),xyz,p.q)
    check(model.P.nnz==(96 if cm==0 else 120),'displaced interpolation stencil')
    basis=indicator(model.centers,EDGES)@shapes
    ok,err=model.screening()
    if cm==0:check(np.array_equal(ok,good),'baseline machine screen')
    zero=np.zeros(model.ncell)
    raw=model.unit_raw
    deriv=np.column_stack([model.jvp(zero,d,corrected=False) for d in basis.T])
    raw2,gram=model.forward(zero,jac=True,basis=csr_matrix(basis),corrected=False)
    check(np.array_equal(raw,raw2),'inconsistent reference')
    sig=np.divide(deriv,raw[:,None],out=np.zeros_like(deriv),where=raw[:,None]!=0)
    rel=np.linalg.norm((gram-deriv)[good],axis=0)/np.linalg.norm(deriv[good],axis=0)
    check(rel.max()<1.e-9,'JVP vs Gram')
    return sig,ok,err,model.cancel,raw,model.halfspace,rel.max()

def score(p,tr,te,y,sig,shapes,H):
    order,pr=features(p.q,p.order,tr,te)
    fits=[]
    for j in (2,3):
        T=shapes[:,[0,1,j]]
        physical=T.T@H@T/64.
        X=np.column_stack((sig[:,:2],order,sig[:,j]))
        penalty=block_diag(physical[:2,:2],pr,physical[2,2])
        penalty[:2,-1]=penalty[-1,:2]=physical[:2,2]
        beta,diag=huber(X[tr],y,penalty)
        check(diag['relative_grad_inf']<1.e-8,'fit stationarity')
        fits.append((X[tr],penalty,beta,X[te],diag))
    trial=fits[0][2]
    bounds=[];evals=[];cross_err=0.;relgrad=0.;solv=0.
    for X,penalty,beta,Z,diag in fits:
        relgrad=max(relgrad,diag['relative_grad_inf'])
        main=certificate(X,penalty,y,trial,Z,delta=DELTA,steps=8)[:,0]
        other=independently_bound(X,penalty,y,trial,Z,DELTA)
        cross_err=max(cross_err,np.max(abs(main-other)/np.maximum(1.,abs(other))))
        check(np.allclose(main,other,rtol=1.e-8,atol=1.e-10),'independent certificate')
        # Numerical estimates of stationarity error at each actual returned optimum.
        fiterr=main[-1] if beta is trial else certificate(X,penalty,y,beta,Z,delta=DELTA,steps=1)[-1,0]
        solv+=fiterr
        move=Z@(beta-trial)
        check(np.abs(move).mean()<=min(main)+fiterr+1.e-10,'single-model bound')
        bounds.append(main);evals.append((Z@beta,Z@trial,move))
    diff,direct,move=[b-a for a,b in zip(*evals)]
    check(np.max(abs(diff-direct-move))<1.e-10,'decomposition')
    D=np.abs(diff).mean()/2
    D0=np.abs(direct).mean()/2
    actual=np.abs(move).mean()
    B=sum(bounds)
    check(actual<=min(B)+solv+1.e-10 and 2*abs(D-D0)<=actual+1.e-10,'combined bound')
    check(D0>0.,'undefined relative interval')
    stats=dict(D=D,D0=D0,actual=actual,ridge=B[0],refined=B[-1],
        ridge_ratio=B[0]/(2*D0),ratio=B[-1]/(2*D0),lower=max(0.,D0-B[-1]/2),
        upper=D0+B[-1]/2,max_relgrad=relgrad,max_cross_error=cross_err,solver_bound=solv)
    return stats,np.column_stack([z[0] for z in evals])

def main():
    check(sha(HERE/'PLAN.md')==(HERE/'PLAN.sha256').read_text().split()[0],'broken lock')
    check(DELTA==1.5,'Huber threshold')
    before=inputs()
    p=load();_,S,H,U,G,good=design(p)
    check(len(p.targets)==33 and len(list(BASE.glob('*_f1.npz')))==33,'archive count')
    with np.load(OPERATOR) as ds:geo0=ds['g']
    cases=[];controls=[]
    for k,(hole,ax,pair) in SPECS.items():
        ids=[mode_index(xy) for xy in pair]
        shapes=np.column_stack((U,G[:,ids]))
        original=S@shapes
        datasets=[]
        for t in p.targets:
            tr,te,_=split(p,k,t.fixed&good)
            datasets.append((t.meta,tr,te,t.y[tr]))
        fulltr=np.unique(np.concatenate([a for m,a,b,y in datasets]))
        fullte=np.unique(np.concatenate([b for m,a,b,y in datasets]))
        check(np.all(p.xyz[np.unique(p.q[fulltr]),ax]==(7 if k==1 else 5)),'training plane')
        for cm in OFFSETS:
            sig,ok,err,cancel,raw,geo,gram=forward(p,shapes,k,cm,good)
            gc.collect()
            check(np.all(geo[fulltr]*geo0[fulltr]>0) and np.all(raw[fulltr]*geo[fulltr]>0),'sign')
            check(np.all(ok[fullte]),'test screen')
            sigdiff=np.max(abs(sig[fullte]-original[fullte]))
            check(sigdiff<1.e-9,'test design changed')
            controls.append(dict(fold=k,cm=cm,hole=hole,axis='xy'[ax],idx0=ids[0],idx1=ids[1],
                training_union=len(fulltr),test_union=len(fullte),new_fail=int((~ok[fulltr]).sum()),
                new_sign_flips=int((geo[fulltr]*geo0[fulltr]<=0).sum()),
                min_cancel=cancel[fulltr].min(),max_halfspace_err=err[fulltr].max(),
                max_test_diff=sigdiff,jvp_gram_rel=gram,
                baseline_column_diff=np.max(abs(sig[good]-original[good])) if cm==0 else ''))
            if cm==0:check(controls[-1]['baseline_column_diff']<1.e-9,'baseline operator')
            for meta,tr,te,y in datasets:
                first,second=sig[tr,2:].T
                rel=np.linalg.norm(second-first)/np.linalg.norm(first)
                if not cm:check(rel<1.e-9,'unshifted symmetry')
                stats,pred=score(p,tr,te,y,sig,shapes,H)
                ref=''
                if not cm:
                    with np.load(BASE/(meta['survey']+f'_f{k}.npz')) as old:
                        check(np.array_equal(old['tr'],tr) and np.array_equal(old['te'],te),'archive support')
                        ref=np.max(abs(old['grid_pred'][:,ids]-pred))
                    check(ref<1.e-7,'baseline forecast')
                cases.append(dict(**meta,fold=k,cm=cm,ntr=len(tr),nte=len(te),
                    tr_hash=digest(tr),te_hash=digest(te),new_fail=int((~ok[tr]).sum()),
                    sig_rel=rel,**stats,baseline_prediction_diff=ref))
            print(k,cm,'cm:',controls[-1],flush=True)
    check(before==inputs(),'source or archive changed')
    table(HERE/'cases.csv',cases);table(HERE/'geometry.csv',controls)
    audit=verify_tables(HERE,write=True)
    report(HERE/'checks.json',dict(python=platform.python_version(),numpy=np.__version__,
        scipy=scipy.__version__,source_sha256_before_and_after=before,**audit))
    check(json.loads((HERE/'checks.json').read_text())['cases']==264,'audit')
    print(audit)

if __name__=='__main__':main()
