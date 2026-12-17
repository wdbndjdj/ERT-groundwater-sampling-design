"""Recover Maryland joint-comparison OOF forecasts, with no change to the old analysis.

Run: python -B recover.py --workers 3
Default source: ../../ert_stage2; override via ERT_STUDY_ROOT. Files written here only.
"""
import os, sys
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[key]='1'
sys.dont_write_bytecode=True
from pathlib import Path
HERE=Path(__file__).resolve().parent
ROOT=Path(os.getenv('ERT_STUDY_ROOT',str(HERE.parents[1]/'ert_stage2'))).resolve()
sys.path.insert(0,str(ROOT))
import argparse,csv,json,hashlib
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.linalg import block_diag
from ertstudy import H,load_pairs,loadrows,linear,scores
from wet_controls import huber,RIDGE,modes
from nuisance_check import covariates,C as PARAMS
from specificity import CENTRE,ALT,shapes
PRED=HERE/'predictions'


def rows(path,recs):
    with path.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(recs[0]),lineterminator='\n')
        w.writeheader();w.writerows(recs)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def setup(p,l):
    global raw
    U=modes()[:,:3]
    G=shapes(ALT)
    raw=p,l,U,l.S@U,l.S@G,RIDGE*U.T@H@G,RIDGE*np.sum((H@G)*G,axis=0)


def fit_stack(X,train_y,P,tr,te,Zlocal,cross,diag):
    """Only training responses are passed in. Final column stack: well then alternatives."""
    it=np.r_[0:2,3:X.shape[1]]
    bt,db=huber(X[tr][:,it],train_y,P[np.ix_(it,it)])
    base=X[te][:,it]@bt
    A=X[tr].copy();B=X[te].copy()
    beta=np.empty((X.shape[1],len(ALT)+1))
    pred=np.empty((len(te),len(ALT)+1))
    grad=[db['relative_grad_inf']]
    for j in range(len(ALT)+1):
        if j>0:
            A[:,2]=Zlocal[tr,j-1]; B[:,2]=Zlocal[te,j-1]
            P[:2,2]=P[2,:2]=cross[:2,j-1]
            P[2,2]=diag[j-1]
        b,d=huber(A,train_y,P)
        beta[:,j]=b
        pred[:,j]=B@b
        grad.append(d['relative_grad_inf'])
    return base,bt,beta,pred,np.asarray(grad)


def job(args):
    e,k=args
    p,l,U,A,XG,cross,diag=raw
    f=p.folds['strict_fold']
    ok=l.ok&p.ok[e-1]&p.ok[e+1]
    blocked=np.unique(p.abmn[f==k])
    tr=np.flatnonzero(ok&(f!=k)&~np.isin(p.abmn,blocked).any(axis=1))
    te=np.flatnonzero(ok&(f==k))
    assert not np.intersect1d(p.abmn[tr],p.abmn[te]).size
    N,R=covariates(p,e,tr,'inc_1.2')
    assert not np.any(N[te,5:])
    X=np.column_stack((A,N))
    P=block_diag(RIDGE*U.T@H@U,R)
    ytr=p.mean[e+1,tr]-p.mean[e-1,tr]
    base,b0,b,yhat,grad=fit_stack(X,ytr,P,tr,te,XG,cross,diag)
    assert np.max(grad)<1e-8
    # Evaluate only after all predictions are frozen.
    y=p.mean[e+1,te]-p.mean[e-1,te]
    W=np.column_stack((A[te,:2],N[te,:5]))
    idx=np.r_[0:2,3:8]
    pred0=W@b[idx,:]+np.column_stack((A[te,2],XG[te]))*b[2,:]
    err=max(np.max(abs(yhat-pred0)),np.max(abs(base-W@b0[:7])))
    assert err<1e-9
    out=PRED/f't{e:02d}_f{k}.npz'
    np.savez_compressed(out,keys=p.keys[te],train_keys=p.keys[tr],indices=te,train_indices=tr,
        abmn=p.abmn[te]+1,y=y,base=base,well=yhat[:,0],alt=yhat[:,1:],xyz=ALT,
        centre=CENTRE,well_coef=b[2,0],alt_coef=b[2,1:],beta=b,beta0=b0,W=W,
        active_train_electrodes=np.unique(p.abmn[tr])+1,blocked_ids=blocked+1,
        early_dipoles=p.early[te,:2]+1,gradient=grad)
    print(f'Frozen {out.name}: {len(tr)}/{len(te)} keys; max gradient {max(grad):.4g}',flush=True)
    return dict(epoch=f't{e:02d}',fold=k,n_train=len(tr),n_test=len(te),max_grad=max(grad),
                max_rebuild_error=err,sha256=digest(out))


def verify():
    previous=loadrows('nuisance/decoys.csv')
    old_folds=loadrows('nuisance/folds.csv')
    withheld=loadrows('nuisance/heldout.csv')
    maxerr={}
    def check(key,a,b,tol=1.e-7):
        diff=np.max(np.abs(np.asarray(a)-np.asarray(b)))
        maxerr[key]=float(max(maxerr.get(key,0.),diff))
        if not diff<tol:raise AssertionError((key,diff))
    for ep in ('t03','t09'):
        old=[r for r in previous if r['epoch']==ep]
        assert len(old)==len(ALT)==728
        check('coordinates',ALT,[[float(r[c]) for c in 'xyz'] for r in old])
        mds=[];mas=[];coefs=[];seen=set()
        for k in range(1,6):
            with np.load(PRED/f'{ep}_f{k}.npz',allow_pickle=False) as f:
                gold=[r for r in withheld if (r['epoch'],int(r['fold']))==(ep,k)]
                assert list(f['keys'])==[r['pair_key'] for r in gold]
                assert not seen.intersection(f['keys']);seen.update(f['keys'])
                for ours,prev in [('well','screen'),('base','base'),('y','observed')]:
                    check('per_key_'+ours,f[ours],[float(r[prev]) for r in gold])
                for model,ours in [('screen','well'),('base','base')]:
                    ref=next(r for r in old_folds if (r['epoch'],int(r['fold']),r['mask'],r['split'],r['block'],r['model'])==
                      (ep,k,'endpoints','purged','inc_1.2',model))
                    for name,x in scores(f['y'],f[ours]).items():check('fold_'+name,x,float(ref[name]))
                err=abs(f['alt']-f['y'][:,None])
                mds.append(np.median(err,axis=0));mas.append(err.mean(axis=0));coefs.append(f['alt_coef'])
                check('translated_per_fold_mdae',mds[-1],[float(r[f'fold{k}']) for r in old])
        for field,ar in [('mdae',mds),('mae',mas),('mean_coef',coefs)]:
            check('translated_'+field,np.mean(ar,axis=0),[float(r[field]) for r in old])
    return maxerr


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--workers',type=int,choices=(1,2,3),default=2)
    ap.add_argument('--check',action='store_true')
    arg=ap.parse_args()
    if arg.check:
        print(json.dumps(verify(),indent=2));return
    assert PARAMS['joint_decoy']==dict(mask='endpoints',split='purged',block='inc_1.2',n_translations=728)
    PRED.mkdir(exist_ok=True)
    p=load_pairs()
    l=linear(p)
    np.savez_compressed(PRED/'design.npz',keys=p.keys,abmn=p.abmn+1,xy=p.xy,ok=l.ok,geometric=p.good_g,
        S=l.S,source=shapes(CENTRE)[:,0],alternatives=shapes(ALT),xyz=ALT,centre=CENTRE,
        strict_fold=p.folds['strict_fold'],row_number=p.rid[3])
    jobs=[(e,k) for e in (3,9) for k in range(1,6)]
    if arg.workers>1:
        with ProcessPoolExecutor(max_workers=arg.workers,initializer=setup,initargs=(p,l)) as pool:
            recs=list(pool.map(job,jobs))
    else:
        setup(p,l);recs=list(map(job,jobs))
    rows(PRED/'manifest.csv',recs)
    diffs=verify()
    result=dict(differences=diffs,n_test_rows=sum(r['n_test'] for r in recs),
      n_translated_forecasts=sum(r['n_test'] for r in recs)*len(ALT),max_gradient=max(r['max_grad'] for r in recs),
      design_sha256=digest(PRED/'design.npz'))
    (PRED/'audit.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
