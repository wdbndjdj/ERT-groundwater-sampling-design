"""Post-exploration cross-survey challenge: combine electrode, mask and location controls."""
from __future__ import annotations
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'): os.environ[k]='1'
import argparse, json, itertools, time
from concurrent.futures import ProcessPoolExecutor
from collections import defaultdict
import numpy as np
from scipy.linalg import block_diag,helmert
from ertstudy import HERE, H, load_pairs, loadrows, linear, writecsv, jdump, scores, nuisance
from run_field import mask
from specificity import ALT,CENTRE,shapes,modes
from wet_controls import huber,RIDGE
C=json.loads((HERE/'configs/nuisance.json').read_text(encoding='utf8'))
PFX='nuisance/'
NAMES=('base','screen','electrode_distance','centroid_distance')

def covariates(p,e,tr,block):
    """Do not duplicate the uniform mode with an intercept. Center only on training support."""
    if block=='none':return np.empty((len(p.keys),0)),np.empty((0,0))
    X=nuisance(p,e)[0][:,1:6]
    X=X-X[tr].mean(0)
    P=C['order_precision']*np.eye(X.shape[1])
    if block=='order':return X,P
    reg=float(block.split('_')[1])
    active=np.unique(p.abmn[tr])
    E=np.zeros((len(p.keys),len(p.xy)))
    E[np.arange(len(E))[:,None],p.abmn]=.25
    E=E[:,active]@helmert(len(active)).T
    return np.column_stack((X,E)),block_diag(P,np.eye(E.shape[1])*reg)

def prox(p):
    xy=p.xy[p.abmn]
    def response(x):
        return np.exp(-.5*np.sum(((x-CENTRE[:2])/C['horizontal_sd_m'])**2,axis=-1))
    return np.column_stack((response(xy).mean(1),response(xy.mean(1))))

def match(A,Q,tr):
    """Kernel residuals match the screen's training norm and keep its base projection."""
    W=A[:,:2]
    z=np.column_stack((A[:,2],Q))
    coeff=np.linalg.lstsq(W[tr],z[tr],rcond=None)[0]
    residual=z-W@coeff
    size=np.linalg.norm(residual[tr],axis=0)
    assert min(size)>1e-9
    X=(W@coeff[:,0,None]) + residual*(size[0]/size)
    assert np.allclose(X[:,0],A[:,2],atol=1e-12)
    assert np.allclose(np.linalg.norm(X[tr],axis=0),np.linalg.norm(X[tr,0]),atol=1e-9)
    return X

def prep(p,l):
    global _B
    U=modes()[:,:3]
    G=shapes(ALT)
    assert np.allclose(U[:,2],shapes(CENTRE)[:,0],atol=1.e-11)
    _B=p,l,U,l.S@U,prox(p),G,l.S@G,RIDGE*U.T@H@G,RIDGE*np.sum((H@G)*G,axis=0)

def one(job):
    e,k=job
    p,l,U,A,Q,G,XG,cross,diag=_B
    f=p.folds['strict_fold']
    blind=np.unique(p.abmn[f==k])
    y=p.mean[e+1]-p.mean[e-1]
    results=[];alts=[];pred=[];projections=[];plans=C['joint_decoy']
    for ms,valid in zip(C['masks'],mask(p,l,e),strict=True):
        for spec in C['splits']:
            train=valid&(f!=k)
            if spec=='purged': train &= ~np.isin(p.abmn,blind).any(axis=1)
            tr=np.flatnonzero(train);te=np.flatnonzero(valid&(f==k))
            nshared=len(np.intersect1d(p.abmn[te],p.abmn[tr]))
            if spec=='purged': assert nshared==0
            assert len(tr)>0 and len(te)>0 and np.isfinite(y[np.r_[tr,te]]).all()
            local=match(A,Q,tr)
            for block in C['blocks']:
                N,PN=covariates(p,e,tr,block)
                meta=dict(epoch=f't{e:02d}',mask=ms,split=spec,block=block,fold=k)
                joint=(ms==plans['mask'] and spec==plans['split'] and block==plans['block'])
                if joint: assert not N[te,5:].any()
                Z=np.column_stack((A,N))
                P=block_diag(RIDGE*U.T@H@U,PN)
                curves={}
                for j,model in enumerate(NAMES):
                    if j==0:
                        idx=np.r_[0:2,3:Z.shape[1]]
                        X=Z[:,idx];h=P[np.ix_(idx,idx)]
                    else:
                        Z[:,2]=local[:,j-1]
                        X=Z;h=P
                    theta,d=huber(X[tr],y[tr],h)
                    pr=X[te]@theta
                    curves[model]=pr
                    results.append(dict(**meta,n_train=len(tr),n_shared=nshared,model=model,**scores(y[te],pr),
                             local_coef=theta[2] if j else '',relgrad=d['relative_grad_inf']))
                if not joint: continue
                # Matching before nuisance adjustment does not imply equal conditional information.
                L=local[tr];W=A[tr,:2];Zfull=np.column_stack((W,N[tr]))
                rem=lambda B:np.linalg.norm(L-B@np.linalg.lstsq(B,L,rcond=None)[0],axis=0)
                initial,final=rem(W),rem(Zfull)
                assert final[1]/initial[1]<1.e-9
                for col in range(3):
                    projections.append(dict(**meta,model=NAMES[col+1],norm_base=initial[col],
                                      norm_after_nuisance=final[col],fraction=final[col]/initial[col]))
                for j,i in enumerate(te):
                    pred.append(dict(epoch=meta['epoch'],fold=k,pair_key=p.keys[i],observed=y[i],
                       **{name:v[j] for name,v in curves.items()}))
                assert len(ALT)==plans['n_translations']
                trX=Z[tr];teX=Z[te];tr_y=y[tr]
                for i,xyz in enumerate(ALT):
                    trX[:,2]=XG[tr,i];teX[:,2]=XG[te,i]
                    P[:2,2]=P[2,:2]=cross[:2,i]
                    P[2,2]=diag[i]
                    theta,d=huber(trX,tr_y,P)
                    r=teX@theta-y[te]
                    alts.append((np.median(abs(r)),np.mean(abs(r)),theta[2],d['relative_grad_inf']))
    print(f"nuisance: t{e:02d} fold {k}, {len(results)} scores, {len(alts)} translations",flush=True)
    return results,np.array(alts),pred,projections

def main(workers=4):
    tic=time.perf_counter()
    p=load_pairs();l=linear(p);J=C['joint_decoy']
    jobs=list(itertools.product(C['epochs'],range(1,6)))
    with ProcessPoolExecutor(max_workers=workers,initializer=prep,initargs=(p,l)) as pool:
        vals=list(pool.map(one,jobs))
    scores1=[r for a in vals for r in a[0]]
    preds=[r for a in vals for r in a[2]]
    writecsv(PFX+'projected.csv',[r for a in vals for r in a[3]])
    writecsv(PFX+'folds.csv',scores1);writecsv(PFX+'heldout.csv',preds)
    groups=defaultdict(list)
    for r in scores1:groups[tuple(r[k] for k in ('epoch','mask','split','block','model'))].append(r)
    means=[];maxdiff=0.;rank=[];decoys=[]
    ref=loadrows('purge/scores.csv')
    for (ep,ms,sp,b,model),g in groups.items():
        assert [r['fold'] for r in g]==list(range(1,6))
        bg=groups[ep,ms,sp,b,'base']
        base=np.mean([r['mdae'] for r in bg])
        mean={m:float(np.mean([r[m] for r in g])) for m in ('mdae','mae','rmse','p90','hit')}
        means.append(dict(epoch=ep,mask=ms,split=sp,block=b,model=model,n_total=sum(r['n'] for r in g),
                          **mean,gain_pct=100*(1-mean['mdae']/base),
                          wins=sum(r['mdae']<z['mdae'] for r,z in zip(g,bg,strict=True)),
                          median_coef=np.median([r['local_coef'] for r in g]) if model!='base' else ''))
        if b=='none' and ms=='three_scans' and model in ('base','screen'):
            wanted={'base':'common_shallow','screen':'add_screen'}[model]
            row=next(r for r in ref if r['target']!='D' and r['scheme']==sp and r['epoch']==ep and r['model']==wanted)
            maxdiff=max(maxdiff,max(abs(float(row[k])-mean[k]) for k in mean))
        if model!='screen' or (ms,sp,b)!=(J['mask'],J['split'],J['block']): continue
        arr=np.stack([v[1] for job,v in zip(jobs,vals,strict=True) if job[0]==int(ep[1:])])
        assert arr.shape==(5,len(ALT),4)
        for j,xyz in enumerate(ALT):
            decoys.append(dict(epoch=ep,x=xyz[0],y=xyz[1],z=xyz[2],mdae=arr[:,j,0].mean(),mae=arr[:,j,1].mean(),
                    mean_coef=arr[:,j,2].mean(),relgrad=arr[:,j,3].max(),**{f'fold{i+1}':arr[i,j,0] for i in range(5)}))
        sd=ALT[:,2]==CENTRE[2]
        for name,cond in (('all_depths',np.ones(len(ALT),bool)),('same_depth',sd),
                   ('far_same_depth',sd&(np.linalg.norm(ALT[:,:2]-CENTRE[:2],axis=1)>=3.))):
            av=arr[:,cond,:2].mean(0);best=int(np.argmin(av[:,0]));x=ALT[cond][best]
            rank.append(dict(epoch=ep,group=name,n=int(cond.sum()),actual_mdae=mean['mdae'],
                  n_better=int((av[:,0]<mean['mdae']).sum()),n_better_mae=int((av[:,1]<mean['mae']).sum()),
                  best_x=x[0],best_y=x[1],best_z=x[2],best_mdae=av[best,0]))
    assert maxdiff<1e-7
    assert len(scores1)==800 and len(means)==160 and len(rank)==6
    assert len(preds)==len({(r['epoch'],r['pair_key']) for r in preds})
    high=max([r['relgrad'] for r in decoys+scores1]);assert high<=1.e-8
    for name,data in [('means',means),('ranks',rank),('decoys',decoys)]:writecsv(PFX+name+'.csv',data)
    jdump(PFX+'checks.json',dict(n_fold_scores=len(scores1),n_heldout_joint=len(preds),n_decoy_fits=5*len(decoys),
        max_relgrad=high,max_repeat_score_difference=maxdiff,max_purged_overlap=max(r['n_shared'] for r in scores1 if r['split']=='purged')))
    print('Nuisance check PASS',round(time.perf_counter()-tic,2),'s',flush=True)
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--workers',type=int,default=4)
    main(parser.parse_args().workers)
