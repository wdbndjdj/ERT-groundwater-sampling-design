"""Out-of-dipole (and secondary spatial/hash) tests of signed asynchronous closure.

No target response is used to populate the B-family. Conditional same-key predictors
are kept in a separate table. All folds are frozen using geometry only.
"""
import os
for name in ('MKL_NUM_THREADS','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS'):
    os.environ[name]='1'
import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from time import perf_counter
from types import SimpleNamespace
import numpy as np
import scipy.linalg as la
from ertstudy import (HERE,CFG,H,load_pairs,linear,robustfit,nuisance,scores,report_mask,writecsv,jdump)

def bracket(p,e):
    """Instantaneous secant over adjacent epochs, time in recorded hours."""
    if e not in CFG['bracketed']: raise ValueError('Cannot bracket across acquisition settings')
    if not np.all(p.settings[e-1:e+2]==p.settings[e,0,0]): raise ValueError('Acquisition setting changed')
    return (p.mean[e+1]-p.mean[e-1])/(p.tm[e+1]-p.tm[e-1])

def predictors(p,lin,e,train,br_train,q=None,*,ridge=.2,controls=True):
    """No access to withheld responses; timestamps and full known geometry are public.

    train = eligible training target pairs; br_train = eligible training reference
    pairs (does not require target quality). q optional, in units 100 ln.
    """
    d=p.diff[e] if q is None else q
    dt=p.dt[e]
    s0=np.median(dt[br_train]); s=dt/s0
    X=lin.S
    A=s[:,None]*X
    B,PB=nuisance(p,e)
    slopes=bracket(p,e)
    bal=slopes*dt
    hs=ridge*H
    hc=la.block_diag(hs,PB)
    C=np.column_stack([A,B])
    beta=lambda x,y,reg,sel=train: robustfit(x[sel],y[sel],reg,delta=CFG['temporal_huber_floor'])
    # Cross-frame information only: extrapolation is deliberately NOT claimed.
    v=beta(A,bal,hs,br_train)
    t=beta(A,d,hs)
    null=np.zeros_like(s)
    mean=dt*np.median(slopes[br_train])
    out={'zero':null,'B_common':mean,'B_physics':A@v,
         'T_offset':null+np.median(d[train]),'T_common':dt*np.median(d[train]/dt[train]),
         'T_order':B@beta(B,d,PB),'T_physics':A@t,
         'T_joint':C@beta(C,d,hc),'BT_anchor':A@v+C@beta(C,d-A@v,hc)}
    # Strong nonphysical baseline: allow a survey-wide linear drift as well as order.
    N=np.column_stack([B,s]); PN=la.block_diag(PB,np.array([[.001]]))
    out['T_order_gain']=N@beta(N,d,PN)
    if controls:
        rng=np.random.default_rng(CFG['time_seed']+e)
        fake=dt[rng.permutation(len(dt))]
        out.update({
            'B_reverse':-out['B_physics'],
            'B_fixed':X@v,
            'B_permuted':(fake/s0)*(X@v),
            'B_common_fixed':null+np.median(slopes[br_train])*s0,
            'T_no_lag':X@beta(X,d,hs),
            'T_no_lag_joint':np.column_stack([X,B])@beta(np.column_stack([X,B]),d,hc),
        })
    return out

def mask(p,lin,e,extra=None):
    geom=lin.ok.copy()
    if extra is not None:geom &= extra
    br=geom & p.ok[e-1] & p.ok[e+1]
    return br & p.ok[e],br

def evaluate(p,lin,e,fold='strict_fold',extra=None,*,ridge=.2,controls=True):
    valid,br=mask(p,lin,e,extra)
    f=p.folds[fold]
    store={}
    rows=[]
    for k in range(1,6):
        train=valid&(f!=k); test=valid&(f==k)
        pp=predictors(p,lin,e,train,br&(f!=k),ridge=ridge,controls=controls)
        for model,pred in pp.items():
            if model not in store:store[model]=np.full(len(p.keys),np.nan)
            store[model][test]=pred[test]
            rows.append({'epoch':f't{e:02d}','scheme':fold,'fold':k,'model':model,
                         'n_train':int((br&(f!=k)).sum() if model.startswith('B_') else train.sum()),
                         **scores(p.diff[e,test],pred[test])})
    for a in store.values():assert np.array_equal(np.isfinite(a),valid)
    return valid,store,rows

def avgrows(rows,group=('epoch','scheme','model')):
    groups=defaultdict(list)
    for r in rows:groups[tuple(r[k] for k in group)].append(r)
    output=[]
    for key,g in groups.items():
        if len(g)!=5:raise ValueError((key,len(g)))
        output.append({**dict(zip(group,key)),'n_total':sum(x['n'] for x in g),
            **{k:float(np.mean([x[k] for x in g])) for k in ['mdae','mae','rmse','bias','p90','hit']}})
    return output

def cond(p,lin,e,valid,store):
    """Conditional on the SAME KEY at other epochs, *not* a pure holdout."""
    out=[];s=bracket(p,e);dt=p.dt[e]
    for ref in [0]+CFG['conditional_refs'][str(e)]:
        sel=valid.copy()
        if ref:sel &= p.ok[ref]
        baseline=p.diff[ref] if ref else np.zeros(len(dt))
        f=p.folds['strict_fold']
        for k in range(1,6):
            test=sel&(f==k);tr=sel&(f!=k)
            for name,add in (('ref_only',np.zeros(len(dt))),('common',store['B_common']),
                             ('B_physics',store['B_physics']),('same_key',dt*s),
                             ('same_key_reverse',-dt*s),('same_key_fixed',np.median(dt[tr])*s)):
                out.append(dict(epoch=f't{e:02d}',reference=f't{ref:02d}' if ref else 'zero',
                    fold=k,model=name,**scores(p.diff[e,test],baseline[test]+add[test])))
    return out

def run_epoch(e):
    p,lin,twin=_P,_L,_T
    f=p.folds['strict_fold']
    valid,store,strict=evaluate(p,lin,e)
    folds=strict.copy()
    cr=cond(p,lin,e,valid,store)
    comparisons=[]
    if e in CFG['focal']:
        for scheme in ('group_fold','spatial_fold'):
            folds.extend(evaluate(p,lin,e,scheme,controls=False)[2])
        # mesh, regularization and QC sensitivities use identical rows within each contrast.
        for tag,model,extra,ridge in [('coarse_common',lin,twin.ok,.2),('fine_common',twin,lin.ok,.2),
                    ('penalty_x0.25',lin,None,.05),('penalty_x4',lin,None,.8),
                    ('raw_error_10pct',lin,lin.err<=.10,.2),('high_signal',lin,
                     (np.min(np.abs(p.vol[e-1:e+2]),axis=(0,2))>=5)&(np.min(p.cur[e-1:e+2],axis=(0,2))>=5),.2)]:
            rows=evaluate(p,model,e,extra=extra,ridge=ridge,controls=False)[2]
            for r in avgrows(rows): comparisons.append({'sensitivity':tag,**r})
    preds=[]
    for j in np.where(valid)[0]:
        preds.append(dict(epoch=f't{e:02d}',pair_key=p.keys[j],strict_fold=f[j],component=p.components[j],
           early_id=int(p.rid[e,j,0]),late_id=int(p.rid[e,j,1]),lag_min=int(round(60*p.dt[e,j])),
           observed=p.diff[e,j],**{k:float(v[j]) for k,v in store.items()}))
    return folds,preds,cr,comparisons

def init(p,lin,twin):
    global _P,_L,_T
    _P,_L,_T=p,lin,twin

def main(workers=4):
    t=perf_counter()
    p=load_pairs(); lin=linear(p);twin=linear(p,'fine_grid')
    report_mask(p,lin)
    with ProcessPoolExecutor(max_workers=workers,initializer=init,initargs=(p,lin,twin)) as pool:
        batches=list(pool.map(run_epoch,CFG['bracketed']))
    rows,preds,cr,sens=([r for batch in group for r in batch] for group in zip(*batches))
    writecsv('results/field_folds.csv',rows)
    writecsv('results/field_predictions.csv',preds)
    writecsv('results/field_means.csv',avgrows(rows))
    writecsv('results/field_sensitivity.csv',sens)
    writecsv('results/conditional_folds.csv',cr)
    writecsv('results/conditional_means.csv',avgrows(cr,('epoch','reference','model')))
    jdump('results/field_design.json',{'primary':list(CFG['focal']),'strict_prediction_rows':len(preds),
            'n_raw_simple':len(p.keys),'base_mesh_cells':lin.cells,'fine_mesh_cells':twin.cells,
            'mask_pde_base':int(lin.ok.sum()),'mask_pde_fine':int(twin.ok.sum()),
            'units':'100*ln(abs(Rlate)/abs(Rearly)); not percent',
            'summary':'within-fold median absolute error, then equal-weight mean over five folds',
            'training':'B models: only adjacent epochs of training keys; T: target epoch of training keys; BT: both. Conditional scores are stored separately.'})
    for r in avgrows(rows):
        if r['epoch'] in ('t03','t09') and r['scheme']=='strict_fold':
            print(r['epoch'],r['n_total'],r['model'],round(r['mdae'],5),round(r['mae'],5))
    print(f'{len(preds)} out-of-fold predictions; {perf_counter()-t:.2f}s, workers={workers}')

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--workers',type=int,default=4)
    main(ap.parse_args().workers)
