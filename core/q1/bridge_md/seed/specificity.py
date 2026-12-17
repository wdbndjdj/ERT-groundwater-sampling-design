"""Post-exploration source-location and time-scale challenges.

The injection screen position comes from the survey, not a maximizer of the
held-out score. Alternative centres are not exchangeable permutation replicates.
"""
import os
for name in ('MKL_NUM_THREADS','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS'):
    os.environ[name]='1'
import argparse,itertools,json
from concurrent.futures import ProcessPoolExecutor
from time import perf_counter
import numpy as np
from scipy.linalg import block_diag
from ertstudy import HERE,H,CFG,loadrows,writecsv,jdump,load_pairs,linear,scores,nuisance
from run_field import mask
from wet_controls import huber,modes,DELTA

C=json.loads((HERE/'configs/specificity.json').read_text(encoding='utf8'))
CENTRE=np.array(C['center'])
XYZ=np.array([[float(r[k]) for k in ('x_m','y_m','z_m')] for r in loadrows('identifiability/basis.csv')[:-1]])
ALT=np.array(list(itertools.product(C['grid_x'],C['grid_y'],C['grid_depth'])))
TARGETS=('event','scan')
NAMES={'common':1,'common_shallow':2,'add_screen':3,'add_west':4}
CLOCKS=('recorded','row_only','constant')
def shapes(loc):
    xx=(XYZ[:,None,:]-np.atleast_2d(loc)[None,:,:])/np.array(C['width'])[None,None,:]
    G=np.exp(-.5*(xx*xx).sum(axis=2))
    return np.vstack([G/G.max(0),np.zeros(G.shape[1])])

def fit(x,y,h,delta):
    scale=DELTA/delta
    v,d=huber(x,y*scale,h)
    return v/scale,d['relative_grad_inf']

def clocks(p,e,tr,clock,br):
    if clock=='event':return np.ones(len(p.keys))
    med=np.median(p.dt[e,br])
    if clock=='recorded':return p.dt[e]/med
    if clock=='constant':return np.ones(len(p.keys))
    if clock=='row_only':
        x=p.rid[e,tr].ravel();z=p.t[e,tr].ravel();i=np.argsort(x)
        est=np.interp(p.rid[e],x[i],z[i])
        return (est[:,1]-est[:,0])/med
    raise ValueError(clock)

def tasks(spec):
    p,lin,U,G,X,Xg=_vars
    e,target=spec
    vv,br=mask(p,lin,e);f=p.folds['strict_fold']
    y=(p.mean[e+1]-p.mean[e-1]) if target=='event' else p.diff[e]
    delta=C[target+'_delta'];lam=C[target+'_lambda']
    N,PN=nuisance(p,e);rows=[];preds=[]
    alt_m=np.empty((len(ALT),5,3));hi=0.
    p0=U[:,:2].T@H@U[:,:2];cross=U[:,:2].T@H@G;ps=(G*(H@G)).sum(0)
    for k in range(1,6):
        tr=np.flatnonzero(vv&(f!=k));te=np.flatnonzero(vv&(f==k));brtr=br&(f!=k)
        meta=dict(epoch=f't{e:02d}',target=target,fold=k)
        collect={}
        for clock in (['event'] if target=='event' else CLOCKS):
            s=clocks(p,e,tr,clock,brtr)
            for use_order in (False,True):
                for name,n in NAMES.items():
                    A=X[:,:n]*s[:,None];P=lam*U[:,:n].T@H@U[:,:n]
                    if use_order:
                        A=np.column_stack([A,N]);P=block_diag(P,PN)
                    v,rel=fit(A[tr],y[tr],P,delta);hi=max(hi,rel)
                    z=A[te]@v
                    rows.append(dict(**meta,clock=clock,order=int(use_order),model=name,
                        **scores(y[te],z),common=v[0],shallow=v[1] if n>=2 else '',
                        screen=v[2] if n>=3 else '',west=v[3] if n>=4 else '',rel_grad=rel))
                    if clock in ('event','recorded'):collect[('with_order_' if use_order else '')+name]=z
        preds.extend(dict(**meta,pair_key=p.keys[j],observed=y[j],**{kk:z[ii] for kk,z in collect.items()}) for ii,j in enumerate(te))
        s=clocks(p,e,tr,'event' if target=='event' else 'recorded',brtr)
        # Exact same three-parameter fitting problem at every decoy.
        P=np.empty((3,3));P[:2,:2]=p0
        A=np.empty((len(y),3));A[:,:2]=X[:,:2]*s[:,None]
        for j in range(len(ALT)):
            P[:2,2]=P[2,:2]=cross[:,j];P[2,2]=ps[j]
            A[:,2]=Xg[:,j]*s
            v,rel=fit(A[tr],y[tr],lam*P,delta);hi=max(hi,rel)
            err=abs(A[te]@v-y[te])
            alt_m[j,k-1]=np.median(err),np.mean(err),v[2]
    decoys=[]
    for centre,vals in zip(ALT,alt_m):
        a=vals.mean(0)
        decoys.append(dict(epoch=f't{e:02d}',target=target,x=centre[0],y=centre[1],z=centre[2],
            distance_xy=np.linalg.norm(centre[:2]-CENTRE[:2]),mdae=a[0],mae=a[1],screen_coef=a[2],
            **{f'fold{k+1}_mdae':vals[k,0] for k in range(5)}))
    print('t%02d'%e,target,'all',len(ALT),'locations; max relative gradient',hi,flush=True)
    return rows,preds,decoys,hi

def init(p,lin):
    global _vars
    U=modes();G=shapes(ALT)
    assert np.allclose(U[:,2],shapes(CENTRE)[:,0],rtol=1e-9,atol=1e-15)
    _vars=p,lin,U,G,lin.S@U,lin.S@G

def main(workers):
    t=perf_counter();p=load_pairs();lin=linear(p)
    specs=list(itertools.product(CFG['bracketed'],TARGETS))
    with ProcessPoolExecutor(max_workers=workers,initializer=init,initargs=(p,lin)) as pool:
        all_=list(pool.map(tasks,specs))
    rows,pred,alt=([r for sub in (a[i] for a in all_) for r in sub] for i in range(3))
    writecsv('specificity/folds.csv',rows);writecsv('specificity/heldout.csv',pred);writecsv('specificity/decoys.csv',alt)
    means=[];ranks=[]
    wet=loadrows('wet_controls/scores.csv');mismatch=[]
    for e,target in specs:
        ep=f't{e:02d}'
        for clock in (('event',) if target=='event' else CLOCKS):
            for order in (0,1):
                for name,n in NAMES.items():
                    meta=dict(epoch=ep,target=target,clock=clock,order=order,model=name)
                    sub=[r for r in rows if all(r[k]==v for k,v in meta.items())]
                    assert len(sub)==5
                    summary=dict(**meta,n=sum(r['n'] for r in sub),
                        **{k:float(np.mean([r[k] for r in sub])) for k in ('mdae','mae','rmse','p90','hit')})
                    for j,coef in enumerate(('common','shallow','screen','west')):
                        summary[coef+'_median']=np.median([r[coef] for r in sub]) if j<n else ''
                    means.append(summary)
                    if target=='event' and order==0 and e in CFG['focal']:
                        w=next(r for r in wet if r['variant']=='primary' and r['epoch']==ep and r['model']==name)
                        mismatch.extend(abs(summary[k]-float(w[k])) for k in ('mdae','mae','rmse'))
        act=next(r for r in means if r['epoch']==ep and r['target']==target and r['order']==0 and r['model']=='add_screen')
        null=next(r for r in means if r['epoch']==ep and r['target']==target and r['order']==0 and r['model']=='common_shallow')
        centers=[r for r in alt if r['target']==target and r['epoch']==ep]
        for label,sub in [('same_depth',[r for r in centers if r['z']==CENTRE[2]]),
                           ('far_same_depth',[r for r in centers if r['z']==CENTRE[2] and r['distance_xy']>=3.]),
                           ('all_depths',centers)]:
            best=min(sub,key=lambda r:r['mdae'])
            ranks.append(dict(epoch=ep,target=target,group=label,n_decoys=len(sub),actual_mdae=act['mdae'],
                null_mdae=null['mdae'],screen_improvement=1.-act['mdae']/null['mdae'],
                n_decoys_better=sum(r['mdae']<act['mdae'] for r in sub),n_decoys_better_mae=sum(r['mae']<act['mae'] for r in sub),
                best_mdae=best['mdae'],best_x=best['x'],best_y=best['y'],best_z=best['z']))
    assert max(mismatch)<1.e-7
    writecsv('specificity/means.csv',means);writecsv('specificity/ranks.csv',ranks)
    jdump('specificity/checks.json',dict(decoy_positions=len(ALT),decoy_fits=len(alt)*5,original_fits=len(rows),
                  heldout_rows=len(pred),max_rel_grad=max(a[3] for a in all_),max_wet_error=float(max(mismatch)),
                  note='Mechanical source translation comparison. Not a permutation p-value; alternate depths are not vertical resolution estimates.'))
    print('Done in %.1fs'%(perf_counter()-t))

if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--workers',type=int,default=4)
    main(a.parse_args().workers)
