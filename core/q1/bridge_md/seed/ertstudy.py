"""Shared data and deterministic small-matrix solvers for the S2 study.

R = (Vp in mV)/(In in mA), with polarity corrected by the ingestion module.
Application of any threshold is explicit: the raw, rejected rows remain archived.
"""
from __future__ import annotations
import csv, json, math
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import scipy.linalg as la
from scipy import sparse
from dc3d import DC3D, make_grid, halfspace_resistance

HERE=Path(__file__).resolve().parent
OUT=HERE/'results'
CFG=json.loads((HERE/'configs/study.json').read_text(encoding='utf-8'))
REF=CFG['stationary_rho']

def loadrows(file):
    with open(HERE/file,encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

def writecsv(file,rows):
    file=HERE/file
    file.parent.mkdir(exist_ok=True,parents=True)
    it=iter(rows); first=next(it)
    with open(file,'w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(first),lineterminator='\n')
        w.writeheader(); w.writerow(first);w.writerows(it)

def jdump(file,obj):
    file=HERE/file
    file.parent.mkdir(exist_ok=True,parents=True)
    file.write_text(json.dumps(obj,indent=2,ensure_ascii=False,allow_nan=False,default=lambda a:a.tolist())+'\n',encoding='utf8')

def ffloat(z):
    return float(z) if z else float('nan')

def load_pairs():
    """Preserve all repeated surveys aligned on sorted dipoles, never on outcome."""
    electrodes=loadrows('data/derived/electrodes.csv')
    assert [int(r['electrode_id']) for r in electrodes]==list(range(1,97))
    xy=np.array([[float(r['x_m']),float(r['y_m'])] for r in electrodes])
    klist=[r for r in loadrows('split_audit/pair_folds.csv') if r['pair_class']=='simple']
    keys=np.array([r['pair_key'] for r in klist])
    assert len(keys)==2347
    index={k:i for i,k in enumerate(keys)}
    folds={f:np.array([int(r[f]) for r in klist]) for f in ('strict_fold','group_fold','spatial_fold')}
    abmn=np.array([[int(n)-1 for n in k.replace('|','-').split('-')] for k in keys])
    # Epoch zero deliberately never filled. Axis 2 will be early/late (not F/R).
    data=np.full((14,len(keys),2,7),np.nan)
    with (HERE/'data/derived/observations.csv').open(encoding='utf8',newline='') as f:
        for row in csv.DictReader(f):
            ep=int(row['epoch'][1:])
            if ep>13 or row['pair_key'] not in index: continue
            ii=index[row['pair_key']]; dr=int(row['direction']=='R')
            assert not np.isfinite(data[ep,ii,dr,0])
            data[ep,ii,dr]=[int(row['row_id']),float(row['elapsed_min'])/60,
                ffloat(row['r_canonical_ohm']),float(row['in_ma']),float(row['vp_mv']),
                float(row['time_setting']),dr]
    assert np.isfinite(data[1:,:,:,0:2]).all()
    swap=data[1:, :,0,0] > data[1:,:,1,0]
    assert np.all(swap==swap[0])
    data[:,swap[0]]=data[:,swap[0],::-1,:]
    rid,t,r,cur,vol,settings,direction=np.moveaxis(data,-1,0)
    dt=t[:,:,1]-t[:,:,0]; tm=t.mean(axis=2)
    assert np.all(dt[1:]>0)
    early=abmn.copy()
    early[swap[0]]=abmn[swap[0]][:,[2,3,0,1]]
    g=halfspace_resistance(xy,abmn)
    a,b,m,n=xy[abmn.T]
    cancel=abs(g)*(2*np.pi)/sum(1/np.linalg.norm(u-v,axis=1) for u,v in ((a,m),(a,n),(b,m),(b,n)))
    mask=CFG['masks']
    good_i=(cur>=mask['min_positive_current_ma']).all(axis=2)
    good_v=(abs(vol)>=mask['min_abs_voltage_mv']).all(axis=2)
    finite=np.isfinite(r).all(2)
    sign=(r*g[None,:,None]>0).all(2)
    good_g=cancel>=mask['min_geometric_cancellation_ratio']
    ok=good_i & good_v & finite & sign & good_g[None,:]
    with np.errstate(divide='ignore',invalid='ignore'):
        logR=100*np.log(abs(r))
    diff=logR[:,:,1]-logR[:,:,0]
    mean=logR.mean(axis=2)
    return SimpleNamespace(xy=xy,abmn=abmn,early=early,keys=keys,folds=folds,rid=rid,t=t,r=r,
              cur=cur,vol=vol,settings=settings,direction=direction,dt=dt,tm=tm,
              g=g,cancel=cancel,good_i=good_i,good_v=good_v,finite=finite,sign=sign,
              good_g=good_g,ok=ok,logR=logR,diff=diff,mean=mean,
              components=np.array([r['component'] for r in klist]))

def basis(centers):
    """A block indicator per 3-D cell plus a common exterior parameter."""
    axes=[np.array(CFG['block_'+k]) for k in 'xyz']
    shape=tuple(len(a)-1 for a in axes)
    ijk=np.column_stack([np.searchsorted(a,coord,'right')-1 for a,coord in zip(axes,centers.T)])
    sel=((ijk>=0)&(ijk<np.array(shape))).all(axis=1); n=np.prod(shape)
    ind=np.full(len(centers),n)
    ind[sel]=np.ravel_multi_index(ijk[sel].T,shape)
    B=sparse.csr_matrix((np.ones(len(ind)),(np.arange(len(ind)),ind)),shape=(len(ind),n+1))
    if np.any(np.diff(B.tocsc().indptr)==0):raise ValueError('Empty inversion block; refine mesh')
    assert np.all(B.sum(axis=1)==1)
    return B

def regularizer():
    """H is the precision (not its Cholesky factor), 2 x 2 m blocks."""
    size=tuple(len(CFG['block_'+a])-1 for a in 'xyz')
    ind=np.arange(np.prod(size)).reshape(size)
    edges=[]
    for axis,k in enumerate((1.,1.,1.5)):
        p,q=[np.take(ind,r,axis=axis).ravel() for r in (range(size[axis]-1),range(1,size[axis]))]
        d=np.zeros((len(p),ind.size+1))
        d[np.arange(len(p)),p]=k;d[np.arange(len(p)),q]=-k
        edges.append(d)
    L=np.vstack(edges)
    h=np.eye(ind.size+1)+CFG['space_penalty']*L.T@L
    h[-1,-1]=4.
    return h
H=regularizer()

def make_mesh(p,grid='grid'):
    nodes=make_grid(p.xy,**(CFG[grid] if isinstance(grid,str) else grid))
    mesh=DC3D(*nodes,p.xy,p.abmn)
    return mesh,basis(mesh.centers)

def linear(p,grid='grid'):
    mesh,b=make_mesh(p,grid)
    with np.errstate(invalid='ignore',divide='ignore'):
        err=abs(mesh.unit_raw/mesh.halfspace-1)
    ok=mesh.correction_ok & (err<=CFG['masks']['max_raw_halfspace_relative_error'])
    R,J=mesh.forward(np.zeros(mesh.ncell),jac=True,basis=b)
    # Homogeneous d log|R|/ d log(sigma); independent of the chosen reference resistivity.
    S=np.divide(J,R[:,None],out=np.zeros_like(J),where=ok[:,None])
    if np.max(abs(S[ok].sum(1)+1))>2.e-7: raise ArithmeticError('Jacobian homogeneity failed')
    return SimpleNamespace(S=S,ok=ok,err=err,shape=mesh.shape,cells=mesh.ncell,nodes=mesh.nnode)

def robustfit(A,y,h,delta=.15,steps=5):
    """IRLS ridge, fixed number of steps. h is the penalty matrix."""
    if not np.all(np.isfinite(y)) or not np.all(np.isfinite(A)):raise ValueError('Non-finite training row')
    w=np.ones_like(y)
    for _ in range(steps):
        aw=A.T*w
        c=la.solve(aw@A+h,aw@y,assume_a='pos',check_finite=False)
        residual=A@c-y
        w=np.minimum(1.,delta/np.maximum(abs(residual),1.e-15))
    return c

def nuisance(p,e):
    """Chronological row-order trends and electrode-role effects, no measured voltages."""
    N=len(p.keys)
    E=np.zeros((N,len(p.xy)));ii=np.arange(N)[:,None]
    E[ii,p.early[:,:2]]=0.5; E[ii,p.early[:,2:]]=-0.5
    x=(p.rid[e,:,0]-1285.)/1285.; z=(p.rid[e,:,1]-3872.)/1302.
    # Do not use lag itself here; compare to a separate lag-only model.
    T=np.column_stack((np.ones(N),x,z,x*x,z*z,x*z))
    return np.column_stack((T,E)),np.diag([.001]+[3.]*5+[12.]*E.shape[1])

def scores(obs,pred):
    r=pred-obs
    if not (len(r) and np.isfinite(r).all()): raise ValueError('Invalid score sample')
    return dict(n=len(r),mdae=float(np.median(abs(r))),mae=float(np.mean(abs(r))),
                rmse=float(np.sqrt(np.mean(r*r))),bias=float(np.median(r)),
                p90=float(np.quantile(abs(r),.9)),hit=float(np.mean((obs*pred)>0)))

def report_mask(p,lin):
    rows=[]
    for e in CFG['epochs']:
        take=np.ones(len(p.keys),bool)
        row={'epoch':f't{e:02d}','simple':take.sum()}
        for label,m in [('finite',p.finite[e]),('current',p.good_i[e]),('voltage',p.good_v[e]),
                        ('sign',p.sign[e]),('geometry',p.good_g),('PDE',lin.ok)]:
            take &=m
            row['after_'+label]=take.sum()
        row['median_lag_min']=round(float(60*np.median(p.dt[e,take])),4)
        row['mixed_pair']=int(np.sum(p.settings[e,:,0]!=p.settings[e,:,1]))
        row['abs_delta_gt_10sym']=int(np.sum(take & (abs(p.diff[e])>200*np.arctanh(.05))))
        rows.append(row)
    writecsv('results/quality.csv',rows)
    writecsv('results/mesh_filter.csv',({'pair_key':k,'unit_halfspace':p.g[i],
              'cancellation':p.cancel[i],'uncorrected_relative_error':lin.err[i],
              'kept_pde':int(lin.ok[i])} for i,k in enumerate(p.keys)))
