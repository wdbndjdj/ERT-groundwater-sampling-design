"""Deterministic numerical geometry for the Cape Cod field experiment. No observed resistance."""
from __future__ import annotations
import os,sys,csv,itertools,argparse,time,gc
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent/'physics'),str(HERE.parent/'challenge')]
from common import read,check,report,table,ROOT
from buried import Borehole,precision,screens,indicator,pad,halfspace
from spectral import Uniform
import numpy as np
DATA=ROOT/'external_na/derived'
EDGES=(np.arange(-1.,16.,2.),np.arange(-1.,12.,2.),np.arange(6.,31.,4.))
I,P,MLS=(2.,5.),(12.,5.),(7.,5.)
INTERVAL=(7.,22.2)
ALT=np.array(list(itertools.product(range(1,14),range(1,10))),float)
def geometry():
    e=read(DATA/'electrodes.csv')
    check([int(v['electrode_id']) for v in e]==list(range(1,97)),'electrode sequence')
    xyz=np.array([[float(v[k]) for k in ('x_m','y_m','depth_m')] for v in e])
    rr=read(DATA/'geometry.csv');kk={int(r['key_id']):r for r in rr}
    check(sorted(kk)==list(range(1,3145)),'canonical keys')
    q=np.array([[int(kk[i][f'key_{k}'])-1 for k in 'abmn'] for i in sorted(kk)])
    rowkey=np.array([int(r['key_id'])-1 for r in rr])
    check(np.array_equal([int(x['row_id']) for x in rr],np.arange(1,7201)),'raw order')
    g=halfspace(xyz,q)[0]
    measured=np.array([float(r['halfspace_g_per_m'])*int(r['polarity']) for r in rr])
    check(np.allclose(g[rowkey],measured,rtol=1.e-9,atol=1.e-13),'geometry orientation')
    return xyz,q,rr,rowkey
def nodes(h=1.,padlen=45.,surface=0.):
    axes=[]
    for start,end in [(-1,15),(-1,11),(0,32)]:
        t=np.linspace(start,end,int(round((end-start)/h))+1)
        if start==0:t=np.r_[surface,t[t>surface]]
        axes.append(pad(t,padlen,sides=(start!=0,True)))
    return tuple(axes)
def blocks(h=1.,padlen=45.,surface=0.,cls=Uniform,xyzq=None):
    if xyzq is None:xyz,q,*_=geometry()
    else:xyz,q=xyzq
    model=cls(nodes(h,padlen,surface),xyz,q)
    check(model.P.nnz==len(xyz),'not node aligned')
    return model,indicator(model.centers,EDGES)
def phys(loc=None,sd=1.25,zsd=.45):
    if loc is None:loc=np.vstack((ALT,I))
    u,g=screens(EDGES,loc,INTERVAL,sd,zsd)
    return u,g,precision(EDGES)
def summary(arr):
    a=np.array(arr)
    return dict(min=float(np.min(a)),median=float(np.median(a)),p90=float(np.quantile(a,.9)),max=float(np.max(a)))
def calc(variant):
    out=HERE/'operators';out.mkdir(exist_ok=True,parents=True)
    params=dict(primary=(1.,45.,0.),pad=(1.,100.,0.),refined=(.5,45.,0.),water=(1.,45.,5.5))[variant]
    t=time.perf_counter()
    xyz,q,rr,rowkey=geometry()
    model,B=blocks(*params,xyzq=(xyz,q))
    print(variant,'mesh',model.shape,model.ncell,'cells',flush=True)
    S,ok,err=model.normalized(B)
    uniform=np.zeros(model.ncell)
    U,G,H=phys();test=G[:,-1]
    conservation=model.conservation(uniform)
    check(max(conservation.values())<1.e-8,'current balance')
    d=B@test;raw=model.unit_raw;nr=np.linalg.norm
    jvp=model.jvp(uniform,d,corrected=False)
    dev=nr(jvp[ok]/raw[ok]-S[ok]@test)/nr(S[ok]@test)
    rng=np.random.default_rng(704651)
    w=rng.normal(size=model.nd);vjp=model.vjp(uniform,w,corrected=False)
    duality=abs(w@jvp-vjp@d)/max(1.e-12,nr(w)*nr(jvp))
    require_eval=bool(dev<1.e-8 and duality<1.e-10)
    check(require_eval,'tangent/adjoint')
    Z=np.zeros((model.ne,model.ne));Z[:,:-1]=model._P@model._state['U']
    a,b,m,n=q.T;u=(Z[a,m]-Z[a,n])-(Z[b,m]-Z[b,n])
    rec=np.max(abs(u-raw))
    check(rec<1.e-9,'reciprocity')
    diag=dict(variant=variant,h=params[0],pad=params[1],top=params[2],shape=model.shape,cells=model.ncell,nodes=model.nnode,
        accepted=int(ok.sum()),error=summary(err),min_cancellation=float(np.min(model.cancel)),
        sumrule=float(np.max(abs(S[ok].sum(1)+1))),tangent_rel_l2=dev,adjoint_rel=duality,reciprocity=rec,**conservation)
    if variant=='primary':
        lu,bb=blocks(*params,cls=Borehole,xyzq=(xyz,q))
        zz=np.zeros(lu.ncell);o=lu.forward(zz,corrected=False)
        diag['spectral_vs_lu_rel_max']=float(np.max(abs((raw[ok]-o[ok])/o[ok])))
        check(diag['spectral_vs_lu_rel_max']<1.e-8,'LU disagreement')
        fd=[]
        for scale in (1.e-2,1.e-3,1.e-4):
            der=(lu.forward(d*scale,corrected=False)-lu.forward(-d*scale,corrected=False))/(2*scale)
            fd.append(float(nr((der-jvp)[ok])/nr(jvp[ok])))
        check(min(fd)<1.e-6,'finite-difference mismatch')
        diag['central_rel_l2']=fd
    np.savez_compressed(out/(variant+'.npz'),S=S,ok=ok,err=err,raw=raw,g=model.halfspace,cancel=model.cancel,q=q,xyz=xyz)
    report(out/(variant+'.json'),diag)
    print(variant,diag,'time_s',round(time.perf_counter()-t,2),flush=True)
def compare():
    out=HERE/'operators';d0=np.load(out/'primary.npz');rows=[]
    U,G,H=phys()
    for s in ('refined','pad','water'):
        with np.load(out/(s+'.npz')) as a:
            use=a['ok']&d0['ok'];x=d0['S'][use];y=a['S'][use]
            for name,vec in [('screen',G[:,-1]),('slab',U[:,1]),('centre',G[:,58]),('pumping',G[:,103])]:
                v=x@vec;w=y@vec
                rows.append(dict(operator=s,component=name,n=len(v),rel_l2=np.linalg.norm(v-w)/np.linalg.norm(w),
                    cosine=float(v@w/np.linalg.norm(v)/np.linalg.norm(w)),max_abs=float(np.max(abs(v-w))),
                    rmse=np.sqrt(np.mean((v-w)**2))))
    table(out/'convergence.csv',rows)
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('variants',nargs='*',default=['primary','pad','water','refined','compare'])
    for v in parser.parse_args().variants:
        if v=='compare':compare()
        else:calc(v)
        gc.collect()
