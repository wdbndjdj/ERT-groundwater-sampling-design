"""Independent nonlinear DC fields for the Cape Cod layout, not a transport model."""
from __future__ import annotations
from probe import HOME,geometry,nodes,Borehole,check,table,report
from scipy.special import ndtr
import numpy as np
import time, sys,gc,argparse
from pathlib import Path
OUT=HOME/'sources'
def perturbations(centers):
    x,y,z=centers.T
    unit=np.zeros_like(x)
    het=.35*np.sin((x-7)/4)*np.cos((z-15)/5)+.20*np.sin((y-5)/3+(z-15)/3)
    a=(ndtr((z-7)/.45)-ndtr((z-22.2)/.45))*np.exp(-.5*((y-5)/1.25)**2)
    def screen(t):return a*np.exp(-.5*((x-t)/1.25)**2)
    yield 'unit','unit',unit
    for site,c in [('I',2.),('P',12.)]:
        for scale,rat in [('weak',1.25),('strong',2)]:
            yield site+'_'+scale,'unit',np.log(rat)*screen(c)
    yield 'I_decrease','unit',-np.log(2.)*screen(2.)
    yield 'hetero','hetero',het
    for site,c in [('I',2.),('P',12.)]:yield site+'_hetero','hetero',het+np.log(2.)*screen(c)
    for j,c in enumerate((2.,4.5,7.,9.5,12.)):
        g=np.exp(-.5*(((x-c)/2.2)**2+((y-5)/1.1)**2+((z-16.43)/2.)**2))
        yield 'body_'+str(j),'hetero',het+np.log(2.)*g
def conservation(mesh,m):
    s=mesh._fields(m)
    worst=0.
    for j in range(0,mesh.ne-1,4):
        sl=slice(j,min(mesh.ne-1,j+4))
        Q=mesh._Q[:,sl].toarray()
        F=mesh.D.T@(s['g'][:,None]*(mesh._D@s['U'][:,sl]))
        worst=max(worst,np.max(abs(F[:-1]-Q)),np.max(abs(F[-1]+Q.sum(0))))
    Z=np.zeros((mesh.ne,mesh.ne));Z[:,:-1]=mesh._P@s['U']
    a,b,m1,n=mesh.abmn.T
    rr=(Z[a,m1]-Z[b,m1])-(Z[a,n]-Z[b,n])
    return float(worst),float(np.max(abs(rr-s['R'])))
def build(grid):
    xyz,q,rr,_=geometry()
    m=Borehole(nodes(h=.5 if grid=='fine' else 1.,padlen=35.,surface=5.5),xyz,q,rhs_block=5)
    check(m.P.nnz==96,'contacts must sit on nodes')
    return m
def run(grid,reuse):
    t=time.perf_counter();m=build(grid)
    print('mesh',grid,m.shape,m.nnode,m.ncell,flush=True)
    out=OUT/grid;out.mkdir(parents=True,exist_ok=True)
    data={};cases=[];reports=[]
    for label,ref,v in perturbations(m.centers):
        fn=out/(label+'.npz')
        if reuse and fn.exists():
            with np.load(fn) as saved:
                check(np.array_equal(saved['q'],m.abmn) and np.array_equal(v,saved['model']),'reuse mismatch')
                R=saved['R'];res=float(saved['res']);rec=float(saved['rec'])
        else:
            m._state=None;gc.collect()
            R=m.forward(v,corrected=False);res,rec=conservation(m,v)
            check(res<1.e-8 and rec<1.e-9,'state residual or reciprocity')
            np.savez_compressed(fn,q=m.abmn,model=v,R=R,res=res,rec=rec)
        check(np.isfinite(R).all() and res<1.e-8 and rec<1.e-9,'cached residual')
        data[label]=R
        if label!='hetero':cases.append((label,ref))
        reports.append(dict(grid=grid,state=label,reference=ref,n_cells=m.ncell,n_nodes=m.nnode,
              min_sigma=np.min(np.exp(v)),max_sigma=np.max(np.exp(v)),current_res=res,reciprocity=rec,
              sign_mismatch=int((R*m.halfspace<=0).sum())))
        print(label,ref,f'balance={res:.3g} reciprocity={rec:.3g} elapsed={time.perf_counter()-t:.2f}s',flush=True)
    # 'unit' is the zero-change control; 'hetero' is its own reference only.
    good=np.array([np.isfinite(v)&(v*m.halfspace>0) for v in data.values()]).all(0)
    levels=np.stack([100.*np.log(abs(data[k]/data[r])) for k,r in cases])
    check(np.isfinite(levels[:,good]).all(),'nonlinear outcome')
    onplane=(m.electrodes[m.abmn,0]==7).all(1)&good
    leakage={s:float(np.max(abs(levels[i,onplane]-levels[i+2,onplane]))) for s,i in [('weak',1),('strong',2)]}
    check(len(cases)==13 and max(leakage.values())<1.e-6,'mirror mismatch')
    check(np.all(levels[0,good]==0.),'null contrast')
    tags=[z[0] for z in cases]
    table(out/'fields.csv',reports)
    report(out/'checks.json',dict(geometry=grid,nkey=len(good),ok=good.sum(),mirror=leakage,on_plane=onplane.sum(),
          cases=tags,cell_count=m.ncell,max_res=max(r['current_res'] for r in reports),max_rec=max(r['reciprocity'] for r in reports)))
    np.savez_compressed(out/'outcomes.npz',q=m.abmn,xyz=m.electrodes,labels=np.array(tags),ok=good,Y=levels)
    print('verified',grid,leakage,'joint sign',good.sum(),flush=True)
def compare():
    with np.load(OUT/'fine/outcomes.npz') as a,np.load(OUT/'coarse/outcomes.npz') as b:
        check(np.array_equal(a['labels'],b['labels']) and np.array_equal(a['q'],b['q']),'mesh match')
        ok=a['ok']&b['ok'];q=a['q'];ax=(q<48).all(1)&ok;tr=(q>=48).all(1)&ok;records=[]
        for name,mask in [('all',ok),('axial',ax),('transverse',tr)]:
            for k,x,y in zip(a['labels'],a['Y'],b['Y'],strict=True):
                delta=x[mask]-y[mask];den=np.linalg.norm(x[mask])
                records.append(dict(subset=name,label=str(k),n=mask.sum(),mismatch_rel_l2=np.linalg.norm(delta)/den if den>0 else '',
                      mean_abs_fine=np.mean(abs(x[mask])),mean_abs_difference=np.mean(abs(delta)),max_abs_difference=np.max(abs(delta))))
        table(OUT/'coarsening.csv',records)
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('grid',choices=['fine','coarse','compare'])
    ap.add_argument('--reuse',action='store_true',help='Only use with the exact same code version.')
    a=ap.parse_args()
    if a.grid=='compare':compare()
    else:run(a.grid,a.reuse)
