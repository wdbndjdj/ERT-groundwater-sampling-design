"""Three-dimensional geometry for repeated interventions at Farum; no target selection."""
from __future__ import annotations
from pathlib import Path
import sys,os,itertools,time,argparse,gc
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent/'physics'),str(HERE.parent/'challenge')]
from common import read,report,check,table,ROOT
from buried import Borehole,precision,indicator,screens,pad,halfspace
from spectral import Uniform
from scipy import sparse
import numpy as np

DATA=ROOT/'external_eu'/'farum'
EDGES=(np.arange(-6.,10.),np.arange(-8.,6.),np.arange(10.,22.))
DEF_Z=((13.,17.),(13.75,16.25))
def data():
    loc=read(DATA/'electrodes.csv');rows=read(DATA/'layout_support_audit.csv')
    check(len(loc)==288 and len(rows)==1202,'archive shape')
    check([int(t['electrode_id']) for t in loc]==list(range(1,289)),'ID')
    coords=np.array([[float(t[k]) for k in ('x_m','y_m','depth_m')] for t in loc])
    ids=np.array([[int(t[k])-1 for k in 'ABMN'] for t in rows])
    active=np.unique(ids)
    check(len(active)==192 and np.array_equal(np.unique(active//32+1),[2,5,6,7,8,9]),'active holes')
    q=np.searchsorted(active,ids)
    return coords[active],q,active,rows
def geometry_xyz(xyz,h=.42):
    nodes=[]
    def part(a):
        a=np.unique(np.round(a,7))
        return np.r_[np.concatenate([np.linspace(l,r,int(np.ceil((r-l)/h))+1)[:-1] for l,r in zip(a,a[1:])]),a[-1]]
    for k in (0,1):
        core=part(np.r_[EDGES[k],xyz[:,k]]);nodes.append(pad(core,35.,1.75))
    core=part(np.r_[EDGES[2],xyz[:,2]])
    top=np.array([0.,2.5,5.,7.,8.5,9.25,9.7])
    nodes.append(pad(np.r_[top,core],35.,1.7,sides=(False,True)))
    return tuple(nodes)
def layouts(name='nominal'):
    source=read(DATA/'sources.csv')
    out=[]
    for l in [1,2]:
        more=[v for v in source if v['event']=='F'+str(l)]
        if name=='other_figure' and l==1:more=read(DATA/'sources_F1_alternative.csv')
        f='affine_' if name=='affine' else ''
        d=np.array([[float(r[f+k+'_m']) for k in 'xy'] for r in more])
        check(len(d)==7*l,'source count')
        out.append(d)
    return out
def basis(layouts_in=None,depths=DEF_Z,sd=1.25):
    if layouts_in is None:layouts_in=layouts()
    columns=[]
    for k,xy in enumerate(layouts_in):
        for j,z in enumerate(depths):
            _,u=screens(EDGES,xy,z,sd,.45)
            columns.append(u.mean(1))
    U,unused=screens(EDGES,[[0.,0.]],DEF_Z[0],sd,.45)
    return U,np.column_stack(columns)
def sparse_precision():
    # Sparse first-difference graph, verifies against the dense specification in checks.
    dims=tuple(len(x)-1 for x in EDGES);idx=np.arange(np.prod(dims)).reshape(dims)
    diag=np.ones(idx.size+1);diag[-1]=4.
    H=sparse.diags(diag,format='csr')
    for k,r in enumerate((1.,1.,1.5)):
        a=np.take(idx,range(dims[k]-1),axis=k).ravel()
        b=np.take(idx,range(1,dims[k]),axis=k).ravel()
        A=sparse.csr_matrix((np.tile([1.,-1.],len(a)),np.column_stack((a,b)).ravel(),
            np.arange(0,2*len(a)+1,2)),shape=(len(a),len(diag)))
        H=H+(2*r*r)*(A.T@A)
    return H
def mesh_size(h):
    xyz,q,active,rows=data()
    nodes=geometry_xyz(xyz,h)
    size=int(np.prod([len(x)-1 for x in nodes]))
    print('h',h,'dims',[len(x)-1 for x in nodes],size,'cells',len(q),'quads; estimated full-edge field memory',round(size*3*len(xyz)*8/(2**30),2),'GiB',flush=True)
    return xyz,q,active,rows,nodes
def run(h,label):
    t=time.perf_counter();xyz,q,active,rows,nodes=mesh_size(h)
    result=HERE/'operators';result.mkdir(exist_ok=True)
    model=Uniform(nodes,xyz,q,rhs_block=5)
    check(np.max(abs(model.P.max(axis=1).toarray().ravel()-1))<1.e-10,'contacts not on nodes')
    B=indicator(model.centers,EDGES)
    S,ok,err=model.normalized(B)
    U,G=basis();H=sparse_precision()
    check(np.allclose(H@G,precision(EDGES)@G,atol=1.e-12),'precision')
    raw=model.unit_raw;ref=model.halfspace
    # Direct balance via each PDE right-hand-side block; avoids a second full set of edge fields.
    st=model._state;res=0.
    for start in range(0,model.ne-1,5):
        sl=slice(start,min(start+5,model.ne-1))
        Q=np.vstack([model._Q[:,sl].toarray(),np.zeros((1,st['U'][:,sl].shape[1]))])
        Q[-1]=-Q[:-1].sum(0)
        r=model.D.T@(st['g'][:,None]*(model._D@st['U'][:,sl]))-Q
        res=max(res,float(np.max(abs(r))))
    Z=np.zeros((model.ne,model.ne));Z[:,:-1]=model._P@st['U']
    a,b,m,n=q.T
    rec=(Z[a,m]-Z[a,n])-(Z[b,m]-Z[b,n])
    dyad=float(np.max(abs(rec-raw)))
    check(res<1.e-8 and dyad<1.e-10,'physics residual')
    check(np.max(abs(S[ok].sum(1)+1))<1.e-7,'homogeneous sum')
    accepted=np.array([int(r['manual_window']) for r in rows],bool)&ok
    group=np.array([r['holes'] for r in rows])
    diag=dict(h=h,shape=model.shape,ncell=model.ncell,nnode=model.nnode,contacts=model.ne,quads=len(q),
         maxbalance=res,reciprocity=dyad,homogeneity=np.max(abs(S[ok].sum(1)+1)),
         geom=int(ok.sum()),primary_support=int(accepted.sum()),cross=int(np.sum(accepted&(group!='')&np.array(['-' in s for s in group]))),
         raw_err_quantiles=np.quantile(err,[0,.5,.9,1]),contacts_on_nodes=True)
    np.savez_compressed(result/(label+'.npz'),S=S,ok=ok,err=err,g=ref,raw=raw,cancel=model.cancel,q=q,active=active,xyz=xyz)
    report(result/(label+'.json'),diag)
    print(label,diag,'elapsed',round(time.perf_counter()-t,2),flush=True)
def compare():
    U,G=basis();rows=[]
    with np.load(HERE/'operators/primary.npz') as a, np.load(HERE/'operators/refined.npz') as b:
        q=a['ok']&b['ok']
        for name,v in zip(('uniform','slab','L1D1','L1D2','L2D1','L2D2'),np.column_stack((U,G)).T,strict=True):
            x=a['S'][q]@v;y=b['S'][q]@v
            rows.append(dict(component=name,n=len(x),rel_l2=float(np.linalg.norm(x-y)/np.linalg.norm(y)),
                  cosine=float(x@y/np.linalg.norm(x)/np.linalg.norm(y)),max_abs=float(np.max(abs(x-y)))))
    table(HERE/'operators/convergence.csv',rows)
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('mode',choices=['measure','primary','refined','compare'])
    arg=ap.parse_args().mode
    if arg=='measure':
        for h in (.50,.42,.33,.25):mesh_size(h)
    elif arg=='compare':compare()
    else:run({'primary':.50,'refined':.33}[arg],arg)
