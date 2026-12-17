"""Electrical transfer in a 3-D half-space with surface or borehole point electrodes.

Finite volumes, positive downward depth and a remote gauge. Conductances, LU solves and
JVP/VJP reuse the archived DC3D. This module supplies the three-dimensional interpolation,
geometry, reference solution and low-dimensional model maps; no access to field outcomes.
"""
from __future__ import annotations
import os,sys,itertools
from pathlib import Path
for env in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):os.environ[env]="1"
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT.parent/'ert_stage2'))
import numpy as np
from scipy import sparse
from scipy.special import ndtr
from dc3d import DC3D,_operators,_dipoles,_quad

def require(ok,msg):
    if not ok:raise ValueError(msg)
def halfspace(points,abmn,surface=0.):
    p=np.asarray(points,float)
    require(np.all(p[:,2]>=surface),'electrode above surface')
    a,b,m,n=p[abmn.T]
    def pair(x,y):
        image=x.copy();image[:,2]=2*surface-image[:,2]
        return 1./np.linalg.norm(x-y,axis=1)+1./np.linalg.norm(image-y,axis=1)
    am,bm,an,bn=[pair(x,y) for x,y in ((a,m),(b,m),(a,n),(b,n))]
    r=(am-bm)-(an-bn);s=am+bm+an+bn
    return r/(4*np.pi),abs(r)/s
def interpolate(nodes,p):
    require(p.shape[1]==3,'xyz coordinates required')
    pos=[];alpha=[]
    for axis,coord in zip(nodes,p.T,strict=True):
        require(np.min(coord)>=axis[0]-1.e-10 and np.max(coord)<=axis[-1]+1.e-10,'outside mesh')
        j=np.clip(np.searchsorted(axis,coord,side='right')-1,0,len(axis)-2)
        t=np.clip((coord-axis[j])/(axis[j+1]-axis[j]),0.,1.)
        pos.append(j);alpha.append(t)
    shape=tuple(map(len,nodes));ix=[];w=[]
    for side in itertools.product((0,1),repeat=3):
        ix.append(np.ravel_multi_index(tuple(pos[k]+side[k] for k in range(3)),shape))
        w.append(np.prod([a if side[k] else 1-a for k,a in enumerate(alpha)],axis=0))
    P=sparse.csr_matrix((np.stack(w,1).ravel(),np.stack(ix,1).ravel(),np.arange(0,len(p)*8+1,8)),shape=(len(p),np.prod(shape)))
    P.eliminate_zeros()
    require(np.max(abs(P.sum(1).A.ravel()-1))<1.e-12,'interpolation sum')
    for u in range(3):
        # Validate affine coordinate reconstruction without materializing dense nodal arrays.
        v=np.unravel_index(P.indices,shape)[u]
        rec=np.add.reduceat(P.data*nodes[u][v],P.indptr[:-1])
        require(np.allclose(rec,p[:,u],rtol=1.e-12,atol=1.e-10),'affine mismatch')
    return P
class Borehole(DC3D):
    def __init__(self,nodes,electrodes,abmn,*,rhs_block=8,block=32):
        self.nodes=tuple(np.array(v,dtype=float,copy=True) for v in nodes)
        require(len(self.nodes)==3 and all(a.ndim==1 and len(a)>=2 and np.isfinite(a).all() and (np.diff(a)>0).all() for a in self.nodes),'nodes')
        self.block,self.rhs_block=block,rhs_block
        self.shape=tuple(len(v)-1 for v in self.nodes)
        self.ncell=int(np.prod(self.shape)); mids=[(v[1:]+v[:-1])/2 for v in self.nodes]
        self.centers=np.stack(np.meshgrid(*mids,indexing='ij'),axis=-1).reshape(-1,3)
        w=[np.diff(v) for v in self.nodes]
        vol=w[0][:,None,None]*w[1][None,:,None]*w[2][None,None,:]
        self.volumes=vol.ravel()
        self.electrodes=np.array(electrodes,float,copy=True);self.ne=len(self.electrodes)
        require(self.electrodes.shape==(self.ne,3) and np.isfinite(self.electrodes).all(),'electrodes')
        require(len(np.unique(self.electrodes,axis=0))==self.ne,'non-unique contacts')
        self.abmn=_quad(abmn,self.ne);self.nd=len(self.abmn)
        self.halfspace,self.cancel=halfspace(self.electrodes,self.abmn,self.nodes[2][0])
        self.D,self.G=_operators(self.nodes,vol)
        self.nnode=self.D.shape[1]
        self.P=interpolate(self.nodes,self.electrodes)
        self._D=self.D[:,:-1].tocsr();self._P=self.P[:,:-1].tocsr()
        self._Q=(_dipoles(np.arange(self.ne-1),np.full(self.ne-1,self.ne-1),self.ne)@self._P).T.tocsc()
        a,b,m,n=self.abmn.T
        self._src=_dipoles(a,b,self.ne);self._rec=_dipoles(m,n,self.ne)
        self._state=None;self.timings={};self.n_factor=0
    def screening(self,limit=.25,mincancel=.01):
        with np.errstate(invalid='ignore',divide='ignore'):
            err=abs(self.unit_raw/self.halfspace-1)
        return self.correction_ok&(self.cancel>=mincancel)&(err<=limit),err
    def normalized(self,B,limit=.25,mincancel=.01):
        ok,err=self.screening(limit,mincancel)
        r,J=self.forward(np.zeros(self.ncell),jac=True,basis=B,corrected=False)
        S=np.divide(J,r[:,None],out=np.zeros_like(J),where=ok[:,None])
        require(np.max(abs(S[ok].sum(1)+1))<2.e-7,'homogeneity')
        return S,ok,err
def pad(core,distance,ratio=1.6,sides=(True,True)):
    core=np.asarray(core,dtype=float);require(ratio>1 and distance>=0,'padding')
    def append(dx):
        w=[];total=0.
        while total<distance:
            dx*=ratio;total+=dx;w.append(total)
        return np.array(w)
    l=core[0]-append(core[1]-core[0])[::-1] if sides[0] else []
    r=core[-1]+append(core[-1]-core[-2]) if sides[1] else []
    return np.r_[l,core,r]
def indicator(centers,edges):
    ix=np.column_stack([np.searchsorted(a,c,side='right')-1 for a,c in zip(edges,centers.T,strict=True)])
    shape=tuple(len(a)-1 for a in edges);nb=int(np.prod(shape))
    good=((ix>=0)&(ix<np.array(shape))).all(1);col=np.full(len(ix),nb)
    col[good]=np.ravel_multi_index(ix[good].T,shape)
    B=sparse.csr_matrix((np.ones(len(ix)),(np.arange(len(ix)),col)),shape=(len(ix),nb+1))
    require(np.min(B.tocsc().getnnz(0))>0,'empty model region')
    return B
def precision(edges,weights=(1.,1.,1.5),penalty=2.,exterior=4.):
    shape=tuple(len(a)-1 for a in edges);idx=np.arange(np.prod(shape)).reshape(shape)
    H=np.eye(idx.size+1)
    for axis,weight in enumerate(weights):
        a=np.take(idx,range(shape[axis]-1),axis=axis).ravel()
        b=np.take(idx,range(1,shape[axis]),axis=axis).ravel()
        w=penalty*weight**2
        H[a,a]+=w;H[b,b]+=w;H[a,b]-=w;H[b,a]-=w
    H[-1,-1]=exterior
    return H
def gauss_avg(edges,centers,width):
    """Cell mean of a unit-peak Gaussian; edges and centres are physical coordinates."""
    x=(edges[:,None]-np.atleast_1d(centers)[None,:])/width
    return np.sqrt(2*np.pi)*width*np.diff(ndtr(x),axis=0)/np.diff(edges)[:,None]
def smear_avg(edges,a,b,width):
    """Integral of a Gaussian-smoothed vertical indicator, divided by block height."""
    def primitive(x):
        u=x/width
        return x*ndtr(u)+width*np.exp(-.5*u**2)/np.sqrt(2*np.pi)
    return np.diff(primitive(edges-a)-primitive(edges-b))/np.diff(edges)
def screens(edges,locations,interval,horizontal,vertical):
    x,y,z=edges
    loc=np.atleast_2d(np.array(locations,float))
    gx=gauss_avg(x,loc[:,0],horizontal);gy=gauss_avg(y,loc[:,1],horizontal)
    gz=smear_avg(z,*interval,vertical)
    g=np.einsum('ia,ja,k->ijka',gx,gy,gz).reshape(-1,len(loc))
    wet=np.tile(gz,(len(x)-1)*(len(y)-1))
    return np.column_stack([np.ones(len(wet)+1),np.r_[wet,0.]]),np.vstack([g,np.zeros(len(loc))])
