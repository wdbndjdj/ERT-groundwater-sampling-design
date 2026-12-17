"""Reference-only tensor Neumann solver (not valid for heterogeneous conductivity).

For a Cartesian grid K = sum_j M_1 x ... x K_j x ... x M_d. Solve three 1-D
generalized eigenproblems, discard the constant mode for balanced sources, and
set the corner gauge after solving. Compare against independently assembled sparse LU.
"""
from __future__ import annotations
import numpy as np
from scipy.linalg import eigh
from buried import Borehole, require

def axes(a):
    dx=np.diff(a);u=1/dx;mass=(np.r_[0.,dx]+np.r_[dx,0.])/2
    K=np.diag(np.r_[0.,u]+np.r_[u,0.])-np.diag(u,1)-np.diag(u,-1)
    v,U=eigh(K,np.diag(mass),driver='gvd')
    require(abs(v[0])<5.e-10*max(1.,v[-1]) and (v[1:]>0.).all(),'Neumann spectrum')
    v[0]=0.
    return v,U
class Inverse:
    def __init__(self,nodes):
        self.shape=tuple(len(n) for n in nodes)
        (x,y,z),self.v=zip(*(axes(a) for a in nodes))
        dd=x[:,None,None]+y[None,:,None]+z[None,None,:]
        self.r=np.divide(1.,dd,out=np.zeros_like(dd),where=dd>0)
    @staticmethod
    def apply(M,a,k):
        t=np.moveaxis(a,k,0);u=M@t.reshape(t.shape[0],-1)
        return np.moveaxis(u.reshape(t.shape),0,k)
    def solve(self,b):
        # K was gauged by removal of the last DOF. Restore the missing source by
        # exact current balance before solving the singular full-domain equations.
        s=np.vstack((b,-b.sum(axis=0,keepdims=True)))
        s=s.reshape(self.shape+(s.shape[1],))
        for k in range(3):s=self.apply(self.v[k].T,s,k)
        s*=self.r[:,:,:,None]
        for k in (2,1,0):s=self.apply(self.v[k],s,k)
        s=s.reshape(-1,b.shape[1]);return s[:-1]-s[-1]
class Uniform(Borehole):
    def _fields(self,m):
        model=np.asarray(m,dtype=float)
        require(model.shape==(self.ncell,) and (model==0.).all(),'spectral solver for unit conductivity only')
        if self._state is not None:return self._state
        solver=Inverse(self.nodes)
        U=self._solve(solver,self._Q)
        sigma=np.ones(self.ncell);g=self.G@sigma;R=self._read(U)
        self._state=dict(m=model.copy(),sigma=sigma,g=g,U=U,R=R,lu=solver)
        self.n_factor+=1
        return self._state
