"""Pure geometry and frozen-prediction accounting. No fitted parameters or tests.

Run Python with -B; all arguments below refer to ONE held-out block.
The metric is a declared sensitivity scenario, not an inferred noise model.
"""
import os
for _key in ("MKL_NUM_THREADS","OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_key]="1"
from math import comb
import numpy as np
from scipy.linalg import solve_triangular


class Quotient:
    """Whiten by L^{-1}, then project off col(L^{-1}N), where LL'=C.

    N contains the *allowed* nuisance space, not just training estimable rows.
    Held-out observations never enter construction.
    """

    def __init__(self,N,C=None):
        N=np.asarray(N,float)
        self.L=None if C is None else np.linalg.cholesky(C)
        X=self.white(N)
        size=np.linalg.norm(X,axis=0)
        X=X[:,size>0]/size[size>0]
        u,s,_=np.linalg.svd(X,full_matrices=False)
        self.Q=u[:,s>(s[0]*max(X.shape)*np.finfo(float).eps if len(s) else 0.)]
        self.rank=self.Q.shape[1]

    def white(self,x):
        return np.asarray(x,float) if self.L is None else solve_triangular(self.L,x,lower=True)

    def unwhite(self,x):
        return x if self.L is None else self.L@x

    def profile(self,x):
        w=self.white(x)
        return w-self.Q@(self.Q.T@w)

    def compare(self,source,rival):
        raw=self.white(source)
        z=self.profile(source)
        q=self.profile(rival)
        zn,qn=np.linalg.norm(z),np.linalg.norm(q)
        if min(zn/max(np.linalg.norm(raw),1.e-30),
               qn/max(np.linalg.norm(self.white(rival)),1.e-30))<1e-10:
            raise ValueError("At least one projected signature vanishes; no two-line angle.")
        u,v=z/zn,q/qn
        r=float(np.clip(u@v,-1.,1.))
        # Direct vector residual avoids cancellation in 1 - corr**2.
        h=z-(z@v)*v
        sep=np.linalg.norm(h)
        return dict(norm=zn,other_norm=qn,signed_cos=r,
                    angle_deg=float(np.degrees(np.arctan2(sep,abs(z@v)))),
                    energy=sep**2,relative_energy=(sep/zn)**2,
                    raw_fraction=zn/np.linalg.norm(raw),separation_rms=sep/np.sqrt(len(z)))

    def cross_split(self,source,rival,f_source,f_rival,*,tol=1.e-9):
        """Return [nuisance, cross-projections, source-only, negative rival-only].

        Each unique term is the residual from projecting one frozen forecast on
        the other *model space*, not a refit of the held-out labels. Signs or
        units of the generating columns do not matter. The last three components
        need not be orthogonal and their loss credits can cancel.
        """
        info=self.compare(source,rival)
        u=self.profile(source)/info["norm"]
        v=self.profile(rival)/info["other_norm"]
        p=self.profile(f_source)
        q=self.profile(f_rival)
        for term,direction in ((p,u),(q,v)):
            if np.linalg.norm(term-direction*(direction@term))>tol*(1+np.linalg.norm(term)):
                raise ValueError("Forecast not in declared affine column space.")
        cp=v*(v@p)
        cq=u*(u@q)
        delta=np.asarray(f_source)-np.asarray(f_rival)
        return np.column_stack((delta-self.unwhite(p-q),self.unwhite(cp-cq),
                                self.unwhite(p-cp),self.unwhite(cq-q)))


def mae_account(y,f_source,f_rival,parts):
    """Per-row MAE advantage of source (positive = improvement).

    At equal predictions the sign is a chosen subgradient, including 0 at exact fit.
    No nonzero total gain is created by this convention.
    """
    d=f_source-f_rival
    mid=.5*(f_source+f_rival)
    g=np.sign(y-mid)
    nz=np.abs(d)>0
    g[nz]=np.clip(2*(y[nz]-mid[nz])/abs(d[nz]),-1.,1.)
    if not np.allclose(parts.sum(1),d,rtol=1e-10,atol=1e-10):
        raise ValueError("The supplied prediction increments do not telescope.")
    return g[:,None]*parts


def shapley(y,f_rival,parts,stat=np.median):
    """Exact attribution along all additive prediction paths.

    This is an attribution for frozen vectors. Never call it a fitted submodel.
    """
    if parts.ndim!=2 or parts.shape[0]!=len(y):raise ValueError("Expected n x p parts.")
    n=parts.shape[1]
    if not 1<=n<=8:raise ValueError("Expected 1-8 players.")
    losses=[]
    for mask in range(1<<n):
        pred=f_rival+parts@np.array([(mask>>k)&1 for k in range(n)],float)
        losses.append(float(stat(np.abs(y-pred))))
    result=np.zeros(n)
    for k in range(n):
        for m in range(1<<n):
            if (m>>k)&1:continue
            result[k]+=(losses[m]-losses[m|(1<<k)])/(n*comb(n-1,m.bit_count()))
    return result, np.array(losses)


def frozen_bounds(y,f_source,f_rival,affected):
    """Exact MAE lower bound and conservative MdAE lower bound under label corruption.

    Fixed support and fitted forecasts. All affected test responses may vary arbitrarily.
    """
    bad=np.asarray(affected,bool)
    a,b=abs(y-f_rival),abs(y-f_source)
    mae=np.mean(np.where(bad,-abs(f_source-f_rival),a-b))
    mdae=np.median(np.where(bad,0.,a))-np.median(np.where(bad,np.inf,b))
    return float(mae),float(mdae)
