"""Alternative implementation: block integration, physical first-difference
features, projected electrode design, iteratively reweighted ridge fits."""
from itertools import product
from math import erf, erfc, sqrt, exp, pi
import numpy as np

GRID = list(product(range(1,14),range(1,10)))
KNOWN = GRID.index((2,5))
NONE = len(GRID)
XEDGE = np.arange(-1.,16.,2.)
YEDGE = np.arange(-1.,12.,2.)
ZEDGE = np.arange(6.,31.,4.)

def bump(edges,mu,sigma):
    # Integral of a peak-one Gaussian divided by the cell width.
    primitive = [sigma*sqrt(pi/2)*erf((x-mu)/(sigma*sqrt(2))) for x in edges]
    return np.diff(primitive)/np.diff(edges)
def ramp(z,h,sigma=.45):
    t=(z-h)/sigma
    return (z-h)*.5*erfc(-t/sqrt(2))+sigma*exp(-.5*t*t)/sqrt(2*pi)
def interval(edges=ZEDGE):
    primitive=[ramp(z,7)-ramp(z,22.2) for z in edges]
    return np.diff(primitive)/np.diff(edges)
def block(x,y):
    return np.r_[np.einsum('i,j,k->ijk',bump(XEDGE,x,1.25),bump(YEDGE,y,1.25),interval()).ravel(),0.]
def feat(v):
    a=v[:-1].reshape(8,6,6)
    # H = identity + 2 * weighted first-difference Gram; exterior diagonal 4.
    return np.concatenate([v[:-1], [2*v[-1]]]+[sqrt(2)*r*np.diff(a,axis=j).ravel()
                                              for j,r in enumerate([1,1,1.5])])/8
def basis(S,extra=()):
    phys=np.stack([np.ones(289),np.r_[np.tile(interval(),48),0.]]+
                  [block(x,y) for x,y in GRID]+[np.zeros(289)]+[block(x,y) for x,y in extra])
    D=S@phys.T
    F=np.array([feat(p) for p in phys])
    Q=F@F.T
    Q[NONE+2,NONE+2]=1 # isolated, featureless zero mode for the B-only model
    return D,Q
def direct_check():
    # Separate Gauss-Legendre quadrature of the 1-D factors.
    a,w=np.polynomial.legendre.leggauss(64)
    errs=[]
    for ed,centers in [(XEDGE,range(1,14)),(YEDGE,range(1,10))]:
        z=ed[:-1,None]+np.diff(ed)[:,None]*(1+a)/2
        for c in centers:
            vals=np.exp(-.5*((z-c)/1.25)**2)
            errs.append(abs(vals@(w/2)-bump(ed,c,1.25)).max())
    z=ZEDGE[:-1,None]+np.diff(ZEDGE)[:,None]*(1+a)/2
    vals=.5*(np.vectorize(erf)((z-7)/(.45*sqrt(2)))-np.vectorize(erf)((z-22.2)/(.45*sqrt(2))))
    errs.append(abs(vals@(w/2)-interval()).max())
    assert max(errs)<1e-12
    return float(max(errs))

class Refit:
    def __init__(self,d,extra=()):
        self.phys,self.pen=basis(d.S,extra)
        self.E=d.E
        self.O=d.order
    def setup(self,tr,te,models,aux=True):
        # Input labels are not read by this class; callers supply only y[tr].
        live=np.flatnonzero(self.E[tr].sum(0)>0)
        mu=self.O[tr].mean(0)
        def design(ix):
            base=self.phys[ix,:2]
            if not aux:return np.column_stack((base,np.zeros(len(ix))))
            E=self.E[ix][:,live]
            # P=I-11'/L implements the zero-sum constraint without choosing
            # a reference electrode; ridge removes the constant null direction.
            E=E-E.mean(1,keepdims=True)
            return np.column_stack((base,np.zeros(len(ix)),self.O[ix]-mu,E))
        m=np.atleast_1d(models)+2
        X=design(tr); U=design(te)
        if aux:
            assert np.max(abs(U[:,8:]))==0, 'validation electrode in training'
        Q=np.diag(np.r_[np.zeros(3),np.full(5,3.),np.full(len(live),1.2)])[:X.shape[1],:X.shape[1]]
        Q=np.repeat(Q[None],len(m),axis=0)
        for i,v in enumerate(m):
            indices=[0,1,v]
            Q[i,:3,:3]=self.pen[np.ix_(indices,indices)]
        return X,self.phys[tr][:,m].T,U,self.phys[te][:,m].T,Q
    def run(self,tr,te,models,y,aux=True,tol=2.e-11):
        assert len(y)==len(tr) and np.isfinite(y).all()
        X,trainZ,U,testZ,Q=self.setup(tr,te,models,aux)
        out=np.empty((len(trainZ),X.shape[1])); rel=np.empty(len(out)); it=np.empty(len(out),int)
        # Limit memory while using BLAS matrix multiplication for each weighted fit.
        for lo in range(0,len(out),12):
            b=slice(lo,lo+12)
            a=np.repeat(X[None],len(out[b]),axis=0)
            a[:,:,2]=trainZ[b]
            beta,niter,metric=solve(a,Q[b],y,tol)
            out[b]=beta; it[b]=niter; rel[b]=metric
        pred=U@out.T+testZ.T*out[:,2]
        assert np.isfinite(pred).all()
        return pred,out[:,:3],it,rel

def solve(a,q,y,tol):
    c=1.5
    at=a.transpose(0,2,1)
    norm=np.maximum(1.,np.max(np.abs(at@np.clip(y,-c,c)),axis=1))
    w=np.ones((len(a),len(y))); beta=np.zeros((len(a),a.shape[2]))
    for step in range(1,3001):
        lhs=at@(w[:,:,None]*a)+q
        rhs=at@(w*y)[:,:,None]
        beta=np.linalg.solve(lhs,rhs)
        r=(a@beta)[:,:,0]-y
        grad=at@np.clip(r,-c,c)[:,:,None]+q@beta
        stat=np.max(np.abs(grad[:,:,0]),axis=1)/norm
        if stat.max()<=tol:return beta[:,:,0],step,stat
        w=c/np.maximum(c,abs(r))
    raise RuntimeError(f'IRLS convergence failure: {stat.max()}')
