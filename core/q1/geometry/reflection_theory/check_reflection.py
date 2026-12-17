"""Small reproducible checks for the reflection note. No survey outcomes.

NumPy only. The curvature certificate at any trial vector is independent of
the illustrative Huber solver used in the tests below.
"""
import os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[k]='1'
from itertools import combinations,product
import json
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent


def grid_orbits():
    """Reflect the 117 integer coordinates in each complementary well line."""
    wells=np.array([[0,5],[14,5],[7,0],[7,10]],int)
    q=np.array(list(product(range(1,14),range(1,10))))
    result=[]
    for k,test in enumerate(combinations(range(4),2),1):
        a,b=np.delete(wells,test,axis=0)
        n=(b-a)[::-1]*np.array([-1,1])
        den=int(n@n)
        scaled=q*den-2*((q-a)@n)[:,None]*n
        matches=np.all(q[None,:,:]*den==scaled[:,None,:],axis=2)
        paired=int(np.triu(matches,1).sum());fixed=int(np.trace(matches))
        assert np.array_equal(matches,matches.T)
        result.append(dict(fold=k,training_line=[a.tolist(),b.tolist()],
                      pairs=paired,fixed=fixed,absent=len(q)-2*paired-fixed))
    assert [r['pairs'] for r in result]==[54,0,0,0,0,52]
    return result


def asymmetric():
    """Point-sensitivity counterexample; suppress 1/(4 pi sigma) Green factors."""
    A,B,C,M,N=np.array([[0.,0.,1.],[0.,1.,1.],[0.,0.,2.],[0.,1.,2.],[0.,1.,3.]])
    def poles(a):return (a,a*[1.,1.,-1.])
    def potential(a,s):return sum(1./np.linalg.norm(s-t) for t in poles(a))
    def grad(a,s):return sum(-(s-t)/np.linalg.norm(s-t)**3 for t in poles(a))
    def base(a):return (potential(a,M)-potential(a,N))-(potential(B,M)-potential(B,N))
    def kernel(a,s):return -(grad(a,s)-grad(B,s))@(grad(M,s)-grad(N,s))
    def trial(eps):
        a=A+[eps,0.,0.]
        return np.array([[kernel(p,np.array([x,0.,1.])) for x in (1.,-1.)] for p in (a,C)])
    s=3**-1.5-6**-1.5+11**-1.5-18**-1.5
    t=3**-1.5-3*11**-1.5-2*6**-1.5+4*18**-1.5
    gap=-2.*((2.-2.*5**-2.5)*s-6.*5**-2.5*t)
    finite=(trial(1.e-6)-trial(-1.e-6))/(2.e-6)
    deriv=finite[0,0]-finite[0,1]
    assert abs(deriv-gap)<1.e-8
    assert min(abs(base(A)),abs(base(C)))>.2
    z=trial(0.);u=trial(.01)
    assert np.array_equal(z[:,0],z[:,1]) and abs(np.linalg.det(u))>1.e-5
    return dict(uniform_transfers=[base(A),base(C)],symmetric=z.tolist(),
                derivative=gap,fd_derivative=deriv,displaced=u.tolist(),
                displaced_determinant=np.linalg.det(u))


def certificate(X,P,y,b,Z,delta=1.5,steps=8):
    """Bounds on |Z(beta_opt-b)| for Huber + 0.5 beta' P beta, P positive.

    Return equal-weight MAE, sup norm and coefficient Euclidean bounds for
    each refinement, starting at ridge-only curvature. Passing any adequate
    square-root or generalized-inverse precision is NOT equivalent; pass P.
    """
    e=X@b-y
    g=X.T@np.clip(e,-delta,delta)+P@b
    rows=[]
    A=P.copy()
    for k in range(steps+1):
        L=np.linalg.cholesky(A)
        r=np.linalg.norm(np.linalg.solve(L,g))
        test=np.linalg.solve(L,Z.T).T
        lever=np.linalg.norm(test,axis=1)
        c=min(lever.mean(),np.linalg.norm(test,ord=2)/np.sqrt(len(Z)))
        rows.append([r*c,r*max(lever),r/np.sqrt(np.linalg.eigvalsh(A)[0])])
        if k==steps:break
        train_bound=r*np.linalg.norm(np.linalg.solve(L,X.T).T,axis=1)
        room=np.maximum(0.,delta-abs(e))
        # A zero-length row movement contributes zero in the chord, so the
        # default omega=0 is conservative whether the row is active or not.
        omega=np.minimum(1.,np.divide(room,train_bound,out=np.zeros_like(room),where=train_bound>0))
        A=P+X.T@(X*omega[:,None])
    return np.array(rows)


def huber(X,P,y,delta=1.5):
    """Independent tiny-example fit. It is not needed to call certificate()."""
    b=np.linalg.solve(X.T@X+P,X.T@y)
    def value(v):
        z=abs(X@v-y);q=np.minimum(z,delta)
        return q@(z-.5*q)+.5*v@P@v
    for _ in range(60):
        e=X@b-y
        g=X.T@np.clip(e,-delta,delta)+P@b
        if max(abs(g))<1.e-10:return b
        active=X[abs(e)<delta]
        step=np.linalg.solve(P+active.T@active,g)
        alpha=1.
        while value(b-alpha*step)>value(b)-.001*alpha*step@g+1.e-12:
            alpha*=.5
            if alpha<1.e-12:raise AssertionError('line search')
        b-=alpha*step
    raise AssertionError('Huber convergence')


def stress():
    r=np.random.default_rng(23173)
    cases=[]
    for scale in (1.e-6,1.e-4,.01,.1):
        panel=[]
        for k in range(24):
            X=r.normal(size=(160,7))
            y=X@r.normal(size=7)+r.normal(size=160)
            y[:20]+=r.normal(size=20)*8.
            Z=r.normal(size=(60,7))
            Z[:,2]*=-1.
            P=np.diag([.1,.2,.05,3.,3.,1.2,1.2])
            b=huber(X,P,y)
            X[:,2]+=scale*r.normal(size=160)
            P[2,2]*=(1.+scale)
            c=huber(X,P,y)
            residual=abs(Z@(c-b))
            true=np.array([residual.mean(),residual.max(),np.linalg.norm(c-b)])
            bounds=certificate(X,P,y,b,Z)
            if (true>bounds+1.e-10).any():raise AssertionError((true,bounds))
            panel.append(np.r_[bounds[0,0],bounds[-1,0],true[0]])
        a=np.array(panel)
        cases.append(dict(design_scale=scale,examples=len(a),median_ridge=float(np.median(a[:,0])),
                          median_refined=float(np.median(a[:,1])),median_actual=float(np.median(a[:,2])),
                          median_refined_over_actual=float(np.median(a[:,1]/a[:,2]))))
    return cases


def identities():
    rng=np.random.default_rng(7551)
    err=0.
    for j in range(60):
        u,v,y=rng.normal(size=(3,130))
        w=rng.uniform(.01,1.,size=len(y));w/=sum(w)
        loss=lambda a:w@abs(y-a)
        D=.5*(w@abs(u-v));C=(loss(v)-loss(u))/(2.*D)
        box=np.clip(y,np.minimum(u,v),np.maximum(u,v))
        E=loss(box);mid=.5*(u+v)
        err=max(err,abs(loss(v)-E-D*(1.+C)),abs(loss(u)-E-D*(1.-C)),
                abs(loss(mid)-E-w@abs(box-mid)))
        assert E+D*abs(C)-1.e-12<=loss(mid)<=E+D+1.e-12
    # A median is not a norm: two disjoint sets of exact rows can each cover
    # a majority because the two model predictions agree on one row.
    u=np.zeros(3);v=np.array([0.,1.,1.]);a=np.array([0.,0.,1.])
    assert np.median(abs(u-v))==1. and max(np.median(abs(a-u)),np.median(abs(a-v)))==0.
    return dict(tested=60,identity_max_abs_error=err,median_counterexample=True)


def main():
    report=dict(grid=grid_orbits(),asymmetry=asymmetric(),loss=identities(),huber=stress())
    out=HERE/'checks.json'
    out.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n',encoding='utf8')
    assert json.loads(out.read_text(encoding='utf8'))==report
    print(report['asymmetry']);print(report['huber']);print(report['loss'])

if __name__=='__main__':main()
