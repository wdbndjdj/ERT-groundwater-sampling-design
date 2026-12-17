"""Standalone nested smooth ERT comparison. NumPy and SciPy only; no file IO.

Set OPENBLAS_NUM_THREADS=1, MKL_NUM_THREADS=1 and OMP_NUM_THREADS=1 before
starting Python. Array conventions, support assumptions and examples: API.md.
"""
from __future__ import annotations
from dataclasses import dataclass
import numpy as np
from scipy import linalg as la


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


@dataclass(frozen=True)
class Protocol:
    delta: float = 1.5
    tau: float = 1/64.
    order_precision: float = 3.
    electrode_precision: float = 1.2
    grid: tuple = tuple(float(2.**j) for j in range(-14,5,2))
    tie: float = 1e-10
    gradient_tol: float = 1e-9
    include_reduced_limit: bool = True


@dataclass(frozen=True)
class Partition:
    train: np.ndarray
    test: np.ndarray
    inner: dict


def strict_splits(abmn, folds, eligible, outer):
    """Return global outer indices and nested indices local to the outer training vector."""
    abmn=np.asarray(abmn)
    folds=np.asarray(folds)
    valid=np.asarray(eligible)
    require(abmn.ndim==2 and abmn.shape[1]==4, "ABMN must have four columns")
    require(folds.ndim==1 and folds.shape==valid.shape==(len(abmn),),"misaligned keys")
    require(valid.dtype.kind=="b","pass a Boolean eligibility mask")
    ids=np.unique(folds)
    require(outer in ids and len(ids)>=3,"at least three fixed outer groups required")
    blind=np.unique(abmn[folds==outer])
    geo=~np.isin(abmn,blind).any(axis=1)
    tr=np.flatnonzero(geo & valid)
    te=np.flatnonzero((folds==outer) & valid)
    require(min(len(tr),len(te))>0 and not np.intersect1d(abmn[tr],blind).size,
            f"outer fold {outer}: empty or overlapping train/test after purge")
    validation=np.zeros(len(tr),int)
    inside={}
    for j in ids[ids!=outer]:
        hidden=np.unique(abmn[(folds==j)&geo])
        fit=np.flatnonzero(~np.isin(abmn[tr],hidden).any(1))
        val=np.flatnonzero(folds[tr]==j)
        require(min(len(fit),len(val))>0 and not np.intersect1d(abmn[tr[fit]],hidden).size,
                f"outer {outer}, inner {j}: empty or overlapping train/validation after purge")
        validation[val]+=1
        inside[j]=(fit,val)
    require((validation==1).all(),"inner validation coverage")
    return Partition(tr,te,inside)


def explicit_split(abmn, eligible, train_indices, test_indices, inner_pairs,
                   *, require_coverage=True):
    """Validate globally indexed eligible rows, pack inner splits in training order.

    The caller, not this routine, defines any geometry-first purging. In particular
    this cannot infer a borehole from an electrode ID. Always reject electrode
    reuse across the supplied train/test and inner train/validation partitions.
    Empty validation groups are skipped. Nonempty validation groups may neither
    overlap nor lack a training set.
    """
    n=len(abmn)
    def indices(data, *, allow_empty=False):
        a=np.asarray(data)
        require(a.ndim==1,"pass one-dimensional global indices")
        if a.dtype.kind=="b":
            require(len(a)==n,"boolean index length must equal number of rows")
            a=np.flatnonzero(a)
        if len(a)==0 and allow_empty:
            return np.empty(0,dtype=int)
        require(len(a)>0 and a.dtype.kind in "iu" and a.min()>=0 and a.max()<n,
                "nonempty in-bounds integer index required")
        require(len(np.unique(a))==len(a) and eligible[a].all(),"duplicate or ineligible row")
        return a.astype(np.intp,copy=True)
    tr,te=indices(train_indices),indices(test_indices)
    require(not np.intersect1d(abmn[tr],abmn[te]).size,"outer electrode overlap")
    local=np.full(n,-1,int)
    local[tr]=np.arange(len(tr))
    coverage=np.zeros(len(tr),int)
    groups={}
    for j,(it,iv) in enumerate(inner_pairs,1):
        v=indices(iv,allow_empty=True)
        if len(v)==0:
            continue
        t=indices(it)
        require((local[t]>=0).all() and (local[v]>=0).all(),"inner row outside outer training")
        require(not np.intersect1d(abmn[t],abmn[v]).size,"inner electrode overlap")
        groups[j]=(local[t],local[v])
        coverage[local[v]]+=1
    require(len(groups)>0 and (coverage<=1).all(),"no inner splits or repeated validation")
    if require_coverage:
        require((coverage==1).all(),"incomplete inner validation coverage")
    return Partition(tr,te,groups)


def solve_huber(X, y, precision, protocol):
    """Damped convex Huber ridge in supplied coordinates; returns slope and diagnostics."""
    delta=protocol.delta
    gram=X.T@X
    regular=gram+precision
    beta=la.solve(regular,X.T@y,assume_a="pos")
    scale=max(1.,np.linalg.norm(X.T@np.clip(y,-delta,delta),np.inf))
    def objective(b):
        u=np.abs(X@b-y)
        t=np.minimum(u,delta)
        return float(t@(u-.5*t)+.5*b@(precision@b))
    for iteration in range(151):
        residual=X@beta-y
        grad=X.T@np.clip(residual,-delta,delta)+precision@beta
        rel=float(np.max(abs(grad))/scale)
        if rel<protocol.gradient_tol:
            return beta,dict(relative_gradient=rel,iterations=iteration,
                             linear_tail=int((abs(residual)>delta).sum()))
        central=abs(residual)<delta
        if central.sum()*2>len(y):
            tail=X[~central]
            hessian=regular-tail.T@tail
        else:
            core=X[central]
            hessian=precision+core.T@core
        direction=la.solve(hessian,-grad,assume_a="pos")
        val=objective(beta)
        for j in range(42):
            step=2.**(-j)
            trial=beta+step*direction
            if objective(trial)<=val+1e-4*step*(direction@grad)+1e-13*max(1.,abs(val)):
                beta=trial
                break
        else:
            raise ArithmeticError("failed Huber line search")
    raise ArithmeticError("Huber gradient above tolerance")


class SmoothComparison:
    """No response is accepted during construction. Geometry may span any number of blocks."""
    families=("smooth","background","informed")

    def __init__(self, S, H, U, abmn, folds=None, eligible=None, order=None, *, n_electrodes=None,
                 protocol=Protocol()):
        self.p=p=protocol
        params=(p.delta,p.tau,p.order_precision,p.electrode_precision,p.gradient_tol)
        require(min(params)>0 and np.isfinite(params).all() and 0<=p.tie<1e-4,
                "invalid protocol constants")
        require(len(p.grid)>0 and np.isfinite(p.grid).all() and min(p.grid)>0
                and len(set(p.grid))==len(p.grid),"invalid lambda grid")
        self.S=np.asarray(S,dtype=float)
        self.H=np.asarray(H,dtype=float)
        self.U=np.asarray(U,dtype=float)
        self.abmn=np.asarray(abmn)
        self.folds=None if folds is None else np.asarray(folds)
        n,d=self.S.shape
        self.valid=np.ones(n,dtype=bool) if eligible is None else np.asarray(eligible)
        self.O=np.empty((n,0)) if order is None else np.asarray(order,dtype=float)
        require(self.abmn.shape==(n,4) and self.abmn.dtype.kind in "iu" and
                self.abmn.min()>=0 and (np.diff(np.sort(self.abmn,axis=1),axis=1)>0).all(),
                "four distinct nonnegative integer electrodes per key are required")
        if n_electrodes is not None:
            require(self.abmn.max()<n_electrodes,"electrode index out of bounds")
        require(self.valid.dtype.kind=="b" and self.valid.shape==(n,) and
                (self.folds is None or self.folds.shape==(n,)),
                "Boolean mask and optional fold labels must align with rows")
        require(d>=3 and self.U.shape==(d,3) and self.H.shape==(d,d) and
                self.O.ndim==2 and self.O.shape[0]==n, "geometry or design dimensions")
        require(np.isfinite(self.U).all() and np.isfinite(self.S[self.valid]).all()
                and np.isfinite(self.O[self.valid]).all() and np.isfinite(self.H).all(),
                "nonfinite eligible design")
        require(np.allclose(self.H,self.H.T,rtol=1e-12,atol=1e-13),"asymmetric H")
        la.cholesky(self.H)
        B=self.U[:,:2]
        K=self.H@B
        self.base_projector=K@la.solve(B.T@K,K.T,assume_a="pos")
        r=(self.H-self.base_projector)@self.U[:,2]
        norm2=float(self.U[:,2]@r)
        require(norm2>1e-12*max(1.,float(self.U[:,2]@self.H@self.U[:,2])),
                "screen lies in the base span; no independent direction")
        self.preferred=np.outer(r,r)/norm2

    def split(self, outer):
        require(self.folds is not None,"pass folds for automatic splitting or use fit_partition")
        return strict_splits(self.abmn,self.folds,self.valid,outer)

    def _nuisance(self, train, test):
        active=np.unique(self.abmn[train])
        require(not np.intersect1d(active,self.abmn[test]).size, "overlapping electrodes")
        # Dense, zero-based local incidence eliminates any dependence on global
        # numbering and does not allocate columns for electrodes unseen in training.
        E=np.zeros((len(train),len(active)))
        E[np.arange(len(train))[:,None],np.searchsorted(active,self.abmn[train])]=.25
        hel=E@la.helmert(len(active)).T
        o=self.O.shape[1]
        centre=self.O[train].mean(0)
        tr=np.column_stack((self.O[train]-centre,hel))
        te=np.column_stack((self.O[test]-centre,np.zeros((len(test),hel.shape[1]))))
        pn=np.diag(np.r_[np.full(o,self.p.order_precision),np.full(hel.shape[1],self.p.electrode_precision)])
        return tr,te,pn

    def physical_design(self, family, lam):
        """Return full (None) or reduced coefficient lift and corresponding precision."""
        p=self.p
        require(family in self.families,"unknown family")
        if lam==np.inf:
            require(family!="smooth","isotropic smooth has no reduced limit")
            B=self.U[:,:(2 if family=="background" else 3)]
            return B,p.tau*B.T@self.H@B
        require(np.isfinite(lam) and lam>0,"lambda must be positive")
        P=lam*self.H
        if family!="smooth":
            P=P+(p.tau-lam)*self.base_projector
        if family=="informed":
            P=P-lam*lam/(lam+p.tau)*self.preferred
        return None,P

    def _fit(self, train, test, y, nuisance, family, lam):
        lift,precision=self.physical_design(family,lam)
        ntr,nte,pn=nuisance
        X=self.S[train] if lift is None else self.S[train]@lift
        d=X.shape[1]
        coef,diag=solve_huber(np.column_stack((X,ntr)),y,la.block_diag(precision,pn),self.p)
        physical=coef[:d] if lift is None else lift@coef[:d]
        pred=self.S[test]@physical+nte@coef[d:]
        require(np.isfinite(pred).all(),"nonfinite prediction")
        return pred,physical,dict(**diag,n_physical=d)

    def fit_outer(self, outer, y_train, *, aggregation="mean"):
        """Accept only packed outer-training responses in self.split(outer).train order."""
        return self._fit_split(self.split(outer),y_train,aggregation)

    def fit_partition(self, train_indices, test_indices, inner_pairs, y_train, *,
                      aggregation="mean", require_coverage=True):
        """Use a fixed list of (train,validation) pairs, all indices GLOBAL.

        y_train is packed in the supplied train_indices order; no outer labels.
        aggregation='mean': equal-weight mean of validation group medians.
        aggregation='pooled': median of all validation absolute errors, once each.
        """
        s=explicit_split(self.abmn,self.valid,train_indices,test_indices,inner_pairs,
                         require_coverage=require_coverage)
        return self._fit_split(s,y_train,aggregation)

    def _fit_split(self, s, y_train, aggregation):
        require(aggregation in ("mean","pooled"),"aggregation must be mean or pooled")
        y=np.asarray(y_train,dtype=float)
        require(y.shape==s.train.shape and np.isfinite(y).all(),"pass finite packed training responses only")
        options={m:tuple(self.p.grid)+((np.inf,) if m!="smooth" and self.p.include_reduced_limit else ())
                 for m in self.families}
        losses={(family,lam):[] for family in options for lam in options[family]}
        inner=[]
        for j,(it,iv) in s.inner.items():
            tr,va=s.train[it],s.train[iv]
            nz=self._nuisance(tr,va)
            train=y[it]
            for (family,lam),values in losses.items():
                pred,_,diag=self._fit(tr,va,train,nz,family,lam)
                errors=np.abs(pred-y[iv])
                loss=float(np.median(errors))
                values.append(loss if aggregation=="mean" else errors)
                inner.append(dict(fold=j,family=family,lam=lam,n_train=len(tr),n_valid=len(va),
                                  mdae=loss,**diag))
        selected,tuning={},{}
        for m,grid in options.items():
            scores={l:float(np.mean(losses[m,l]) if aggregation=="mean" else
                            np.median(np.concatenate(losses[m,l]))) for l in grid}
            tuning[m]=scores
            selected[m]=max(l for l in grid if scores[l]<=min(scores.values())+self.p.tie)
        refits={"base":("background",np.inf),"well":("informed",np.inf),
                **{m:(m,l) for m,l in selected.items()},"matched":("informed",selected["background"])}
        nz=self._nuisance(s.train,s.test)
        pred,physical,diagnostics={},{},{}
        for name,(family,lam) in refits.items():
            pr,v,diag=self._fit(s.train,s.test,y,nz,family,lam)
            pred[name]=pr
            physical[name]=v
            diagnostics[name]=dict(**diag,lam=lam)
        indices={j:(s.train[t],s.train[v]) for j,(t,v) in s.inner.items()}
        return dict(train=s.train.copy(),test=s.test.copy(),inner_indices=indices,
                    predictions=pred,physical=physical,selected=selected,aggregation=aggregation,
                    diagnostics=diagnostics,inner=inner,tuning=tuning)
