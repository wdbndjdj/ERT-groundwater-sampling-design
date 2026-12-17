"""Companion numerical helper; unused field-site pipeline omitted."""
import numpy as np
from scipy.linalg import solve
DELTA = 1.5
RIDGE = 1.0 / 64.0

def huber(X, y, P):
    """Strictly convex Huber ridge, damped semismooth Newton iterations."""
    def objective(beta):
        u=abs(X@beta-y)
        return np.where(u<=DELTA,.5*u*u,DELTA*(u-.5*DELTA)).sum()+.5*beta@(P@beta)
    gram=X.T@X
    beta=solve(gram+P,X.T@y,assume_a="pos")
    scale=max(1.,np.linalg.norm(X.T@np.clip(y,-DELTA,DELTA),np.inf))
    for it in range(101):
        residual=X@beta-y
        gradient=X.T@np.clip(residual,-DELTA,DELTA)+P@beta
        rel=np.linalg.norm(gradient,np.inf)/scale
        if rel<1.e-8:
            return beta,dict(iterations=it,train_loss=float(objective(beta)),
                             relative_grad_inf=float(rel),n_linear_tail=int((abs(residual)>DELTA).sum()))
        core=abs(residual)<DELTA
        if core.sum()>.5*len(core):
            tail=X[~core]
            Hess=gram-tail.T@tail+P
        else:
            xx=X[core]
            Hess=xx.T@xx+P
        step=solve(Hess,-gradient,assume_a="pos")
        val=objective(beta)
        for j in range(40):
            rate=2.**(-j)
            trial=beta+rate*step
            if objective(trial)<=val+1.e-4*rate*(step@gradient)+1.e-13*max(1.,abs(val)):
                beta=trial
                break
        else:
            raise ArithmeticError("Huber line search failed")
    raise ArithmeticError("Huber first-order convergence failed")
