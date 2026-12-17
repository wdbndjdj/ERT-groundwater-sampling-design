"""Fixed mode comparison for BETWEEN-scan log-level contrasts. No D targets.

Run python -B wet_controls.py after the main data, split and mode-basis steps.
One process, single-threaded BLAS. Only wet_controls/ is written.
"""
from __future__ import annotations
import os
for env in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS",
            "VECLIB_MAXIMUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[env] = "1"

from collections import defaultdict
from hashlib import sha256
import json
import numpy as np
from scipy.linalg import solve
from ertstudy import HERE, CFG, H, linear, load_pairs, loadrows, writecsv, scores, jdump
from run_field import mask

OUT = HERE / "wet_controls"
PHYS = json.loads((HERE/"configs/inversion.json").read_text(encoding="utf-8"))
DELTA = float(PHYS["event_noise_scale"])
V0 = 100*float(PHYS["event_scale"])
RIDGE = (DELTA/V0)**2
MODES = ("uniform","shallow_sheet","screen_gaussian","west_translation")
SPECS = {"common":(0,), "shallow":(1,), "common_shallow":(0,1),
         "add_screen":(0,1,2), "add_west":(0,1,2,3), "blocks257":None}
CHALLENGES = (("common","shallow"),("common","common_shallow"),
              ("shallow","common_shallow"),("common_shallow","add_screen"),
              ("add_screen","add_west"),("common_shallow","add_west"),
              ("common_shallow","blocks257"),("add_west","blocks257"))


def check(b, msg):
    if not b: raise ValueError(msg)


def dump(name, rows):
    writecsv(OUT/name,rows)
    saved = loadrows(OUT/name)
    check(len(saved)==len(rows),name+" row count")
    return saved


def modes():
    rows=loadrows("identifiability/basis.csv")
    check([int(r["block0"]) for r in rows]==list(range(257)), "basis ordering")
    U=np.array([[float(r[k]) for k in MODES] for r in rows])
    check(np.array_equal(U[:,0],np.ones(257)) and
          np.array_equal(U[:,1],np.r_[np.tile([1.,0.,0.,0.],64),0.]), "basis grid")
    check(np.allclose(abs(U).max(0),1) and np.all(U[-1,1:]==0), "basis normalization")
    return U


def designs(S, U):
    out={}
    for name,which in SPECS.items():
        if which is None:
            out[name]=(S,H)
        else:
            B=U[:,which]
            out[name]=(S@B,B.T@H@B)
    return out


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


def solve_fold(design, U, tr, te, train_y, strength):
    # No observations other than an explicitly packed training vector.
    check(len(train_y)==len(tr) and np.isfinite(train_y).all(),"training label mismatch")
    res,diag,models={},{},{}
    for name,(A,h) in design.items():
        v,stats=huber(A[tr],train_y,strength*h)
        pred=A[te]@v
        check(np.isfinite(pred).all(), "nonfinite prediction")
        phys=v if SPECS[name] is None else U[:,SPECS[name]]@v
        check(np.allclose(pred,design["blocks257"][0][te]@phys,atol=1e-10),
              "nested design expansion")
        check(np.isclose(v@(h@v),phys@(H@phys),atol=1e-9), "physical penalty mismatch")
        res[name]=pred
        diag[name]=dict(**stats,parameter_count=len(v),v_rms=float(np.sqrt(np.mean(phys**2))),
                        max_abs_v=float(max(abs(phys))),penalty=float(.5*strength*v@(h@v)))
        models[name]=v
    return res,diag,models


def variants(p,e,base,fine):
    primary=mask(p,base,e)[0]
    joint=primary & fine.ok
    high=(np.min(abs(p.vol[e-1:e+2]),axis=(0,2))>=5)&(np.min(p.cur[e-1:e+2],axis=(0,2))>=5)
    return [("primary","base",primary,RIDGE),("common_coarse","base",joint,RIDGE),
            ("common_fine","fine",joint,RIDGE),("strong","base",primary & high,RIDGE),
            ("penalty_quarter","base",primary,RIDGE/4),("penalty_four","base",primary,RIDGE*4)]


def predict(p,base,fine,U):
    flags=p.folds["strict_fold"]
    bank={"base":designs(base.S,U),"fine":designs(fine.S,U)}
    held,params,checks,trace=[],[],[],[]
    for e in [3,9]:
        a,b=e-1,e+1
        setting=150 if e==3 else 200
        check(np.all(p.settings[a:b+1]==setting),"acquisition-setting drift")
        for variant,grid,valid,lam in variants(p,e,base,fine):
            done=np.zeros(len(p.keys),int)
            for k in range(1,6):
                tr,te=[np.flatnonzero(valid & cond) for cond in (flags!=k,flags==k)]
                done[te]+=1
                dip=lambda v: {tuple(q) for q in p.abmn[v].reshape(-1,2)}
                check(len(tr)>0 and len(te)>0 and dip(tr).isdisjoint(dip(te)), "overlap or empty fold")
                # Neither the intermediate epoch level nor D is a regressor.
                y=p.mean[b,tr]-p.mean[a,tr]
                pred,diagnostics,models=solve_fold(bank[grid],U,tr,te,y,lam)
                meta=dict(variant=variant,epoch=f"t{e:02d}",earlier=f"t{a:02d}",later=f"t{b:02d}",fold=k)
                if variant=="primary":
                    erased=p.mean.copy()
                    erased[:,flags==k]=np.nan
                    again,_,mdl=solve_fold(bank[grid],U,tr,te,erased[b,tr]-erased[a,tr],lam)
                    check(all(np.array_equal(pred[key],again[key]) and np.array_equal(models[key],mdl[key])
                              for key in SPECS), "held-out erasure failed")
                checks.append(dict(**meta,n_train=len(tr),n_test=len(te),n_shared_dipoles=0,
                                   setting=setting,grid=grid,ridge=lam,
                                   erased_endpoint_replay="passed" if variant=="primary" else "not_run",
                                   training_keys_sha256=sha256("\n".join(p.keys[tr]).encode()).hexdigest()))
                for name,v in models.items():
                    trace.append(dict(**meta,model=name,**diagnostics[name]))
                    if variant=="primary" or SPECS[name] is not None:
                        names=([f"block{j}" for j in range(257)] if SPECS[name] is None
                               else [MODES[j] for j in SPECS[name]])
                        params.extend(dict(**meta,model=name,parameter=t,coefficient=c)
                                      for t,c in zip(names,v,strict=True))
                for i,j in enumerate(te):
                    held.append(dict(**meta,pair_key=p.keys[j],row_index0=int(j),
                                     **{key:pred[key][i] for key in SPECS}))
            check(np.array_equal(done,valid.astype(int)),"not exactly one OOF prediction per admitted key")
    dump("fit_diagnostics.csv",trace)
    dump("coefficients.csv",params)
    dump("fold_support.csv",checks)
    return dump("predictions.csv",held)


def score(p,held):
    grouped=defaultdict(list)
    for r in held:
        grouped[r["variant"],r["epoch"],int(r["fold"])].append(r)
    folds,targets=[],[]
    for (variant,epoch,k),rows in grouped.items():
        e=int(epoch[1:])
        idx=np.array([int(r["row_index0"]) for r in rows])
        check(list(p.keys[idx])==[r["pair_key"] for r in rows] and np.all(p.folds["strict_fold"][idx]==k),
              "prediction re-read key or fold drift")
        y=p.mean[e+1,idx]-p.mean[e-1,idx]
        if variant=="primary":
            for j,v in zip(idx,y,strict=True):
                targets.append(dict(epoch=epoch,fold=k,pair_key=p.keys[j],L_earlier=p.mean[e-1,j],
                                    L_later=p.mean[e+1,j],delta_L=v))
        for model in SPECS:
            obs=np.array([float(r[model]) for r in rows])
            stats=scores(y,obs)
            folds.append(dict(variant=variant,epoch=epoch,fold=k,model=model,**stats,
                              max_abs_error=float(max(abs(y-obs)))))
    dump("primary_targets.csv",targets)
    dump("fold_scores.csv",folds)
    summaries,changes=[],[]
    for variant,epoch in dict.fromkeys((r["variant"],r["epoch"]) for r in folds):
        values={}
        for model in SPECS:
            sub=[r for r in folds if (r["variant"],r["epoch"],r["model"])==(variant,epoch,model)]
            check([r["fold"] for r in sub]==list(range(1,6)), "fold coverage")
            values[model]={key:np.array([r[key] for r in sub]) for key in ("mdae","mae","rmse","p90","bias","hit")}
            summaries.append(dict(variant=variant,epoch=epoch,model=model,n_total=sum(r["n"] for r in sub),
                                  **{key:float(v.mean()) for key,v in values[model].items()},
                                  max_abs_error=max(r["max_abs_error"] for r in sub)))
        for ref,test in CHALLENGES:
            errors={metric:values[ref][metric]-values[test][metric] for metric in ("mdae","mae","rmse","p90")}
            d=errors["mdae"]
            changes.append(dict(variant=variant,epoch=epoch,reference=ref,candidate=test,
                                mdae_gain=d.mean(),gain_pct=100*d.mean()/values[ref]["mdae"].mean(),
                                mdae_folds_better=int((d>0).sum()),mdae_min_gain=min(d),mdae_max_gain=max(d),
                                mae_gain=errors["mae"].mean(),mae_folds_better=int((errors["mae"]>0).sum()),
                                rmse_gain=errors["rmse"].mean(),p90_gain=errors["p90"].mean()))
    dump("scores.csv",summaries)
    dump("comparisons.csv",changes)
    return summaries


def main():
    OUT.mkdir(exist_ok=True)
    check(DELTA==1.5 and V0==12 and CFG["primary_fold"]=="strict_fold","frozen setup changed")
    U=modes()
    p=load_pairs()
    base,fine=linear(p),linear(p,"fine_grid")
    held=predict(p,base,fine,U)
    summary=score(p,held)
    files=["configs/study.json","configs/inversion.json","data/derived/observations.csv",
           "data/derived/electrodes.csv","split_audit/pair_folds.csv","identifiability/basis.csv",
           "dc3d.py","ertstudy.py","run_field.py","wet_controls.py"]
    info=dict(target="L_later minus L_earlier: 100 log resistance contrast, not within-scan D",
              delta=DELTA,prior_scale_100ln=V0,lambda_primary=RIDGE,
              information="training endpoints only; all three epochs for common eligibility, no test-dependent trimming",
              fold="strict_fold",out_of_fold_rows=len(held),n_models=len(SPECS),
              primary_erasure_tests=2*5*len(SPECS),
              inputs_sha256={s:sha256((HERE/s).read_bytes()).hexdigest() for s in files},
              csv_sha256={f.name:sha256(f.read_bytes()).hexdigest() for f in sorted(OUT.glob("*.csv"))})
    jdump(OUT/"checks.json",info)
    check(json.loads((OUT/"checks.json").read_text(encoding="utf-8"))==info, "JSON round trip")
    print("epoch model n MdAE MAE RMSE")
    for r in summary:
        if r["variant"]=="primary":
            print(r["epoch"],r["model"],r["n_total"],*(f"{r[x]:.6f}" for x in ("mdae","mae","rmse")))


if __name__=="__main__":
    main()
