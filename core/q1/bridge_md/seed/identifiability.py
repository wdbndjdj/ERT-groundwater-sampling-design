#!/usr/bin/env python3
"""Design-only projection audit and an algebraic paired-GLS demonstration.
Run: python -B identifiability.py [--check] [--check-field]
"""
import os
import sys
sys.dont_write_bytecode = True
for var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS",
            "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[var] = "1"
import argparse
import csv
import hashlib
import io
import json
import numpy as np
import scipy
import scipy.linalg as la

from ertstudy import HERE, CFG, H, REF, load_pairs, linear, nuisance
from run_field import mask

OUT = HERE / "identifiability"
NAMES = ("uniform", "screen_gaussian", "shallow_sheet", "west_translation")
CENTRE = np.array([10.43754, 10.74988, 1.75])
WIDTH = np.array([1.25, 1.25, .45])
EPS = np.finfo(float).eps


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def mode_basis():
    axes = [np.array(CFG["block_" + a], float) for a in "xyz"]
    midpoints = [(a[1:] + a[:-1])/2 for a in axes]
    # C order = ertstudy.basis ravel_multi_index, then one common exterior.
    xyz = np.stack(np.meshgrid(*midpoints, indexing="ij"), axis=-1).reshape(-1, 3)
    q = xyz - CENTRE
    g = np.exp(-.5 * np.sum((q / WIDTH)**2, axis=1))
    # Westward derivative d/ds of centre C-s e_x, not a recovered velocity.
    west = -q[:,0] * g / WIDTH[0]**2
    shallow = (xyz[:,2] < .70).astype(float)
    U = np.column_stack([np.ones(len(g)+1), np.r_[g,0.],
                         np.r_[shallow,0.], np.r_[west,0.]])
    U /= np.max(np.abs(U),axis=0)
    require(U.shape == (H.shape[0],4), "unexpected mode basis")
    records=[]
    for i,u in enumerate(U):
        x,y,z = xyz[i] if i < len(xyz) else ("","","")
        records.append(dict(block0=i,x_m=x,y_m=y,z_m=z,region="inner" if i<len(xyz)
                            else "exterior", **dict(zip(NAMES,u))))
    return U, records


def orthogonal_columns(N):
    u,s,_ = la.svd(N,full_matrices=False,check_finite=True)
    return u[:,s > EPS*max(N.shape)*s[0]]


def projection(A, B, lag, U, gain, base):
    N = np.column_stack([B,lag]) if gain else B
    Q = orthogonal_columns(N)
    X = A - Q @ (Q.T @ A)
    require(la.norm(Q.T@X)/la.norm(A) < 1e-10, "projection is not orthogonal")
    meta = dict(**base,free_linear_gain=int(gain))
    # Use X, NOT X'X, to count singular values so weak modes are not squared away.
    _,s,Vh = la.svd(X,full_matrices=False,check_finite=True)
    tol = EPS*max(X.shape)*s[0]
    rank = int(np.sum(s > tol))
    require(len(s)==A.shape[1] and s[0]>0, "unexpected m < n or zero design")
    info = X.T@X
    ridge = float(CFG["rate_ridge"])
    penalized = info + ridge*H
    chol = la.cho_factor(penalized,lower=True)
    edf = float(np.trace(la.cho_solve(chol,info)))
    min_curvature = float(la.eigvalsh(penalized,subset_by_index=(0,0))[0])
    require(0 < edf <= rank+1e-6 and min_curvature>0, "invalid ridge diagnostic")
    spectrum = [dict(**meta,index1=j+1,sigma=v,relative=v/s[0]) for j,v in enumerate(s)]
    energy = s*s
    raw = A@U
    projected = X@U
    abs_norm = la.norm(raw,axis=0)
    require(np.min(abs_norm)>0, "zero diagnostic response")
    eta = la.norm(projected,axis=0)/abs_norm
    require(np.max(eta) <= 1+1e-10,"projection increased norm")
    # In the presence of a free gain the homogeneous column belongs to nuisance.
    if gain:
        require(eta[0]<1e-8,"homogeneous mode should be exactly confounded")
    # Remove roundoff from the known uniform null for the optional 4-mode test.
    denoised = projected.copy()
    if gain:
        denoised[:,0] = 0.
    modes=[]
    for i,name in enumerate(NAMES):
        rest=np.delete(denoised,i,axis=1)
        q=orthogonal_columns(rest)
        unique=projected[:,i]-q@(q.T@projected[:,i])
        # Nullspace fraction is for the parameter functional u'v, not for Au.
        null_fraction=la.norm(Vh[rank:]@U[:,i])/la.norm(U[:,i])
        # Unavoidable lower bound on the unidentifiable functional component
        # under a free gain follows analytically from the homogeneous null.
        bound=abs(U[:,0]@U[:,i])/(la.norm(U[:,0])*la.norm(U[:,i])) if gain else 0.
        modes.append(dict(**meta,mode=name,eta=eta[i],energy_fraction=eta[i]**2,
                     raw_rms=abs_norm[i]/np.sqrt(len(X)),
                     projected_rms=la.norm(projected[:,i])/np.sqrt(len(X)),
                     eta_after_other_three=la.norm(unique)/abs_norm[i],
                     numerical_null_fraction=null_fraction,uniform_null_lower_bound=bound))
    summary=dict(**meta,nuisance_cols=N.shape[1],nuisance_rank=Q.shape[1],parameters=A.shape[1],
                 rank_tol=tol,rank=rank,rank_1pct=int(np.sum(s >= .01*s[0])),
                 stable_rank=energy.sum()/energy[0],sigma_max=s[0],sigma_min=s[-1],
                 sigma_last_nonzero=s[rank-1],sigma_ratio_min_max=s[-1]/s[0],
                 ridge_lambda=ridge,ridge_edf=edf,ridge_min_curvature=min_curvature,
                 uniform_relative_residual=eta[0])
    return summary,spectrum,modes


def gls(y,X,C):
    L=la.cholesky(C,lower=True)
    A=la.solve_triangular(L,X,lower=True)
    z=la.solve_triangular(L,y,lower=True)
    beta,_,rank,_=la.lstsq(A,z,lapack_driver="gelsd")
    require(rank==X.shape[1],"GLS demonstration rank deficient")
    residual=z-A@beta
    cov=la.cho_solve(la.cho_factor(A.T@A),np.eye(X.shape[1]))
    return beta,cov,float(residual@residual)


def relative(a,b):
    return float(la.norm(a-b)/max(la.norm(a),1e-15))


def gls_example(p,lin,U,train,median_dt):
    # Deterministically spaced indices of the t03 fold-1 training population.
    e=3
    ix=np.flatnonzero(train)
    select=ix[np.linspace(0,len(ix)-1,32,dtype=int)]
    n=len(select)
    require(len(set(select))==n and np.all(p.folds["strict_fold"][select]!=1),
            "incorrect GLS selection")
    f=np.column_stack([np.ones(n),lin.S[select]@U[:,1],lin.S[select]@U[:,2]])
    s=p.dt[e,select]/median_dt
    # Homogeneous static prediction is a fixed offset, not inferred from test rows.
    offset=100*np.log(np.abs(REF*p.g[select]))
    y=(p.logR[e,select]-offset[:,None]).reshape(-1)
    t=(s[:,None]*np.array([-.5,.5])).reshape(-1)
    F=np.repeat(f,2,axis=0)
    X=np.column_stack([F,t[:,None]*F])
    names=["intercept","static_screen","static_shallow","rate_intercept","rate_screen","rate_shallow"]
    T=np.kron(np.eye(n),np.array([[.5,.5],[-1.,1.]]))
    k=np.arange(n)
    se=.60+.20*(k%4)
    sl=1.50+.17*(k%5)
    rho=.35
    blocks=[np.array([[a*a,rho*a*b],[rho*a*b,b*b]]) for a,b in zip(se,sl)]
    C=la.block_diag(*blocks)
    Ct=T@C@T.T
    require(np.allclose(np.diag(Ct[0::2,1::2]),(sl**2-se**2)/2),
            "incorrect midpoint-difference covariance")
    require(np.allclose(np.diag(Ct)[0::2],(se**2+sl**2+2*rho*se*sl)/4) and
            np.allclose(np.diag(Ct)[1::2],se**2+sl**2-2*rho*se*sl),"incorrect transformed variance")
    a,ca,qa=gls(y,X,C)
    b,cb,qb=gls(T@y,T@X,Ct)
    bad,_,_=gls(T@y,T@X,np.diag(np.diag(Ct)))
    rb=y-X@bad
    q_bad=float(rb@la.solve(C,rb,assume_a="pos"))
    checks=dict(beta_rel=relative(a,b),covariance_rel=relative(ca,cb),
                fitted_rel=relative(X@a,X@b),objective_rel=abs(qb-qa)/qa)
    require(max(checks.values())<1e-9,"GLS reparameterization mismatch")
    require(q_bad>qa*(1+1e-8),"diagonal counterexample failed")
    rows=[]
    for i,j in enumerate(select):
        rows.append(dict(index0=i,epoch="t03",held_fold=1,pair_key=p.keys[j],
            assigned_fold=int(p.folds["strict_fold"][j]),row_early=int(p.rid[e,j,0]),
            row_late=int(p.rid[e,j,1]),log100_early=p.logR[e,j,0],log100_late=p.logR[e,j,1],
            log100_offset=offset[i],lag_normalized=s[i],screen_sensitivity=f[i,1],
            shallow_sensitivity=f[i,2],sd_early=se[i],sd_late=sl[i],rho=rho,
            var_mean=Ct[2*i,2*i],var_diff=Ct[2*i+1,2*i+1],cov_mean_diff=Ct[2*i,2*i+1]))
    coef=[dict(term=n,raw=a[i],transformed_full=b[i],transformed_diagonal=bad[i]) for i,n in enumerate(names)]
    result=dict(epoch="t03",held_strict_fold=1,n_pairs=n,n_rows=len(y),rho=rho,
            sd_early_range=[float(min(se)),float(max(se))],sd_late_range=[float(min(sl)),float(max(sl))],
            covariance="illustrative, not estimated from field data",median_dt_hour=float(median_dt),
            weighted_sse_raw=qa,weighted_sse_transformed=qb,
            weighted_sse_diagonal_solution_scored_under_raw_covariance=q_bad,
            diagonal_objective_excess_fraction=q_bad/qa-1,diagonal_beta_rel=relative(a,bad),
            diagonal_fit_rel=relative(X@a,X@bad),**checks)
    return rows,coef,result


def check_field_counts(summaries, expected_keys):
    with (HERE/"results"/"field_folds.csv").open(encoding="utf-8-sig",newline="") as fp:
        actual={(r["epoch"],int(r["fold"]),r["model"]):(int(r["n_train"]),int(r["n"]))
                for r in csv.DictReader(fp) if r["scheme"]=="strict_fold"}
    for r in summaries:
        for model,column in (("T_physics","n_train"),("B_physics","n_br_train")):
            k=r["epoch"],r["held_fold"],model
            require(actual[k]==(r[column],r["n_test"]),f"field mask count mismatch: {k}")
    with (HERE/"results"/"field_predictions.csv").open(encoding="utf-8-sig",newline="") as fp:
        keys=[(r["epoch"],int(r["strict_fold"]),r["pair_key"]) for r in csv.DictReader(fp)]
    require(len(keys)==len(expected_keys) and set(keys)==expected_keys,
            "out-of-fold prediction key mismatch")
    print("Field mask counts match all training, bracket-training and test folds;",
          len(keys),"out-of-fold keys agree.")


def aggregate(summaries,modes):
    out=[]
    for epoch in CFG["bracketed"]:
        for gain in (0,1):
            def keep(r):
                return r["epoch"]==f"t{epoch:02d}" and r["free_linear_gain"]==gain
            ss=[r for r in summaries if keep(r)]
            require(len(ss)==5,"missing strict fold")
            rec=dict(epoch=f"t{epoch:02d}",free_linear_gain=gain)
            for a in ("rank","rank_1pct","stable_rank","ridge_edf","sigma_min","sigma_max"):
                values=[r[a] for r in ss]
                rec[a+"_min"]=min(values)
                rec[a+"_max"]=max(values)
            for name in NAMES:
                vals=[r["eta"] for r in modes if keep(r) and r["mode"]==name]
                rec[name+"_eta_min"]=min(vals)
                rec[name+"_eta_mean"]=np.mean(vals)
                rec[name+"_eta_max"]=max(vals)
            out.append(rec)
    return out


def analyse(verify_field):
    p=load_pairs()
    lin=linear(p)
    U,mode_rows=mode_basis()
    f=p.folds["strict_fold"]
    summaries=[]; modes=[]; spectrum=[]; expected_keys=set()
    glsrows=coefficients=glsresult=None
    for e in CFG["bracketed"]:
        valid,br=mask(p,lin,e)
        B,_=nuisance(p,e)
        require(B.shape==(len(p.keys),102),"unexpected nuisance design")
        for fold in range(1,6):
            train=valid & (f!=fold)
            test=valid & (f==fold)
            expected_keys.update((f"t{e:02d}",fold,k) for k in p.keys[test])
            br_train=br & (f!=fold)
            median_dt=np.median(p.dt[e,br_train])
            require(np.all((~train)|br_train) and not np.any(train & test),"train split")
            s=p.dt[e,train]/median_dt
            A=lin.S[train]*s[:,None]
            require(np.max(np.abs(A@U[:,0]+s))<1e-8,"uniform gain identity")
            base=dict(epoch=f"t{e:02d}",held_fold=fold,n_train=int(train.sum()),
                      n_br_train=int(br_train.sum()),n_test=int(test.sum()),median_dt_h=median_dt)
            for gain in (False,True):
                summary,sv,ml=projection(A,B[train],s,U,gain,base)
                summaries.append(summary); modes.extend(ml); spectrum.extend(sv)
            if e==3 and fold==1:
                glsrows,coefficients,glsresult=gls_example(p,lin,U,train,median_dt)
    require(len(summaries)==70 and len(spectrum)==70*257 and len(modes)==280,
            "incomplete diagnostic")
    if verify_field:
        check_field_counts(summaries,expected_keys)
    sources=["configs/study.json","split_audit/pair_folds.csv",
             "data/derived/observations.csv","data/derived/electrodes.csv"]
    meta=dict(version=CFG["version"],scheme="strict_fold",epochs=CFG["bracketed"],
              software={"python":sys.version.split()[0],"numpy":np.__version__,"scipy":scipy.__version__},
              source_sha256={n:hashlib.sha256((HERE/n).read_bytes()).hexdigest() for n in sources},
              n_out_of_fold_keys=len(expected_keys),
              n_designs=len(summaries),n_mode_records=len(modes),n_singular_values=len(spectrum),
              n_parameters=lin.S.shape[1],centre_m=CENTRE.tolist(),width_m=WIDTH.tolist(),
              raw_homogeneity_max_abs=float(np.max(np.abs(lin.S[lin.ok].sum(axis=1)+1))),
              max_uniform_gain_eta=max(float(r["uniform_relative_residual"]) for r in summaries
                                       if r["free_linear_gain"]),gls=glsresult)
    return {"designs.csv":summaries,"spectra.csv":spectrum,"modes.csv":modes,"basis.csv":mode_rows,
            "ranges.csv":aggregate(summaries,modes),"gls_sample.csv":glsrows,
            "gls_coefficients.csv":coefficients,"checks.json":meta}


def encoded(tables):
    out={}
    for name,data in tables.items():
        if name.endswith(".json"):
            txt=json.dumps(data,allow_nan=False,indent=2,sort_keys=True)+"\n"
        else:
            s=io.StringIO(newline="")
            w=csv.DictWriter(s,fieldnames=list(data[0]),lineterminator="\n")
            w.writeheader()
            for item in data:
                w.writerow({k:format(v,".14g") if isinstance(v,(float,np.floating)) else v
                            for k,v in item.items()})
            txt=s.getvalue()
        out[name]=txt.encode()
    out["SHA256SUMS.txt"]="".join(f"{hashlib.sha256(out[n]).hexdigest()}  {n}\n"
                                    for n in sorted(out)).encode()
    return out


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check",action="store_true",help="regenerate and compare saved bytes on this stack")
    ap.add_argument("--check-field",action="store_true",help="compare to results/field_folds.csv")
    args=ap.parse_args()
    tables=analyse(args.check_field)
    outputs=encoded(tables)
    if not args.check:
        OUT.mkdir(exist_ok=True)
        for name,body in outputs.items():
            (OUT/name).write_bytes(body)
    for name,body in outputs.items():
        require((OUT/name).read_bytes()==body,f"byte mismatch: {name}")
    print("RECOMPUTE PASS" if args.check else "WRITE + READBACK PASS",len(outputs),"files")
    print(json.dumps(tables["checks.json"],indent=2))
    for r in tables["ranges.csv"]:
        if r["epoch"] in ("t03","t09"):
            print(r["epoch"],r["free_linear_gain"],
                  "rank",r["rank_min"],r["rank_max"],"rank_1pct",r["rank_1pct_min"],r["rank_1pct_max"],
                  "eta means", *(f"{r[name+'_eta_mean']:.8g}" for name in NAMES))


if __name__=="__main__":
    main()
