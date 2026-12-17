"""Fixed-lambda symmetry audit. Does not modify the solver, fit cache or principal analysis."""
from __future__ import annotations
from cape_fit import (HERE,ROOT,OUT,MODELS,DIAG,np,cd,need,time,sha,plan,verify_npz,
                      input_hashes,memory_mib)
from cape_score import verified_index,NAME
from nested import GRID,TAU,save_csv,save_json,la,label
from common import features
from wet_controls import huber
from collections import defaultdict
from statistics import fmean
import argparse


PREDICTORS=("well","informed","matched","background")
METRICS=("D","MAE_I","MAE_P","MAE_mid","advantage","mid_advantage",
         "MdAE_I","MdAE_P","MdAE_mid")
GEOM_TOL=1e-8
FIT_TOL=1e-5


def maxabs(a):
    return float(np.max(np.abs(a)))


def distance(a,b,context,tolerance=FIT_TOL):
    error=maxabs(a-b)
    scale=max(1.,maxabs(a),maxabs(b))
    need(error/scale<tolerance,f"{context} scaled error {error/scale} >= {tolerance}")
    return error


def reflection(fold):
    need(fold in (1,6),"no assigned mirror for this holdout")
    grid=np.arange(288).reshape(8,6,6)
    perm=np.r_[np.flip(grid,axis=0 if fold==1 else 1).ravel(),288]
    need(np.array_equal(perm[perm],np.arange(289)),"block reflection not involutive")
    return perm


def residual(H,B,g):
    """H-unit screen residual and the physical-coordinate base precision projector."""
    V=H@B
    C=B.T@V
    x=g-B@la.solve(C,V.T@g,assume_a="pos")
    return x/np.sqrt(x@H@x),V@la.solve(C,V.T,assume_a="pos")


def geometry_checks(S,H,U,q,xyz):
    B,G,H0=cd.phys(np.array([cd.I,cd.P]))
    need(np.array_equal(H,H0),"a changed physical precision")
    distance(U,np.column_stack((B,G[:,0])),"known screen",GEOM_TOL)
    u,H2=residual(H,B,G[:,0])
    result={}
    for k in (1,6):
        r=reflection(k)
        held=np.array(cd.PAIRS[k-1])
        train=~np.isin(q//24,held).any(1)
        ids=np.unique(q[train])
        axis=0 if k==1 else 1
        plane=7. if k==1 else 5.
        need(len(ids)==48 and (xyz[ids,axis]==plane).all(),"training boreholes off mirror")
        g_other=G[:,1] if k==1 else G[:,0]
        alt=np.column_stack((B,g_other))
        u1,H2b=residual(H,B,g_other)
        dr=dict(operator=distance(S[train][:,r],S[train],"pre-QC operator",GEOM_TOL),
                H=distance(H[np.ix_(r,r)],H,"H",GEOM_TOL),
                B=distance(B[r],B,"base modes",GEOM_TOL),
                H2=distance(H2[np.ix_(r,r)],H2b,"base projector",GEOM_TOL),
                screen=distance(U[:,2][r],g_other,"screen",GEOM_TOL),
                direction=distance(u[r],u1,"H-normalised direction",GEOM_TOL),
                reduced=distance(U.T@H@U,alt.T@H@alt,"reduced precision",GEOM_TOL))
        # Exhaust the finite grid of possible preferred-direction precisions.
        z,z1=H@u,H@u1
        diff=[]
        for l in GRID:
            A=l*H+(TAU-l)*H2
            P=A-l*l/(l+TAU)*np.outer(z,z)
            Q=A-l*l/(l+TAU)*np.outer(z1,z1)
            diff.append(distance(P[np.ix_(r,r)],Q,"finite precision",GEOM_TOL))
        dr["finite_precision"]=max(diff)
        plus=.5*(u+u[r])
        minus=.5*(u-u[r])
        nu=float(plus@H@plus)
        need(abs(nu+minus@H@minus-1)<1e-12 and nu>1e-5,"invalid H decomposition")
        result[k]=dict(pre_qc_train=int(train.sum()),plane=plane,nu_plus=nu,
                       nu_minus=float(minus@H@minus),maximum_absolute_discrepancy=dr)
    return result


def direct(S,H,U,tr,te,y,N,PN,model,lam):
    """Independent raw-coordinate implementation, using the study's original Huber solver."""
    if lam==np.inf:
        lift=U[:,:2] if model in ("base","background") else U
        P=TAU*(lift.T@H@lift)
        X=S[tr]@lift
    else:
        lift=None
        u,H2=residual(H,U[:,:2],U[:,2])
        P=lam*H
        if model!="smooth":
            P=P+(TAU-lam)*H2
        if model in ("matched","informed"):
            z=H@u
            P=P-(lam**2/(lam+TAU))*np.outer(z,z)
        X=S[tr]
    coef,info=huber(np.column_stack((X,N[tr])),y,la.block_diag(P,PN))
    n=X.shape[1]
    v=coef[:n] if lift is None else lift@coef[:n]
    pred=S[te]@v+N[te]@coef[n:]
    need(info["relative_grad_inf"]<1e-8,"unconverged direct refit")
    return pred,v,info["relative_grad_inf"]


def one_fold(geometry,job,k,saved,meta):
    """Only packed training y is available to this function. Return predictions, not scores."""
    S,H,U,q,order=geometry
    _,_,tr,te,_,_,y=job
    B,G,_=cd.phys(np.array([cd.I,cd.P]))
    Ureflect=np.column_stack((B,G[:,1 if k==1 else 0]))
    r=reflection(k)
    u,_=residual(H,B,U[:,2])
    up,um=.5*(u+u[r]),.5*(u-u[r])
    nu=float(up@H@up)
    N,PN=features(q,order,tr,te)
    def refit(model,l):
        return direct(S,H,Ureflect,tr,te,y,N,PN,model,l)
    def fork(a,v):
        return a+S[te]@(v[r]-v)
    checks=[]
    pairs={}
    for j,m in enumerate(MODELS):
        l=float(saved["lam"][j])
        v=saved["physical"][j]
        a=saved["predictions"][:,j]
        b=fork(a,v)
        b_ref,v_ref,grad=refit(m,l)
        clean=(k==6 or m in ("base","smooth","background"))
        pe=distance(b,b_ref,"direct test prediction")
        ve=distance(v[r],v_ref,"direct coefficient")
        physical=S[tr]@v
        teq=distance(physical,S[tr]@v_ref,"direct training response")
        seq=distance(physical,S[tr]@v[r],"reflected training response")
        ne=distance(a-S[te]@v,b_ref-S[te]@v_ref,"test nuisance response")
        vp,vm=.5*(v+v[r]),.5*(v-v[r])
        attenuation=0. if clean else (1. if l==np.inf else l*nu/(TAU+l*nu))
        projection=float(up@H@vp)/nu
        odd_coefficient=attenuation*projection
        odd=odd_coefficient*um
        odd_error=distance(vm,odd,"odd coefficient identity")
        fork_error=distance(a-b,2*(S[te]@odd),"odd prediction identity")
        design_factor=float(np.mean(abs(S[te]@um)))
        predicted_radius=abs(odd_coefficient)*design_factor
        radius_error=distance(.5*np.mean(abs(a-b)),predicted_radius,"two-prediction radius identity")
        self_error=distance(a,b,"self reflection") if clean else 0.
        checks.append(dict(**meta,fold=k,model=NAME[m],lam=label(l),limit=int(l==np.inf),
                     self_reflection=int(clean),max_abs_refit_prediction=pe,max_abs_refit_physical=ve,
                     max_abs_train_physical_refit=teq,max_abs_train_physical_reflected=seq,
                     max_abs_nuisance=ne,max_abs_odd_identity=odd_error,
                     max_abs_prediction_identity=fork_error,max_abs_self=self_error,
                     max_abs_radius_identity=radius_error,H_even_projection=projection,
                     conditional_odd_attenuation=attenuation,mean_abs_odd_design=design_factor,
                     implied_radius=predicted_radius,
                     H_norm_odd=float(np.sqrt(vm@H@vm)),H_norm_total=float(np.sqrt(v@H@v)),
                     max_abs_prediction_fork=maxabs(b-a),max_abs_physical_fork=maxabs(v-v[r]),
                     relative_gradient=grad))
        if k==1 and m in PREDICTORS:
            # With no directional preference both orientations denote precisely one model.
            pairs[m]=(a,a if clean else b,l)
    # Neutral controls: no direction, tested at both selected strengths and at tau.
    # The background reference at matched lambda is also in the primary six above.
    zero=[]
    for name,l in (("informed_lambda",float(saved["lam"][MODELS.index("informed")])),
                   ("matched_lambda",float(saved["lam"][MODELS.index("matched")])),
                   ("tau",TAU)):
        a,v,grad=refit("background",l)
        dv=distance(v,v[r],"neutral field")
        dp=distance(a,fork(a,v),"neutral prediction")
        if name=="tau":
            aa,vv,_=refit("smooth",TAU)
            distance(a,aa,"neutral at tau",GEOM_TOL)
            distance(v,vv,"neutral field at tau",GEOM_TOL)
        zero.append(dict(**meta,fold=k,control=name,lam=label(l),preference=0.,
                         max_abs_self_field=dv,max_abs_self_prediction=dp,relative_gradient=grad))
    return checks,pairs,zero


def measure(y,a,b):
    m=(a+b)/2
    D=float(np.mean(abs(a-b))/2)
    losses=[abs(y-v) for v in (a,b,m)]
    A,B,C=[float(np.mean(x)) for x in losses]
    need(abs(B-A)<=2*D+1.e-10 and
         max(np.mean(abs(m-a)),np.mean(abs(m-b)))<=D+1.e-10,"two-prediction bound")
    need(abs(C-(A+B)/2+np.mean(np.maximum(0,abs(a-b)/2-abs(y-m))))<1.e-10,
         "midpoint identity")
    return dict(D=D,MAE_I=A,MAE_P=B,MAE_mid=C,advantage=B-A,
                agreement=(B-A)/(2*D) if D>0 else "",mid_advantage=C-A,
                MdAE_I=float(np.median(losses[0])),MdAE_P=float(np.median(losses[1])),
                MdAE_mid=float(np.median(losses[2])))


def reduce(rows,keys):
    by=defaultdict(list)
    for r in rows:
        by[tuple(r[k] for k in keys)].append(r)
    ans=[]
    for key,values in by.items():
        stats={m:fmean(r[m] for r in values) for m in METRICS}
        D=stats["D"]
        need(abs(stats["advantage"])<=2*D+1.e-10,"aggregate bound")
        merged=dict(zip(keys,key,strict=True))
        ans.append(dict(**merged,n_components=len(values),**stats,
                        agreement=stats["advantage"]/(2*D) if D>0 else ""))
    return ans


def aggregates(records):
    dates=[]; phases=[]
    for name in ("main","include_flags"):
        sample=[r for r in records if name=="include_flags" or not r["flag"]]
        daily=reduce(sample,("phase","day","predictor"))
        phase=reduce(daily,("phase","predictor"))
        dates.extend(dict(series=name,**r) for r in daily)
        for row in phase:
            same=lambda a:a["predictor"]==row["predictor"] and a["phase"]==row["phase"]
            surveys=list(filter(same,sample))
            days=list(filter(same,daily))
            phases.append(dict(series=name,**row,n_surveys=len(surveys),
                               days_I_better=sum(r["advantage"]>0 for r in days),
                               surveys_I_better=sum(r["advantage"]>0 for r in surveys)))
    return dates,phases


def external_check(anchor,pairs,jobs):
    """Optional, strictly post-fit cross-check of reduced K against the independent pipeline."""
    if anchor is None:
        return dict(available=False)
    err=[]
    for name,pred in pairs.items():
        a,b,_=pred["well"]
        tr,te=jobs[name,1][2:4]
        with np.load(anchor/(name+"_f1.npz"),allow_pickle=False) as source:
            need(np.array_equal(tr,source["tr"]) and np.array_equal(te,source["te"]),"anchor support")
            err.append((distance(a,source["K"],"independent injection prediction"),
                        distance(b,source["pump"],"independent pump prediction")))
    return dict(available=True,n=len(err),max_abs_I=max(x for x,y in err),max_abs_P=max(y for x,y in err))


def run(name,anchor):
    start=time.perf_counter()
    out=(OUT/name).resolve()
    need(out.parent==OUT and not out.exists(),"fresh reflection directory required")
    p,geo,meta,sig,cache,jobs=plan()
    verified_index(meta,sig,cache,jobs)
    S,H,U,q,_=geo
    tests=geometry_checks(S,H,U,q,p.xyz)
    diagnostics=[]; null=[]; pairs={}
    for t in p.targets:
        survey=t.meta["survey"]
        for k in (1,6):
            job=jobs[survey,k]
            stored=verify_npz(job,materialize=True)
            checks,both,zero=one_fold(geo,job,k,stored,t.meta)
            diagnostics.extend(checks)
            null.extend(zero)
            if k==1:
                pairs[survey]=both
    # All direct refits precede the comparison and scoring.
    reference=external_check(anchor,pairs,jobs)
    records=[]
    for t in p.targets:
        s=t.meta["survey"]
        te=jobs[s,1][3]
        for m in PREDICTORS:
            a,b,l=pairs[s][m]
            records.append(dict(**t.meta,fold=1,predictor=NAME[m],n=len(te),lam=label(l),
                                limit=int(l==np.inf),**measure(t.y[te],a,b)))
    dates,phases=aggregates(records)
    need(len(records)==132 and len(phases)==32 and len(diagnostics)==396 and len(null)==198,
         "incomplete mirror checks")
    need(input_hashes()==meta["inputs"],"input bytes changed")
    out.mkdir()
    data=dict(diagnostics=diagnostics,neutral=null,surveys=records,dates=dates,phases=phases)
    for stem,values in data.items():
        save_csv(out/(stem+".csv"),values)
    maxima={k:max(r[k] for r in diagnostics) for k in diagnostics[0]
            if k.startswith("max_abs_") or k=="relative_gradient"}
    report=dict(signature=sig,geometry=tests,maximum=maxima,
                neutral_max_abs_fork=max(r["max_abs_self_prediction"] for r in null),
                reference=reference,rows={k:len(v) for k,v in data.items()},
                code_sha256=sha((HERE/"cape_reflection.py").read_bytes()),
                design_sha256=sha((HERE/"CAPE_REFLECTION.md").read_bytes()),
                orbit_protocol_sha256=sha((ROOT/"protocols/03_orbits.md").read_bytes()),
                output_sha256={f.name:sha(f.read_bytes()) for f in sorted(out.glob("*.csv"))},
                seconds=time.perf_counter()-start,peak_mib=memory_mib())
    save_json(out/"checks.json",report)
    print("PASS",maxima,"K",reference,flush=True)
    for r in phases:
        if r["series"]=="main":
            print(r["phase"],r["predictor"],r["D"],r["advantage"],r["agreement"],flush=True)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out",default="reflection")
    cli.add_argument("--anchor",type=type(HERE),
                     help="optional independent run folder containing K and pump predictions")
    args=cli.parse_args()
    run(args.out,args.anchor)
