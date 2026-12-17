"""Export 257 conductivity-change coefficients per frozen outer fit, excluding O and E.

The independent, unrotated refits are determined by the inner selections and the
training responses only. Held-out predictions are opened for verification last.
"""
from nested import (HERE, SOURCE, GRID, TAU, np, la, split, load, csv, hashes, sha,
                    features, need, memory_mib, save_csv, save_json, maxnorm, json, Path)
from run import WINDOWS, MODELS
import argparse


def read(p):
    with p.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))


def raw_bases(H,U):
    K=H@U[:,:2]
    base=K@la.solve(U[:,:2].T@K,K.T,assume_a="pos")
    residual=(H-base)@U[:,2]
    well=np.outer(residual,residual)/(U[:,2]@residual)
    return base,well


def raw_model(name, lam, g, b2, b3):
    if lam=="limit":
        need(name!="smooth","isotropic model cannot be reduced")
        U=g.U[:,:(2 if name in ("base","background") else 3)]
        return U, TAU*U.T@g.H@U
    s=float(lam)
    need(s in GRID and name not in ("base","well"),"penalty not from frozen grid")
    P=s*g.H
    if name!="smooth":
        P=P+(TAU-s)*b2
    if name in ("matched","informed"):
        P=P+(s*TAU/(s+TAU)-s)*b3
    return None,P


def export(source,results,out):
    from time import perf_counter
    tic=perf_counter()
    need(results.parent==HERE and out.parent==HERE and not out.exists(),"require a fresh local output name")
    frozen=json.loads((results/"checks.json").read_text(encoding="utf-8"))
    def checked(file):
        p=results/file
        need(sha(p.read_bytes())==frozen["output_sha256"][file],"changed "+file)
        return read(p)
    need(hashes(source)==frozen["source_sha256"],"input mismatch")
    study=load(source)
    from wet_controls import huber
    g=study.geometry
    need(study.diag["signed_matrix_sha256"]==frozen["input"]["signed_matrix_sha256"],"changed S")
    selected={(r["population"],r["epoch"],int(r["fold"]),r["model"]):r["lam"]
              for r in checked("tuning.csv") if r["selected"]=="1"}
    need(len(selected)==135,"incomplete tuning archive")
    b2,b3=raw_bases(g.H,g.U)
    rows,diag,curves=[],[],{}
    keys=[f"block_{j:03d}" for j in range(257)]
    for pop,e in WINDOWS:
        ok=study.good[e] if pop=="endpoints" else study.common
        ep=f"t{e:02d}"
        for k in range(1,6):
            ident=(pop,ep,k)
            tr,te,_=split(g,ok,k)
            y=study.mean[e+1,tr]-study.mean[e-1,tr]
            ntr,nte,npen=features(g,tr,te)
            for m in MODELS:
                lam="limit" if m in ("base","well") else selected[(*ident,"background" if m=="matched" else m)]
                U,P=raw_model(m,lam,g,b2,b3)
                X=g.raw if U is None else g.raw@U
                A=np.column_stack((X[tr],ntr))
                b,stats=huber(A,y,la.block_diag(P,np.diag(npen)))
                nd=X.shape[1]
                v=b[:nd] if U is None else U@b[:nd]
                need(v.shape==(257,) and np.isfinite(v).all(),"nonphysical coefficient vector")
                order=nte[:,:5]@b[nd:nd+5]
                gain=nte[:,5:]@b[nd+5:]
                need(not gain.any(),"test-electrode leakage")
                pred=g.raw[te]@v+order
                curves[(*ident,m)]={key:p for key,p in zip(g.keys[te],pred,strict=True)}
                prefix=dict(population=pop,epoch=ep,fold=k,model=m,lam=lam)
                rows.append(dict(**prefix,**dict(zip(keys,v,strict=True))))
                diag.append(dict(**prefix,n_columns=nd,n_train=len(tr),n_test=len(te),
                                 relgrad=stats["relative_grad_inf"],steps=stats["iterations"],
                                 physical_min=v.min(),physical_max=v.max(),norm_H=float(np.sqrt(v@g.H@v)),
                                 order_absmax=maxnorm(order),gain_absmax=maxnorm(gain)))
    # No saved outer scores, prediction values, or held-out responses were used in the refits.
    predictions=checked("predictions.csv")
    reference={}
    for r in predictions:
        for m in MODELS:
            key=(r["population"],r["epoch"],int(r["fold"]),m)
            reference.setdefault(key,{})[r["pair_key"]]=float(r[m])
    need(len(rows)==len(diag)==len(curves)==len(reference)==270,"bad model count")
    for r in diag:
        key=tuple(r[k] for k in ("population","epoch","fold","model"))
        verified=reference[key]
        need(verified.keys()==curves[key].keys(),"prediction keys differ")
        err=max(abs(verified[k]-v) for k,v in curves[key].items())
        need(err < 1e-5,"independent refit mismatch")
        r["max_abs_prediction_error"]=err
    basis=read(source/"identifiability/basis.csv")
    cols=[dict(column=keys[i],**{k:r[k] for k in ("block0","x_m","y_m","z_m","region")})
          for i,r in enumerate(basis)]
    need([int(r["block0"]) for r in cols]==list(range(257)),"bad coordinate list")
    out.mkdir()
    save_csv(out/"coefficients.csv",rows)
    save_csv(out/"blocks.csv",cols)
    save_csv(out/"diagnostics.csv",diag)
    reread=np.array([[float(r[key]) for key in keys] for r in read(out/"coefficients.csv")])
    need(np.array_equal(reread,np.array([[r[k] for k in keys] for r in rows])),"CSV roundtrip")
    summary=dict(n_models=len(rows),n_physical=257,units="100 times delta natural log conductivity",
                 contains_order_or_gain=False,max_abs_test_gain=max(r["gain_absmax"] for r in diag),
                 max_prediction_error=max(r["max_abs_prediction_error"] for r in diag),
                 max_relgrad=max(r["relgrad"] for r in diag),
                 inner_choices_sha256=frozen["output_sha256"]["tuning.csv"],
                 reference_verified_after_refit=frozen["output_sha256"]["predictions.csv"],
                 code_sha256=sha((HERE/"export_physical.py").read_bytes()),
                 output_sha256={p.name:sha(p.read_bytes()) for p in sorted(out.glob("*.csv"))},
                 seconds=perf_counter()-tic,peak_mib=memory_mib())
    save_json(out/"checks.json",summary)
    print("PASS",summary)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--source",type=Path,default=SOURCE)
    cli.add_argument("--results",default="full")
    cli.add_argument("--out",default="physical")
    args=cli.parse_args()
    export(args.source.resolve(),(HERE/args.results).resolve(),(HERE/args.out).resolve())
