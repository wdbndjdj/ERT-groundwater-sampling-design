"""Round-trip and numerical checks for the two public entry points. No field data writes."""
from interval_api import load_study,fit_interval,save_interval,MODELS
from nested import (np, csv, Path, HERE, need, sha, json, maxnorm, LIMIT, time,
                    memory_mib, save_json)
from smooth_transfer import SmoothComparison, Protocol, solve_huber
from tempfile import TemporaryDirectory
import argparse


def rows(path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))


def parse_lam(s):
    return LIMIT if s=="limit" else float(s)


def check_interval(source,results,physical):
    study=load_study(source)
    r=fit_interval(study,2,4)
    with TemporaryDirectory(dir=HERE,prefix="interval_check_") as tmp:
        p=Path(tmp)/"probe.npz"
        digest=save_interval(r,p)
        need(sha(p.read_bytes())==digest,"wrong NPZ digest")
        with np.load(p,allow_pickle=False) as a:
            need(a["eligible"].sum()==1932 and a["physical"].shape==(5,6,257)
                 and np.isnan(a["predictions"][~a["eligible"]]).all(),"NPZ support")
            need(np.isfinite(a["predictions"][a["eligible"]]).all(),"missing predictions")
            need(not json.loads(str(a["provenance"]))["different_or_mixed_settings"],
                 "unexpected t02-t04 setting change")
        try:
            save_interval(r,p)
        except FileExistsError:
            pass
        else:
            raise AssertionError("archive writer permits overwrite")
    def window(p):
        return [a for a in rows(p) if a["population"]=="endpoints" and a["epoch"]=="t03"]
    pred=window(results/"predictions.csv")
    tune=window(results/"tuning.csv")
    coeff=window(physical/"coefficients.csv")
    err={"pred":0.,"coeff":0.,"tuning":0.}
    for k,f in r["folds"].items():
        held=[a for a in pred if int(a["fold"])==k]
        need(np.array_equal(r["keys"][f["test"]],[a["pair_key"] for a in held]),"prediction order")
        need(np.array_equal(r["observed"][f["test"]],[float(a["observed"]) for a in held]),
             "response mismatch")
        for m in MODELS:
            y=[float(a[m]) for a in held]
            err["pred"]=max(err["pred"],maxnorm(f["predictions"][m]-y))
            ref,=[a for a in coeff if int(a["fold"])==k and a["model"]==m]
            v=np.array([float(ref[f"block_{i:03d}"]) for i in range(257)])
            err["coeff"]=max(err["coeff"],maxnorm(f["physical"][m]-v))
            need(f["diagnostics"][m]["lam"]==parse_lam(ref["lam"]),"refit lambda changed")
        for a in tune:
            if int(a["fold"])!=k:
                continue
            m,l=a["model"],parse_lam(a["lam"])
            err["tuning"]=max(err["tuning"],abs(f["tuning"][m][l]-float(a["inner_mean_mdae"])))
            need((f["selected"][m]==l)==bool(int(a["selected"])),"selection differs")
    need(max(err.values())<1e-5 and len(pred)==1932 and len(tune)==160 and len(coeff)==30,
         "frozen coordinate comparison failed")
    return dict(window="t02 to t04",folds=5,n_test=len(pred),n_refits=len(coeff),n_options=len(tune),
                max_abs_error=err,verified_pickle_free_archive=True,verified_no_overwrite=True)


def check_explicit():
    """Synthetic 8x6x6+1 problem with unequal inner sizes and no order columns."""
    rng=np.random.default_rng(2138)
    d=8*6*6+1
    sizes=(1,3,9,7)
    n=sum(sizes)
    # Four disjoint electrode sets; within a group the incidence is constant.
    # Helmert predictions on all validation and final test rows vanish exactly.
    group=np.repeat(np.arange(4),sizes)
    abmn=(4*group[:,None]+np.arange(4)).astype(int)
    H=np.diag(np.linspace(1.,4.,d))
    U=np.column_stack([np.ones(d),np.r_[np.tile([1.,0.,0.,0.,0.,0.],48),0.],rng.normal(size=d)])
    S=rng.normal(size=(n,d))/np.sqrt(d)
    S-=(S.sum(1)+1)[:,None]/d
    tr=rng.permutation(np.flatnonzero(group<3))
    te=np.flatnonzero(group==3)
    splits=[(tr[group[tr]!=j],tr[group[tr]==j]) for j in range(3)]
    y=rng.normal(size=len(tr))*1.5
    y[group[tr]==0]+=10
    protocol=Protocol(grid=(1/64.,1.))
    a=SmoothComparison(S,H,U,abmn,protocol=protocol,n_electrodes=16)
    no_order=np.empty((n,0))
    b=SmoothComparison(S,H,U,abmn,eligible=np.ones(n,bool),order=no_order,protocol=protocol)
    one=a.fit_partition(tr,te,splits+[(tr,[])],y,aggregation="pooled")
    two=b.fit_partition(tr,te,splits,y,aggregation="mean")
    need(np.array_equal(one["train"],tr) and np.array_equal(one["test"],te),"changed order")
    need(len(one["inner_indices"])==3,"empty validation group not skipped")
    gap=0.
    for family,options in one["tuning"].items():
        for lam,loss in options.items():
            errors=[]
            for t,v in splits:
                it,iv=[np.array([np.flatnonzero(tr==i)[0] for i in x]) for x in (t,v)]
                pred,_,_=a._fit(t,v,y[it],a._nuisance(t,v),family,lam)
                errors.append(abs(pred-y[iv]))
            pooled=np.median(np.hstack(errors))
            means=np.mean([np.median(e) for e in errors])
            need(abs(pooled-loss)<1e-12 and abs(means-two["tuning"][family][lam])<1e-12,
                 "inner aggregation not reproducible")
            gap=max(gap,abs(pooled-means))
    need(gap>1e-2,"unequal inner sizes did not test aggregation")
    for name in MODELS:
        need(one["physical"][name].shape==(289,) and
             np.allclose(S[te]@one["physical"][name],one["predictions"][name]),
             "nonzero blind gain")
    def rejected(call,word):
        try:
            call()
        except ValueError as e:
            need(word in str(e),"wrong validation error: "+str(e))
        else:
            raise AssertionError("invalid split accepted: "+word)
    rejected(lambda:a.fit_partition(tr,np.r_[te,tr[0]],splits,y),"outer electrode")
    rejected(lambda:a.fit_partition(tr,te,[(tr,tr[:1])],y),"inner electrode")
    rejected(lambda:a.fit_partition(tr,te,[(tr,te)],y),"outside")
    rejected(lambda:a.fit_partition(tr,te,splits[:2],y),"incomplete")
    rejected(lambda:a.fit_partition(tr,te,splits*2,y),"repeated")
    rejected(lambda:a.fit_partition(tr,te,splits,np.ones(n)),"packed")
    rejected(lambda:a.fit_partition(tr,te,splits,y,aggregation="other"),"aggregation")
    return dict(blocks=d,n_train=len(tr),n_test=len(te),n_inner=[len(v) for _,v in splits],
                invalid_inputs_rejected=7,aggregation_max_difference=gap,
                order_columns=0,zero_unseen_electrodes=True)


if __name__=="__main__":
    from nested import SOURCE
    parser=argparse.ArgumentParser()
    parser.add_argument("--source",type=Path,default=SOURCE)
    parser.add_argument("--results",type=Path,default=HERE/"full")
    parser.add_argument("--physical",type=Path,default=HERE/"physical")
    parser.add_argument("--save",type=Path)
    args=parser.parse_args()
    start=time.perf_counter()
    res=dict(explicit=check_explicit(),interval=check_interval(args.source,args.results,args.physical))
    res.update(seconds=time.perf_counter()-start,peak_mib=memory_mib(),
               code_sha256={f:sha((HERE/f).read_bytes()) for f in
                            ("smooth_transfer.py","interval_api.py","check_api.py")})
    if args.save:
        need(args.save.resolve().parent==HERE and not args.save.exists(),"use a fresh local name")
        save_json(args.save,res)
    print("PASS",json.dumps(res,indent=2))
