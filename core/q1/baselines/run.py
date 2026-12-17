"""All 45 nested outer fits: 2 endpoint windows plus 7 common-sample windows.

Usage (from this directory):
  ../../clean/Scripts/python.exe -B run.py
  python -B run.py --source /path/to/ERT_Study --out recheck
All results are written below this directory. Never writes to the input tree.
"""
from nested import (HERE, SOURCE, CENTRES, GRID, FAMILIES, csv, np, time, sha, need,
                    load, split, sizes, nested, score, check_direct, hashes,
                    memory_mib, save_json, save_csv, Path)
import argparse

WINDOWS = (("endpoints", 3), ("endpoints", 9)) + tuple(("intersection", e) for e in CENTRES)
COMPARISONS = (("base","well"), ("base","smooth"), ("base","background"),
               ("smooth","well"), ("background","well"), ("background","matched"),
               ("background","informed"), ("smooth","informed"))
MODELS = ("base", "well", "smooth", "background", "informed", "matched")
METRICS = ("mdae","mae","rmse","p90")


def means(rows):
    return {k:float(np.mean([r[k] for r in rows])) for k in METRICS}


def summarise(scores):
    metrics, comparisons = [], []
    for pop, e in WINDOWS:
        prefix = {"population":pop, "epoch":f"t{e:02d}"}
        bymodel = {}
        for name in MODELS:
            rr = [r for r in scores if (r["population"],r["epoch"],r["model"])==(pop,prefix["epoch"],name)]
            need([r["fold"] for r in rr] == list(range(1,6)), "missing outer fold")
            bymodel[name] = rr
            metrics.append(dict(**prefix, model=name, n=sum(r["n_test"] for r in rr),
                                **means(rr), n_257=sum(r["n_physical"]==257 for r in rr),
                                n_low=sum(r["lam"]==GRID[0] for r in rr),
                                n_high=sum(r["lam"]==GRID[-1] for r in rr),
                                lam_by_fold=";".join(str(r["lam"]) for r in rr)))
        for a, b in COMPARISONS:
            x,y = bymodel[a], bymodel[b]
            need([(r["test_hash"],r["train_hash"]) for r in x] ==
                 [(r["test_hash"],r["train_hash"]) for r in y], "comparison has different support")
            m,n = means(x),means(y)
            gain = {k+"_gain_pct":100*(1-n[k]/m[k]) for k in METRICS}
            omit = [100*(1-means(y[:j]+y[j+1:])["mdae"]/means(x[:j]+x[j+1:])["mdae"])
                    for j in range(5)]
            reductions = [u["mdae"]-v["mdae"] for u,v in zip(x,y,strict=True)]
            comparisons.append(dict(**prefix, reference=a, candidate=b, ref_mdae=m["mdae"],
                                    cand_mdae=n["mdae"], delta_mdae=m["mdae"]-n["mdae"],
                                    ref_mae=m["mae"], cand_mae=n["mae"], **gain,
                                    wins=sum(v>0 for v in reductions), ties=sum(v==0 for v in reductions),
                                    omit_min=min(omit), omit_max=max(omit)))
    return metrics,comparisons


def reference_check(scores, reference):
    with reference.open(encoding="utf-8-sig",newline="") as f:
        known={(r["population"],r["epoch"],int(r["fold"])):r for r in csv.DictReader(f)
               if r["clock"] == "unscaled"}
    deviations=[]
    for r in scores:
        m=r["model"]
        if m not in ("base","well"):
            continue
        ref=known[r["population"],r["epoch"],r["fold"]]
        need(all(r[k]==int(ref[k]) for k in ("n_test","n_train","n_shared")), "reference support differs")
        deviations.extend(abs(r[k]-float(ref[m+"_"+k])) for k in ("mdae","mae"))
    need(len(deviations)==180 and max(deviations)<1e-6,"reference verification failure")
    return max(deviations)


def run(source, out):
    tic=time.perf_counter()
    need(out.parent==HERE and out.name not in ("pilot","__pycache__"),"output outside experiment")
    need(not out.exists(), "output exists; give --out a new child name")
    inputs=hashes(source)
    study=load(source)
    g=study.geometry
    print("Ready",study.diag["n_common"],"common keys; S",study.diag["signed_matrix_sha256"],flush=True)
    path, choices, scores, preds, splits = [], [], [], [], []
    for pop,e in WINDOWS:
        valid=study.good[e] if pop=="endpoints" else study.common
        coverage=np.zeros(len(g.keys),int)
        for k in range(1,6):
            start=time.perf_counter()
            prefix=dict(population=pop,epoch=f"t{e:02d}",fold=k)
            tr,te,inner=split(g,valid,k)
            coverage[te]+=1
            support=sizes(g,tr,te)
            ytrain=study.mean[e+1,tr]-study.mean[e-1,tr]
            sub, selection, fitted, held=nested(g,tr,te,inner,ytrain)
            raw_error=check_direct(g,tr,te,ytrain,fitted,held)
            # Test scores exist only after the complete nested path, selection,
            # all six refits, and the independent coordinate checks are finished.
            actual=study.mean[e+1,te]-study.mean[e-1,te]
            for r in sub:
                path.append(dict(**prefix, **r))
            for r in selection:
                choices.append(dict(**prefix, **r))
            for r in fitted:
                m=r["model"]
                scores.append(dict(**prefix, **support, **r, direct_error=raw_error[m],
                                   **score(actual,held[m])))
            for j,i in enumerate(te):
                preds.append(dict(**prefix, pair_key=g.keys[i], observed=actual[j],
                                  **{m:held[m][j] for m in MODELS}))
            splits.append(dict(**prefix,inner=0,**support))
            for j,(it,iv) in inner.items():
                splits.append(dict(**prefix,inner=j,**sizes(g,tr[it],tr[iv])))
            print(pop,e,k,"train/test",len(tr),len(te),
                  "selected",[r["lam"] for r in selection if r["selected"]],
                  "seconds",round(time.perf_counter()-start,2),flush=True)
        need(np.array_equal(coverage,valid.astype(int)),"test coverage differs from eligibility")
    ref=source/"docs/window_folds.csv"
    err=reference_check(scores,ref)
    metrics,comparisons=summarise(scores)
    need((len(scores),len(preds),len(path),len(choices),len(splits))==
         (270,1932+1947+7*1810,5760,1440,225), "incomplete outer run")
    need(not max(r["n_shared"] for r in splits),"nonzero electrode overlap")
    need(hashes(source)==inputs, "source bytes changed")
    result = {"fits":scores,"predictions":preds,"inner":path,"tuning":choices,
              "means":metrics,"comparisons":comparisons,"splits":splits}
    summary = dict(source_sha256=inputs,reference_postfit_sha256=sha(ref.read_bytes()),
                   protocol_sha256=sha((HERE/"DESIGN.md").read_bytes()),
                   code_sha256={name:sha((HERE/name).read_bytes()) for name in ("nested.py","run.py")},
                   rows={k:len(r) for k,r in result.items()},input=study.diag,
                   max_inner_outer_overlap=max(r["n_shared"] for r in splits),
                   max_direct_prediction_error=max(r["direct_error"] for r in scores),
                   max_IRLS_reference_score_error=err,
                   max_relgrad=max(max(r["grad"],r["grad_physical"]) for r in path+scores),
                   max_steps=max(r["steps"] for r in path+scores),
                   peak_mib=memory_mib(), elapsed_s=time.perf_counter()-tic,
                   process_count=1,blas_threads_requested=1)
    need(summary["peak_mib"] < 3072,"memory budget exceeded")
    out.mkdir()
    for name,rows in result.items():
        save_csv(out/(name+".csv"),rows)
    summary["output_sha256"]={p.name:sha(p.read_bytes()) for p in sorted(out.glob("*.csv"))}
    save_json(out/"checks.json",summary)
    print("PASS",summary["rows"],"IRLS",err,"seconds",summary["elapsed_s"],flush=True)


if __name__=="__main__":
    par=argparse.ArgumentParser(description=__doc__)
    par.add_argument("--source",type=Path,default=SOURCE)
    par.add_argument("--out",default="full")
    args=par.parse_args()
    run(args.source.resolve(),(HERE/args.out).resolve())
