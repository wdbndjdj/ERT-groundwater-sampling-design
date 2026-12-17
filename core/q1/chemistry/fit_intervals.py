"""Fit the three decision-locked endpoint contrasts, without reading chemistry outcomes.

Requires the companion baselines implementation and the pinned study. Reopen --check
verifies the interval archives and reconstructs the 75 physical vectors without refitting.
"""
from __future__ import annotations

import os
import sys
sys.dont_write_bytecode = True
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS",
          "VECLIB_MAXIMUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[k]="1"

import argparse
from hashlib import sha256
import json
from pathlib import Path
from time import perf_counter
from decision_guard import HERE,SOURCE,BASE,DECISION,EXPECTED,MODELS,check,digest,protocol,emit,csv_data,json_data
from project_blocks import BLOCKS, np

CONDITIONS={1:250,8:200,11:200,12:200}


def keyhash(keys):
    return sha256(("\n".join(keys)+"\n").encode()).hexdigest()


def inspect_archive(path,interval,from_,to,outs):
    with np.load(path,allow_pickle=False) as archive:
        d={k:archive[k] for k in archive.files}
    prov=json.loads(str(d["provenance"]))
    check((int(d["start"]),int(d["end"]))==(from_,to),"Wrong interval")
    keys,ab,fold=d["keys"],d["abmn"],d["strict_fold"]
    valid=d["eligible"]
    check(len(keys)==2347 and valid.dtype.kind=="b", "Unexpected keys")
    check(np.array_equal(valid,d["pde"] & d["endpoint_ok"].all(axis=0)),"Endpoint filter")
    check(keyhash(keys[valid])==prov["eligible_sha256"] and int(valid.sum())==prov["eligible_count"],
          "Endpoint identity")
    setting1,setting2=CONDITIONS[from_],CONDITIONS[to]
    check(np.all(d["settings"][0]==setting1) and np.all(d["settings"][1]==setting2),"Time field")
    check(prov["different_or_mixed_settings"]==(setting1!=setting2),"Setting change flag")
    check(np.array_equal(np.isfinite(d["observed"]),valid) and
          np.array_equal(np.isfinite(d["predictions"]).all(axis=1),valid),"Outcome coverage")
    check(np.isfinite(d["physical"]).all() and d["physical"].shape==(5,6,257),"Invalid physical vectors")
    check(np.max(d["relative_gradient"])<1e-8 and np.max(d["inner_relative_gradient"])<1e-8,"Convergence")
    models=list(d["models"])
    check(set(models)==set(MODELS)|{"matched"},"Family list")
    outs["intervals"].append(dict(interval=interval,start=from_,end=to,left_time_setting=setting1,
                                  right_time_setting=setting2,settings_differ=int(setting1!=setting2),
                                  keys=len(keys),left_qc=int(d["endpoint_ok"][0].sum()),
                                  right_qc=int(d["endpoint_ok"][1].sum()),
                                  both_qc=int(d["endpoint_ok"].all(axis=0).sum()),eligible=int(valid.sum()),
                                  eligible_sha256=prov["eligible_sha256"],max_inner_grad=d["inner_relative_gradient"].max(),
                                  max_outer_grad=d["relative_gradient"].max()))
    coverage=np.zeros(len(keys),int)
    for r,k in enumerate(range(1,6)):
        pref=f"fold_{k}_"
        tr,te=d[pref+"train"],d[pref+"test"]
        outer_blind=np.unique(ab[fold==k])
        keep=~np.isin(ab,outer_blind).any(axis=1)
        check(np.array_equal(tr,np.flatnonzero(keep&valid)) and np.array_equal(te,np.flatnonzero((fold==k)&valid)),
              "Outer holdout or electrode purge")
        check(keyhash(keys[tr])==d["train_hash"][r] and keyhash(keys[te])==d["test_hash"][r],"Fold hash")
        coverage[te]+=1
        inner_cover=np.zeros(len(keys),int)
        for j in range(1,6):
            if j==k:
                continue
            it,iv=(d[pref+f"inner_{j}_{name}"] for name in ("train","validation"))
            hidden=np.unique(ab[keep&(fold==j)])
            check(np.array_equal(it,tr[~np.isin(ab[tr],hidden).any(axis=1)]) and
                  np.array_equal(iv,tr[fold[tr]==j]),"Inner split")
            check(len(it)>0 and len(iv)>0 and not np.intersect1d(ab[it],ab[iv]).size,"Inner overlap")
            inner_cover[iv]+=1
        check(np.array_equal(np.flatnonzero(inner_cover),tr) and inner_cover.max()==1,"Inner validation coverage")
        for m in MODELS:
            a=models.index(m)
            lam=d["lam"][r,a]
            if m in ("base","well"):
                check(lam==np.inf,"Reduced models")
            else:
                subset=(d["inner_outer"]==k)&(d["inner_family"]==m)
                values={}
                for level in np.unique(d["inner_lam"][subset]):
                    take=subset&(d["inner_lam"]==level)
                    check(take.sum()==4,"Inner support")
                    values[level]=np.mean(d["inner_mdae"][take])
                    outs["tuning"].append(dict(interval=interval,fold=k,model=m,
                                               lam=level if np.isfinite(level) else "limit",
                                               mean_inner_mdae=values[level],selected=int(level==lam)))
                check(len(values)==(10 if m=="smooth" else 11),"Grid count")
                win=max(v for v,z in values.items() if z<=min(values.values())+1e-10)
                check(lam==win,"Lambda differs from independent training-only reselection")
            ident=dict(interval=interval,model=m,fold=k,lambda_selected=lam if np.isfinite(lam) else "limit")
            vector=d["physical"][r,a]
            outs["folds"].append(dict(**ident,**dict(zip(BLOCKS,vector,strict=True))))
            outs["diagnostics"].append(dict(**ident,n_train=len(tr),n_test=len(te),shared_electrodes=0,
                                            train_hash=d["train_hash"][r],test_hash=d["test_hash"][r],
                                            n_physical=d["n_physical"][r,a],gradient=d["relative_gradient"][r,a],
                                            iterations=d["iterations"][r,a]))
    check(np.array_equal(coverage,valid.astype(int)),"Outer coverage")
    return prov


def run(args):
    tic=perf_counter()
    protocol(args.source,args.baselines)
    root=args.out
    if not args.check:
        root.mkdir(parents=True,exist_ok=False)
        sys.path.insert(0,str(args.baselines.resolve()))
        import interval_api as api
        from nested import memory_mib
        check(Path(api.__file__).resolve()==(args.baselines/"interval_api.py").resolve(),"Wrong baseline package")
        study=api.load_study(args.source.resolve())
    tables={k:[] for k in ("folds","diagnostics","tuning","intervals")}
    hashes={}
    meta={}
    for name,(start,end) in EXPECTED.items():
        path=root/(name+".npz")
        if not args.check:
            r=api.fit_interval(study,start,end)
            api.save_interval(r,path)
        hashes[path.name]=sha256(path.read_bytes()).hexdigest()
        meta[name]=inspect_archive(path,name,start,end,tables)
        print(name,"eligible",tables["intervals"][-1]["eligible"],"seconds",round(perf_counter()-tic,2),flush=True)
    check(len(tables["folds"])==75 and len(tables["tuning"])==480,"Incomplete fit ledger")
    for k,records in tables.items():
        hashes[k+".csv"]=emit(root/(k+".csv"),csv_data(records),args.check)
    manifest=dict(decision_sha256=DECISION,fold_sha256=hashes["folds.csv"],files=hashes,
                  implementation_sha256={k:digest(HERE/k) for k in ("fit_intervals.py","decision_guard.py")},
                  scored_models=MODELS,note="Generic interval NPZ includes unscored matched fit. Only five fixed families extracted.",
                  intervals=meta)
    h=emit(root/"manifest.json",json_data(manifest),args.check)
    print("Model archive SHA256",h)
    if not args.check:
        print("Process peak MiB",round(memory_mib(),1))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,default=SOURCE)
    p.add_argument("--baselines",type=Path,default=BASE)
    p.add_argument("--out",type=Path,default=HERE/"models")
    p.add_argument("--check",action="store_true")
    run(p.parse_args())
