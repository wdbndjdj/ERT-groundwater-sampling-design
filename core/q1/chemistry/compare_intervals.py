"""Project five equally weighted physical fits, save every grid, then load labels and score.

Call --project first. --score loads and verifies the projections from disk. --check
rebuilds the projection and score tables read-only from the physical fold CSV. See README.
"""
from __future__ import annotations
import os
import sys
sys.dont_write_bytecode = True
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS",
          "VECLIB_MAXIMUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[k]="1"
from itertools import combinations,product
import json
import argparse
from pathlib import Path

from decision_guard import HERE,SOURCE,BASE,DECISION,EXPECTED,MODELS,check,digest,protocol,emit,csv_data,json_data
from project_blocks import Sampler, METHODS, BLOCKS, read_csv, np, SITES, DEPTHS


def filename(interval,model,method):
    return f"{interval}__{model}__{method}.csv"


def project(cfg,verify=False):
    # Never open detection/Br rows here. Inputs: coordinates, original grid, physical fits.
    protocol(cfg.source,cfg.baselines)
    sampler=Sampler(cfg.source,HERE/"tables/site_grid.csv")
    root=cfg.out/"projection"
    src=cfg.models/"folds.csv"
    summary=json.loads((cfg.models/"manifest.json").read_bytes())
    check(summary["decision_sha256"]==DECISION and summary["fold_sha256"]==digest(src),"Physical inputs changed")
    frames=read_csv(src)
    vectors={(r["interval"],r["model"],int(r["fold"])):np.array([float(r[b]) for b in BLOCKS])
             for r in frames}
    check(len(frames)==len(vectors)==75 and set(vectors)==set(product(EXPECTED,MODELS,range(1,6))),"Fit count")
    means,diagnostics=[],[]
    files={}
    files["sampling.csv"]=emit(root/"sampling.csv",csv_data(sampler.details()),verify)
    for t,m in product(EXPECTED,MODELS):
        folds=np.stack([vectors[t,m,k] for k in range(1,6)])
        mu=folds.mean(axis=0)
        means.append(dict(interval=t,model=m,**dict(zip(BLOCKS,mu))))
        grids,err=sampler.project(mu)
        # Interpolation is linear. Check commuting it with the fold mean independently.
        separate=[sampler.project(w)[0] for w in folds]
        for meth in METHODS:
            repeated=np.mean([r[meth] for r in separate],axis=0)
            dev=float(np.max(np.abs(repeated-grids[meth])))
            check(dev<1e-10,"Fold average discrepancy")
            if m=="base":
                check(np.ptp(grids[meth].reshape(15,8),axis=0).max()==0.,"B must be horizontally uniform")
            name=filename(t,m,meth)
            files[name]=emit(root/name,csv_data(sampler.grid(grids[meth])),verify)
            diagnostics.append(dict(interval=t,model=m,method=meth,fold_commutation_max_abs=dev,
                                    scipy_max_abs_error=err if meth=="trilinear" else "",
                                    n_station_depths=120,depths_clipped=15 if meth=="trilinear" else 0,
                                    retained_exterior=0,score_min=grids[meth].min(),score_max=grids[meth].max()))
    for k,rows in (("means.csv",means),("diagnostics.csv",diagnostics)):
        files[k]=emit(root/k,csv_data(rows),verify)
    manifest=dict(decision_sha256=DECISION,fold_sha256=digest(src),projection_code_sha256=digest(HERE/"project_blocks.py"),
                  stage="physical_projection",files=files)
    seal=emit(root/"manifest.json",json_data(manifest),verify)
    print("30 projection grids; manifest SHA256",seal)


def score(cfg,verify=False):
    protocol(cfg.source,cfg.baselines)
    root=cfg.out/"projection"
    out=cfg.out/"scored"
    stamp=json.loads((root/"manifest.json").read_bytes())
    check(stamp["decision_sha256"]==DECISION and stamp["fold_sha256"]==digest(cfg.models/"folds.csv"),
          "Model digest differs from projected inputs")
    for name,h in stamp["files"].items():
        check(digest(root/name)==h,"Projection changed: "+name)
    tasks=list(product(EXPECTED,MODELS,METHODS))
    check(all(filename(*a) in stamp["files"] for a in tasks),"Incomplete projection set")
    import score_chemistry as sc
    check(SITES==sc.SITES and DEPTHS==sc.DEPTHS,"Grid mismatch")
    grid,labels,pos=sc.targets(HERE/"tables")
    results={}
    ties=[]
    for t,m,a in tasks:
        z=sc.read_grid((root/filename(t,m,a)).read_bytes())
        batch=sc.compute(grid,labels,pos,z)
        identity=dict(interval=t,model=m,method=a)
        for k,rows in batch.items():
            results.setdefault(k,[]).extend({**identity,**r} for r in rows)
        for agg in ("mean","max"):
            values=sc.reduce_grid(z,agg)
            for row in range(1,6):
                sites=[s for s in SITES if int(grid[s]["row_to_ditch"])==row]
                pairs=list(combinations(sites,2))
                tied=[(i,j) for i,j in pairs if values[i]==values[j]]
                ties.append(dict(**identity,aggregation=agg,row_to_ditch=row,all_pairs=len(pairs),ties=len(tied),
                                 tied_stations=";".join(i+"="+j for i,j in tied)))
    results["all_row_ties"]=ties
    check(len(results["summary"])==180 and len(results["positive_summary"])==180,"Variant count")
    results["focal"]=[r for r in results["summary"] if r["interval"]=="t01_t11" and r["model"]=="background"
                      and r["method"]=="trilinear" and r["aggregation"]=="mean"]
    check(len(results["focal"])==3,"Focal count")
    for r in results["summary"]:
        if r["model"]=="base":
            check(r["global_auc"]==r["within_score"]==.5,"B should tie every pair")
    files={k+".csv":emit(out/(k+".csv"),csv_data(rows),verify) for k,rows in results.items()}
    manifest=dict(decision_sha256=DECISION,projection_sha256=digest(root/"manifest.json"),
                  implementation_sha256={k:digest(HERE/k) for k in
                      ("score_chemistry.py","project_blocks.py","decision_guard.py","compare_intervals.py")},
                  counts={k:len(v) for k,v in results.items()},files=files)
    seal=emit(out/"manifest.json",json_data(manifest),verify)
    print("Scored SHA256",seal)
    for r in results["focal"]:
        print("{mapping}: {within_credit}/{within_n} vs {distance_within} (fraction); AUC {global_auc:.4f} "
              "vs {distance_auc:.4f}; rank reference {conditional_ge}/{conditional_n}".format(**r))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    g=p.add_mutually_exclusive_group(required=True)
    g.add_argument("--project",action="store_true")
    g.add_argument("--score",action="store_true")
    g.add_argument("--check",action="store_true")
    p.add_argument("--source",type=Path,default=SOURCE)
    p.add_argument("--baselines",type=Path,default=BASE)
    p.add_argument("--models",type=Path,default=HERE/"models")
    p.add_argument("--out",type=Path,default=HERE/"transfer")
    args=p.parse_args()
    if args.project or args.check:
        project(args,args.check)
    if args.score or args.check:
        score(args,args.check)
