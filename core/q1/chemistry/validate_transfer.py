"""Independent array-level reconstruction and win-rank audit of saved chemistry comparisons.

This verifier does not import the scoring or projection implementation. Given the sealed
NPZs, it checks co-registration, depth averaging, all weights, AUC, row scores and ties
using grid interpolation and midranks, then tests the fixed distance control.
"""
from __future__ import annotations
import os
import sys
sys.dont_write_bytecode=True
for k in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[k]="1"

import argparse
import csv
from itertools import product
import json
from pathlib import Path
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.stats import rankdata

from decision_guard import HERE,DECISION,check,digest,EXPECTED,MODELS


def read(path):
    with path.open(newline="",encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def auc(pred,pos,neg):
    # Midrank WMW U for detections in one comparison population.
    n,m=len(pos),len(neg)
    ranks=rankdata(pred[np.r_[pos,neg]],method="average")[:n]
    return (ranks.sum()-n*(n+1)*.5)/(n*m)


def check_run(root,models):
    grid=read(HERE/"tables/site_grid.csv")
    names=[f"MP{i+1}" for i in range(15)]
    check([r["mp_id"] for r in grid[:-1]]==names,"Station order")
    xy=np.array([[float(r["x_m"]),float(r["y_m"])] for r in grid])
    distance=-np.linalg.norm(xy[:-1]-xy[-1],axis=1)
    z=np.array([.91,1.22,1.52,1.83,2.13,2.44,2.74,3.05])
    tests=read(root/"scored/summary.csv")
    pts=np.array([[x,y,d] for (x,y),d in product(xy[:-1],z)])
    ref={"map":[1,2,3,6,9],"xy":[1,2,3,4,9],"agreed":[1,2,3,9]}
    allscores={}
    maxerr=0.
    for t,(a,b) in EXPECTED.items():
        with np.load(models/(t+".npz"),allow_pickle=False) as q:
            edges=[q["block_"+v] for v in "xyz"]
            axes=[(edge[:-1]+edge[1:])/2 for edge in edges]
            clamp=pts.copy()
            clamp[:,2]=np.minimum(pts[:,2],axes[2][-1])
            cells=np.array([np.digitize(pts[:,j],edge)-1 for j,edge in enumerate(edges)])
            for m in MODELS:
                arr=q["physical"][:,list(q["models"]).index(m),:256].reshape(5,8,8,4)
                tr=np.mean([RegularGridInterpolator(axes,v)(clamp) for v in arr],axis=0)
                bc=arr[:,cells[0],cells[1],cells[2]].mean(axis=0)
                for method,calc in (("trilinear",tr),("block",bc)):
                    scores=read(root/"projection"/f"{t}__{m}__{method}.csv")
                    check([(r["mp_id"],float(r["depth_m"])) for r in scores]==list(product(names,z)),
                          "Station-depth ordering")
                    stored=np.array([float(r["score"]) for r in scores])
                    maxerr=max(maxerr,float(np.max(np.abs(stored-calc))))
                    check(np.allclose(calc,stored,atol=1e-10,rtol=0),"Station interpolation")
                    mat=stored.reshape(15,8)
                    for agg in ("mean","max"):
                        v=(np.mean if agg=="mean" else np.max)(mat,axis=1)
                        allscores[t,m,method,agg]=v
    for row in tests:
        m=row["mapping"]
        v=allscores[tuple(row[k] for k in ("interval","model","method","aggregation"))]
        h=np.array(ref[m])-1
        reject=[3,5] if m=="agreed" else []
        n=np.setdiff1d(np.arange(15),np.r_[h,reject])
        for pred,which in ((v,""),(distance,"distance_")):
            u=auc(pred,h,n)
            rows=[auc(pred,h[h//3==j],n[n//3==j]) for j in (1,2)
                  if (h//3==j).any() and (n//3==j).any()]
            expected=which+"auc" if which else "global_auc"
            check(abs(float(row[expected])-u)<1e-12,"AUC via rank sum")
            expected=which+"within" if which else "within_score"
            check(abs(float(row[expected])-np.mean(rows))<1e-12,"Row rank mean")
        pairs=np.array([(i,j) for i in h for j in n])
        tied=(v[pairs[:,0]]==v[pairs[:,1]])
        same=pairs[:,0]//3==pairs[:,1]//3
        check(tied.sum()==int(row["global_ties"]) and tied[same].sum()==int(row["within_ties"]),
              "Tie ledger")
    for folder in ("projection","scored"):
        manifest=json.loads((root/folder/"manifest.json").read_bytes())
        check(manifest["decision_sha256"]==DECISION,"Decision identity")
        for name,h in manifest["files"].items():
            check(digest(root/folder/name)==h,"Changed result: "+name)
    check(len(allscores)==60 and len(tests)==180,"Validation count")
    print(f"PASS: 30 grids, 3600 samples, maximum interpolation discrepancy {maxerr:.3g}; "
          "180 midrank AUC, within-row and tie comparisons; all table hashes.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,default=HERE/"transfer")
    p.add_argument("--models",type=Path,default=HERE/"models")
    a=p.parse_args()
    check_run(a.out,a.models)
