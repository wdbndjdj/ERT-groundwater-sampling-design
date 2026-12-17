#!/usr/bin/env python3
"""Independent check of coverage SI. No project modules, saved risks or fitted labels are imported."""
from __future__ import annotations
import os
for var in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[var]="1"
import argparse,csv,hashlib,json
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent
POPS={"common":[3,4,5,9,10,11,12],"endpoint03":[3],"endpoint09":[9]}
WITNESS=[0,1,1026,1281,1537]


def archive(path):
    with np.load(path,allow_pickle=False) as f:return {k:f[k] for k in f.files}


def response(path,keys):
    ix={k:j for j,k in enumerate(keys)}
    obs=np.full((14,len(keys),2),np.nan)
    with path.open(encoding="utf-8-sig",newline="") as f:
        for r in csv.DictReader(f):
            if r["pair_key"] not in ix or not r["r_canonical_ohm"]:continue
            ep=int(r["epoch"][1:])
            if ep<1 or ep>13:continue
            i=ix[r["pair_key"]]
            obs[ep,i,int(r["direction"]=="R")]=abs(float(r["r_canonical_ohm"]))
    with np.errstate(invalid="ignore",divide="ignore"):
        return {e:50*np.log((obs[e+1]/obs[e-1]).prod(1)) for e in POPS["common"]}


def irls(train,y,P):
    """Weighted-LS fixed point, separate from the original semismooth Newton implementation."""
    beta=np.zeros(train.shape[1])
    for step in range(1,1001):
        u=train@beta-y
        w=1.5/np.maximum(abs(u),1.5)
        z=train.T*w
        next_beta=np.linalg.solve(z@train+P,z@y)
        if np.linalg.norm(next_beta-beta,np.inf)<1e-11:
            stationarity=train.T@np.clip(train@next_beta-y,-1.5,1.5)+P@next_beta
            if np.linalg.norm(stationarity,np.inf)>1e-7:raise ArithmeticError("IRLS gradient")
            return next_beta,step
        beta=next_beta
    raise ArithmeticError("IRLS failed")


def check(root,observations,out):
    g=archive(root/"frozen/geometry.npz")
    yy=response(observations,g["keys"])
    stat=dict(irls_refits=0,max_irls_iterations=0,max_prediction_delta=0.,recomputed_predictions=0)
    derived={}
    for pop,wins in POPS.items():
        fold=[]
        for k in range(1,6):
            d=archive(root/f"frozen/{pop}_{k}.npz")
            with np.load(root/f"fits/{pop}_{k}.npz",allow_pickle=False) as f:coef=f["coef"]
            tr,te=d["tr"],d["te"]
            if np.intersect1d(g["abmn"][tr],g["abmn"][te]).size:raise RuntimeError("Purge failed")
            keep=np.unpackbits(d["keep"],axis=1,count=len(tr)).astype(bool)
            observed=np.stack([yy[e][te] for e in wins])
            if not np.isfinite(observed).all():raise RuntimeError("Invalid field data")
            med=np.empty(coef.shape[:-1])
            for j,mask in enumerate(keep):
                t=tr[mask]
                O=g["order"]-np.mean(g["order"][t],axis=0)
                Z=np.column_stack((g["physical"][te],O[te]))
                pred=coef[:,j]@Z.T
                med[:,j]=np.median(np.abs(pred-observed[:,None,None]),axis=-1)
                stat["recomputed_predictions"]+=int(pred.size)
                if j not in WITNESS:continue
                ids=np.unique(g["abmn"][t])
                # Redundant active-ID coefficients with a centred incidence design, not Helmert columns.
                E=np.zeros((len(t),96))
                E[np.arange(len(t))[:,None],g["abmn"][t]]=.25
                E=E[:,ids]-1/len(ids)
                np.testing.assert_allclose(E.sum(1),0,rtol=0,atol=1e-14)
                for m,h in enumerate((2,3)):
                    X=np.column_stack((g["physical"][t,:h],O[t],E))
                    Q=np.column_stack((g["physical"][te,:h],O[te]))
                    P=np.diag([0.]*h+[3.]*5+[1.2]*len(ids))
                    P[:h,:h]=g["prior"][:h,:h]
                    for pol,lam in enumerate([1.,len(t)/len(tr)] if j else [1.]):
                        for i,e in enumerate(wins):
                            beta,n=irls(X,yy[e][t],lam*P)
                            diff=float(np.max(abs(Q@beta[:h+5]-pred[i,pol,m])))
                            stat["max_prediction_delta"]=max(stat["max_prediction_delta"],diff)
                            stat["irls_refits"]+=1
                            stat["max_irls_iterations"]=max(stat["max_irls_iterations"],n)
            fold.append(med)
        mean=np.mean(fold,axis=0)
        for i,e in enumerate(wins):
            gains=mean[i,:,:,0]-mean[i,:,:,1]
            r=[gains[0,0],gains[1,0],gains[1,1],gains[2:514,1].mean(),gains[514:1026,1].mean(),
               gains[1026:,1].mean(),gains[1026:,1].mean()-gains[1,1]]
            derived[f"{'Common' if pop=='common' else 'Endpoint'} t{e:02}"]=r
    stat["checked_table_cells"]=0
    for line in (HERE/"coverage.tex").read_text(encoding="utf8").splitlines():
        if not line.startswith(("Common t","Endpoint t")) or "&" not in line:continue
        name,*cells=[s.strip().replace("$","") for s in line.rstrip("\\").split("&")]
        values=[f"{v:.4f}".replace("-0.","-.").removeprefix("0") for v in derived[name]]
        if cells!=values:raise RuntimeError((name,cells,values))
        stat["checked_table_cells"]+=len(cells)
    if not (stat["checked_table_cells"]==35 and stat["irls_refits"]==810 and stat["max_prediction_delta"]<1.e-6):
        raise ValueError(stat)
    stat["source_sha256"]=hashlib.sha256(observations.read_bytes()).hexdigest()
    stat["tex_sha256"]=hashlib.sha256((HERE/"coverage.tex").read_bytes()).hexdigest()
    stat["audit_sha256"]=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    stat["masked_witness_indices"]=WITNESS
    stat["independent_signed_gains"]=derived
    print({k:v for k,v in stat.items() if k!="independent_signed_gains"})
    result=json.dumps(stat,indent=2,sort_keys=True,allow_nan=False)+"\n"
    if out.exists() and out.read_text("utf8")!=result:raise RuntimeError("Audit changed: supply new --out")
    if not out.exists():out.write_text(result,encoding="utf8",newline="\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=HERE.parent)
    p.add_argument("--observations",type=Path,default=HERE.parents[2]/"ert_stage2/data/derived/observations.csv")
    p.add_argument("--out",type=Path,default=HERE/"audit.json")
    a=p.parse_args()
    check(a.root,a.observations,a.out)
