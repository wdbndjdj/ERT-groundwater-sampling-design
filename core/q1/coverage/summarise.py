"""Stage 3: paired control distributions and exact signed loss decompositions."""
from __future__ import annotations
from shared import (np,Path,HERE,PLAN,POPS,SIZES,METRICS,POLICIES,require,text_hash,
                    artifacts,load_np,dump,js,batches)
from run import SEAL
import argparse
from itertools import combinations

MASKS=dict(batches())
TERMS=("row_reduction","stratification","structured_deletion","remaining_near","penalty")
GROUPS=("full","uniform","stratified","electrode","near")


def dist(a):
    a=np.asarray(a)
    q=np.quantile(a,[.025,.50,.975],method="linear")
    return dict(mean=float(a.mean()),q025=float(q[0]),q50=float(q[1]),q975=float(q[2]))


def check_fits(fits):
    m=artifacts(fits)
    require(m["frozen_seal"]==SEAL and text_hash(HERE/"run.py")==m["code"],"Fit version")
    require(m["metric"]==list(METRICS) and m["policy"]==list(POLICIES),"Axis definition")
    return m


def risk_rows(r,meta):
    """r axes are masks, policies, models; equal-fold risks before taking any ratios."""
    values=r[...,0]-r[...,1]
    for j,policy in enumerate(POLICIES):
        near=values[1,j]
        for method,sub in MASKS.items():
            b,k=r[sub,j].mean(axis=0)
            d=values[sub,j]
            require(abs(b-k-d.mean())<1e-11,"Gain identity")
            yield dict(**meta,policy=policy,method=method,n_draws=len(d),
                    R_B=b,R_K=k,G=d.mean(),gain_pct=100*d.mean()/b,
                    **{"G_"+q:x for q,x in dist(d).items() if q!="mean"},
                    minus_near=d.mean()-near,
                    fraction_le_near=(d<=near).mean() if len(d)>1 else "")


def terms(r,meta):
    g=r[...,0]-r[...,1]
    scale=r[0,0,0]
    require(np.array_equal(r[0,0],r[0,1]),"Full fit not shared")
    loss=g[0,0]-g[1,0]
    for j,policy in enumerate(POLICIES):
        path=[g[MASKS[m],j] for m in GROUPS]+[g[MASKS["near"],0]]
        parts=[a-b for a,b in zip(path,path[1:])]
        require(np.allclose(sum(parts),loss,rtol=0,atol=1e-11),"Path identity")
        row=dict(**meta,path=policy,reference_R_B=scale,G_full=g[0,0],
                     G_near_fixed=g[1,0],G_near_scaled=g[1,1],loss=loss,
                     loss_pct_full_B=100*loss/scale)
        for name,a in zip(TERMS,parts):
            row[name]=a.mean()
            row[name+"_pct_full_B"]=100*a.mean()/scale
        yield row


def shifts(r,meta):
    g=r[...,0]-r[...,1]
    scale=r[0,0,0]
    for method,sub in MASKS.items():
        delta=g[sub,1]-g[sub,0]
        yield dict(**meta,method=method,n_draws=len(delta),
                    B_scaled_minus_fixed=(r[sub,1,0]-r[sub,0,0]).mean(),
                    K_scaled_minus_fixed=(r[sub,1,1]-r[sub,0,1]).mean(),
                    **{"G_scaled_minus_fixed_"+k:v for k,v in dist(delta).items()},
                    G_shift_pct_full_B=100*delta.mean()/scale)


def chrono(a):
    """All pairwise chronological contrasts on fixed common keys, controls paired by mask."""
    for (i,e),(h,f) in combinations(enumerate(POPS["common"]),2):
        for j,policy in enumerate(POLICIES):
            for m,name in enumerate(METRICS):
                change=a[i,:,j,:,m]-a[h,:,j,:,m]
                gain=change[:,0]-change[:,1]
                for method,sub in MASKS.items():
                    d=gain[sub]
                    yield dict(epoch1=f"t{e:02d}",epoch2=f"t{f:02d}",metric=name,policy=policy,
                               method=method,n_draws=len(d),delta_B=change[sub,0].mean(),
                               delta_K=change[sub,1].mean(),**{"G1_minus_G2_"+x:v for x,v in dist(d).items()},
                               fraction_le_zero=(d<=0).mean() if len(d)>1 else "")


def summarise(fits,out):
    seal=check_fits(fits)
    out.mkdir(parents=True,exist_ok=False)
    tables={k:[] for k in ("risks","path","penalty","by_fold","omit_fold","omit_path","chronology")}
    for pop,epochs in POPS.items():
        fold=[]
        for k in range(1,6):
            obj=load_np(fits/f"{pop}_{k}.npz")
            require(obj["epochs"].tolist()==list(epochs),"Epoch mismatch")
            fold.append(obj["risk"])
        stack=np.stack(fold)
        require(stack.shape==(5,len(epochs),sum(SIZES),2,2,3),"Dimensions")
        require(np.isfinite(stack).all() and stack.min()>0,"Invalid risks")
        pooled=stack.mean(0)
        if pop=="common":
            tables["chronology"].extend(chrono(pooled))
        for i,e in enumerate(epochs):
            for m,metric in enumerate(METRICS):
                a=stack[:,i,:,:,:,m]
                r=pooled[i,:,:,:,m]
                info=dict(population=pop,epoch=f"t{e:02d}",metric=metric)
                tables["risks"].extend(risk_rows(r,info))
                tables["path"].extend(terms(r,info))
                tables["penalty"].extend(shifts(r,info))
                for k in range(5):
                    tables["by_fold"].extend(risk_rows(a[k],dict(**info,fold=k+1)))
                    b=np.delete(a,k,axis=0).mean(0)
                    meta=dict(**info,omitted=k+1)
                    tables["omit_fold"].extend(risk_rows(b,meta))
                    tables["omit_path"].extend(terms(b,meta))
    hashes={name+".csv":dump(out/(name+".csv"),rows) for name,rows in tables.items()}
    manifest=js(out/"manifest.json",dict(plan=PLAN,frozen_seal=SEAL,fit_seal=text_hash(fits/"manifest.json"),
            files=hashes,n_rows={k:len(v) for k,v in tables.items()},code=text_hash(HERE/"summarise.py"),
            n_fits=seal["n_fits"],terms=TERMS))
    print("Summary manifest SHA256:",manifest)
    print("MdAE absolute, scaled path: full, near-fixed, near-scaled, loss, five parts")
    for row in tables["path"]:
        if row["metric"]=="mdae" and row["path"]=="scaled":
            print(row["population"],row["epoch"],*[f"{row[c]:.5f}" for c in
                ("G_full","G_near_fixed","G_near_scaled","loss")+TERMS])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fits",type=Path,default=HERE/"fits")
    p.add_argument("--out",type=Path,default=HERE/"results")
    a=p.parse_args()
    summarise(a.fits.resolve(),a.out.resolve())
