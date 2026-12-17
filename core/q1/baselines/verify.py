"""Independent, standard-library audit of the archived comparison and directional panel.

Does not import the study, solver, numerical libraries or their summary functions.
It reconstitutes the observations and the split/selection/scoring logic. Stored
inner scores and the directional fold errors are inputs, not independently refit.
"""
from __future__ import annotations
import argparse
import csv
import hashlib
import itertools
import json
import math
import statistics as stats
from collections import defaultdict
from pathlib import Path

HERE=Path(__file__).resolve().parent
MODELS=("base","well","smooth","background","informed","matched")
TUNED=("smooth","background","informed")
WINDOWS=(3,4,5,9,10,11,12)
KEYS=("population","epoch","fold")
METRICS=("mdae","mae","rmse","p90")
LAM=tuple(str(2.**j) for j in range(-14,5,2))
FOLDS=range(1,6)


def require(ok,detail):
    if not ok:
        raise ValueError(detail)


def check(row,**expected):
    for k,x in expected.items():
        if isinstance(x,str):
            ok=row[k]==x
        elif isinstance(x,float):
            ok=math.isclose(float(row[k]),x,rel_tol=1.e-10,abs_tol=1.e-9)
        else:
            ok=int(row[k])==x
        require(ok,(k,x,row[k],tuple(row.get(a) for a in KEYS)))


def rows(path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        yield from csv.DictReader(f)


def index(path,*cols):
    out={}
    for r in rows(path):
        key=tuple(r[c] for c in cols)
        require(key not in out,("duplicate",path,key))
        out[key]=r
    return out


def file_sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def key_sha(keys):
    return hashlib.sha256("".join(k+"\n" for k in keys).encode()).hexdigest()


def frozen(src,base,phys,spat):
    docs=[]
    for folder in (base,phys,spat):
        d=json.loads((folder/"checks.json").read_text(encoding="utf-8"))
        docs.append(d)
        for fname,expected in d["output_sha256"].items():
            require(file_sha(folder/fname)==expected,("output digest",folder,fname))
    b,p,s=docs
    require(b["source_sha256"]==s["source_hashes"],"different numerical inputs")
    for fname,digest in b["source_sha256"].items():
        require(file_sha(src/fname)==digest,("input digest",fname))
    for fname,digest in {**b["code_sha256"],"spatial.py":s["code_sha256"],
                         "export_physical.py":p["code_sha256"],
                         "DESIGN.md":b["protocol_sha256"],"SPATIAL_DESIGN.md":s["protocol_sha256"]}.items():
        require(file_sha(HERE/fname)==digest,("protocol or script digest",fname))
    require(file_sha(src/"configs/specificity.json")==s["coordinates_sha256"],"location protocol")
    require(file_sha(src/"docs/window_folds.csv")==b["reference_postfit_sha256"],"IRLS scores")
    require(b["output_sha256"]["tuning.csv"]==p["inner_choices_sha256"]==
            s["background_tuning_sha256"],"unmatched penalty selections")
    require(b["output_sha256"]["predictions.csv"]==p["reference_verified_after_refit"],
            "unmatched prediction archive")
    return {folder.name:file_sha(folder/"checks.json") for folder in (base,phys,spat)}


def observations(src):
    xy={int(r["electrode_id"]):(float(r["x_m"]),float(r["y_m"]))
        for r in rows(src/"data/derived/electrodes.csv")}
    folds={r["pair_key"]:int(r["strict_fold"]) for r in rows(src/"split_audit/pair_folds.csv")
           if r["pair_class"]=="simple"}
    q={key:tuple(map(int,key.replace("|","-").split("-"))) for key in folds}
    mesh={r["pair_key"]:r for r in rows(src/"results/mesh_filter.csv")}
    require(len(q)==2347 and mesh.keys()==q.keys(),"unexpected mesh support")
    g={}; usable=set()
    for key,(a,b,m,n) in q.items():
        u,v,w,z=[1/math.dist(xy[i],xy[j]) for i,j in ((a,m),(a,n),(b,m),(b,n))]
        g[key]=((u-v)-(w-z))/(2*math.pi)
        cancel=abs(g[key])*2*math.pi/(u+v+w+z)
        ok=float(mesh[key]["uncorrected_relative_error"])<=.25
        check(mesh[key],unit_halfspace=g[key],cancellation=cancel,kept_pde=int(ok))
        if ok and cancel>=.01:
            usable.add(key)
    bydir=defaultdict(dict)
    for r in rows(src/"data/derived/observations.csv"):
        ep=int(r["epoch"][1:])
        k=r["pair_key"]
        if ep>13 or k not in q:
            continue
        pair=bydir[ep,k]
        dr=r["direction"]
        require(dr in ("F","R") and dr not in pair,("duplicate reading",ep,k))
        v,i=float(r["vp_mv"]),float(r["in_ma"])
        pair[dr]=None
        if i>=1 and abs(v)>=1 and k in usable:
            resistance=int(r["polarity"])*v/i
            check(r,r_canonical_ohm=resistance)
            if resistance*g[k]>0:
                pair[dr]=100*math.log(abs(resistance))
    require(len(bydir)==2347*13 and all(len(r)==2 for r in bydir.values()),"incomplete surveys")
    L={(e,k):stats.fmean(pair.values()) for (e,k),pair in bydir.items() if None not in pair.values()}
    good={e:{k for k in q if (e-1,k) in L and (e+1,k) in L} for e in WINDOWS}
    common=set.intersection(*good.values())
    require((len(good[3]),len(good[9]),len(common))==(1932,1947,1810),"unexpected populations")
    return folds,q,L,good,common


def partitions(folds,q,eligible,k):
    def drop(keys,j):
        hidden={i for a in keys if folds[a]==j for i in q[a]}
        return [a for a in keys if hidden.isdisjoint(q[a])]
    def retain(keys,j=None):
        return [a for a in keys if a in eligible and (j is None or folds[a]==j)]
    geo=drop(folds,k)
    outer=retain(geo)
    yield "0",outer,retain(folds,k)
    held=[]
    for j in FOLDS:
        if j!=k:
            val=retain(geo,j)
            held.extend(val)
            yield str(j),retain(drop(geo,j)),val
    require(sorted(held)==sorted(outer),"inner validation coverage")


def support(q,tr,te):
    active={i for key in tr for i in q[key]}
    blind={i for key in te for i in q[key]}
    require(tr and te and not active.intersection(blind),"electrode overlap")
    return dict(n_train=len(tr),n_test=len(te),n_active=len(active),n_shared=0,
                train_hash=key_sha(tr),test_hash=key_sha(te))


def scores(ys):
    return dict(mdae=stats.median(ys),mae=stats.fmean(ys),
                rmse=math.sqrt(stats.fmean(y*y for y in ys)),
                p90=stats.quantiles(ys,n=10,method="inclusive")[8])


def select(key,inner,grid,sizes):
    chosen={"base":"limit","well":"limit"}
    for m in TUNED:
        options=LAM if m=="smooth" else (*LAM,"limit")
        losses={}
        for lam in options:
            held=[]
            for j,info in sizes.items():
                if j=="0":
                    continue
                r=inner[*key,j,m,lam]
                check(r,**info)
                require(max(float(r[x]) for x in ("grad","grad_physical"))<1e-8,"inner gradient")
                held.append(float(r["mdae"]))
            losses[lam]=stats.fmean(held)
        chosen[m]=next(l for l in reversed(options) if losses[l]<=min(losses.values())+1e-10)
        for l,loss in losses.items():
            check(grid[*key,m,l],inner_mean_mdae=loss,selected=int(chosen[m]==l),
                  on_grid_edge=int(l in (LAM[0],LAM[-1])),reduced_limit=int(l=="limit"))
    chosen["matched"]=chosen["background"]
    return chosen


def coefficient(row,diag,lam,size,gaussian):
    v=[float(row[f"block_{j:03d}"]) for j in range(257)]
    norm2=sum(x*x for x in v[:256])+4*v[-1]**2
    for i in range(256):
        for stride in (1,4,32):
            if (stride==1 and i%4==3) or (stride==4 and (i//4)%8==7) or (stride==32 and i>=224):
                continue
            norm2+=2*((v[i]-v[i+stride])*(1.5 if stride==1 else 1.))**2
    check(row,lam=lam)
    check(diag,lam=lam,physical_min=min(v),physical_max=max(v),norm_H=math.sqrt(norm2),
          n_columns=size,gain_absmax=0.)
    require(float(diag["relgrad"])<1e-8 and float(diag["max_abs_prediction_error"])<1e-5,
            "physical refit convergence")
    if size<257:
        a=v[-1]
        c=v[gaussian.index(1.)]-a if size==3 else 0.
        b=v[0]-a-c*gaussian[0]
        require(max(abs(x-a-b*(i<256 and i%4==0)-c*gaussian[i])
                    for i,x in enumerate(v))<1e-9,"reduced basis support")


def full_audit(src,base,phys):
    folds,q,L,good,common=observations(src)
    predict=defaultdict(list)
    for a in rows(base/"predictions.csv"):
        predict[tuple(a[x] for x in KEYS)].append(a)
    fit=index(base/"fits.csv",*KEYS,"model")
    parts=index(base/"splits.csv",*KEYS,"inner")
    inner=index(base/"inner.csv",*KEYS,"inner","model","lam")
    grid=index(base/"tuning.csv",*KEYS,"model","lam")
    means=index(base/"means.csv",*KEYS[:2],"model")
    cmp=index(base/"comparisons.csv",*KEYS[:2],"reference","candidate")
    v=index(phys/"coefficients.csv",*KEYS,"model")
    diag=index(phys/"diagnostics.csv",*KEYS,"model")
    gaussian=[float(r["screen_gaussian"]) for r in rows(src/"identifiability/basis.csv")]
    require([len(z) for z in (predict,fit,parts,inner,grid,means,cmp,v,diag)]==
            [45,270,225,5760,1440,54,72,270,270],"unexpected archive length")
    checks=0; worst=0.
    for pop,epochs in (("endpoints",(3,9)),("intersection",WINDOWS)):
        for e in epochs:
            valid=common if pop=="intersection" else good[e]
            window=(pop,f"t{e:02d}")
            metrics=defaultdict(list); penalties=defaultdict(list)
            for k in FOLDS:
                key=(*window,str(k))
                sizes={}
                for j,tr,te in partitions(folds,q,valid,k):
                    sizes[j]=support(q,tr,te)
                    check(parts[*key,j],**sizes[j])
                    if j=="0":
                        test=te
                opt=select(key,inner,grid,sizes)
                held=predict[key]
                require([r["pair_key"] for r in held]==test,"prediction key drift")
                actual=[L[e+1,t]-L[e-1,t] for t in test]
                worst=max(worst,max(abs(float(r["observed"])-y) for r,y in zip(held,actual,strict=True)))
                checks+=len(held)
                for m,l in opt.items():
                    y=scores([abs(float(a[m])-t) for a,t in zip(held,actual,strict=True)])
                    metrics[m].append(y)
                    penalties[m].append(l)
                    size=(2 if m in ("base","background") else 3) if l=="limit" else 257
                    check(fit[*key,m],**sizes["0"],**y,lam=l,n_physical=size)
                    coefficient(v[*key,m],diag[*key,m],l,size,gaussian)
            avg={m:{f:stats.fmean(a[f] for a in ar) for f in METRICS} for m,ar in metrics.items()}
            for m,p in penalties.items():
                check(means[*window,m],**avg[m],n=len(valid),n_257=5-p.count("limit"),
                      n_low=p.count(LAM[0]),n_high=p.count(LAM[-1]),lam_by_fold=";".join(p))
            for (name,epoch,a,b),r in cmp.items():
                if (name,epoch)!=window:
                    continue
                x,y=[[z["mdae"] for z in metrics[m]] for m in (a,b)]
                omit=[100*(1-(sum(y)-t)/(sum(x)-s)) for s,t in zip(x,y,strict=True)]
                gain={f+"_gain_pct":100*(1-avg[b][f]/avg[a][f]) for f in METRICS}
                check(r,**gain,ref_mdae=avg[a]["mdae"],cand_mdae=avg[b]["mdae"],
                      ref_mae=avg[a]["mae"],cand_mae=avg[b]["mae"],
                      delta_mdae=avg[a]["mdae"]-avg[b]["mdae"],
                      wins=sum(t<s for s,t in zip(x,y,strict=True)),
                      ties=sum(t==s for s,t in zip(x,y,strict=True)),omit_min=min(omit),omit_max=max(omit))
    require(checks==16549 and worst<1e-9,"observed response drift")
    return fit,dict(n_keys=len(q),n_predictions=checks,max_response_error=worst,
                    n_partitions=len(parts),n_inner_scores=len(inner),n_tuning_options=len(grid),
                    n_refits=len(v),n_comparisons=len(cmp))


def count(x,z,tol=1.e-6):
    diffs=[(v-z)/max(1.,abs(v),abs(z)) for v in x]
    return sum(d<-tol for d in diffs),sum(abs(d)<=tol for d in diffs)


def ranks(r,ids,med,mean,xyz):
    x=[med[i] for i in ids]
    b,t=count(x,med[0])
    b10,t10=count(x,med[0],1.e-5)
    u,v=count([mean[i] for i in ids],mean[0])
    best=[i for i in ids if count([med[i]],min(x))[1]]
    location=xyz[best[0]] if len(best)==1 and t<len(ids) else ("","","")
    check(r,n=len(ids),actual_mdae=med[0],actual_mae=mean[0],n_better=b,n_tied=t,
          n_worse=len(ids)-b-t,rank_low=1+b,rank_high=1+b+t,n_better_tol10=b10,n_tied_tol10=t10,
          all_tied=int(t==len(ids)),min_mdae=min(x),max_mdae=max(x),n_min_ties=len(best),
          best_x=location[0],best_y=location[1],best_z=location[2],mae_n_better=u,mae_n_tied=v)


def directional_audit(fit,spat):
    summary=index(spat/"summary.csv",*KEYS[:2],"group")
    byfold=index(spat/"foldwise.csv",*KEYS,"group")
    neutral=index(spat/"neutral.csv",*KEYS)
    diag=index(spat/"diagnostics.csv",*KEYS)
    dirs=index(spat/"directions.csv",*KEYS[:2],"id")
    require((len(summary),len(byfold),len(neutral),len(diag),len(dirs))==(63,315,45,45,6561),
            "directional row count")
    depths=(.35,1.075,1.75,2.925)
    xyz=[(10.43754,10.74988,1.75),*itertools.product(range(1,14),range(1,15),depths)]
    xyz=[tuple(map(float,c)) for c in xyz]
    distance=[math.dist(t[:2],xyz[0][:2]) for t in xyz]
    ids=range(1,len(xyz))
    groups={"all_depths":ids,"far_all_depths":[i for i in ids if distance[i]>=3],
            "far_same_depth":[i for i in ids if distance[i]>=3 and xyz[i][2]==1.75]}
    for d in depths:
        groups["same_depth" if d==1.75 else f"depth_{d}"]=[i for i in ids if xyz[i][2]==d]
    for window in sorted({k[:2] for k in fit}):
        x=[dirs[*window,str(j)] for j in range(len(xyz))]
        arrays=[[[float(r[f"fold{k}_{metric}"]) for r in x] for k in FOLDS]
                for metric in ("mdae","mae")]
        med,mean=arrays
        avg,mae=[[stats.fmean(v) for v in zip(*arr,strict=True)] for arr in arrays]
        ref=[]
        for k in FOLDS:
            key=(*window,str(k))
            background=fit[*key,"background"]
            m=float(background["mdae"])
            ref.append(m)
            check(neutral[key],background_mdae=m,n_better=0,n_tied=728,rank_low=1,rank_high=729)
            check(fit[*key,"matched"],mdae=med[k-1][0],mae=mean[k-1][0])
            check(diag[key],lam=background["lam"],n_train=int(background["n_train"]),
                  n_test=int(background["n_test"]))
            require(float(diag[key]["max_relgrad"])<1e-8 and
                    sum(int(diag[key][s]) for s in ("n_active_set","n_newton"))==729,
                    "unverified directions")
        base=stats.fmean(ref)
        for i,r in enumerate(x):
            xx,yy,zz=xyz[i]
            check(r,x=xx,y=yy,z=zz,actual=int(i==0),distance_xy=distance[i],mdae=avg[i],mae=mae[i],
                  mdae_gain_pct=100*(1-avg[i]/base))
        for name,group in groups.items():
            r=summary[*window,name]
            ranks(r,group,avg,mae,xyz)
            omit=[]
            for k in FOLDS:
                ranks(byfold[*window,str(k),name],group,med[k-1],mean[k-1],xyz)
                partial=[(5*avg[i]-med[k-1][i])/4 for i in range(len(avg))]
                omit.append(count([partial[i] for i in group],partial[0]))
            check(r,background_mdae=base,actual_gain_pct=100*(1-avg[0]/base),
                  omit_min_better=min(a for a,_ in omit),omit_max_better=max(a for a,_ in omit),
                  omit_max_tied=max(t for _,t in omit))
    return dict(n_directions=len(dirs),n_neutral=len(neutral),n_rank_panels=len(summary),
                n_foldwise_rank_panels=len(byfold))


def main():
    cli=argparse.ArgumentParser()
    cli.add_argument("--source",type=Path,default=HERE.parents[1]/"ert_stage2")
    cli.add_argument("--base",type=Path,default=HERE/"full")
    cli.add_argument("--phys",type=Path,default=HERE/"physical")
    cli.add_argument("--spat",type=Path,default=HERE/"spatial")
    cli.add_argument("--save",type=Path)
    a=cli.parse_args()
    digests=frozen(a.source,a.base,a.phys,a.spat)
    fit,results=full_audit(a.source,a.base,a.phys)
    stats_out=dict(comparison=results,directional=directional_audit(fit,a.spat),
                   checked_manifests=digests,code_sha256=file_sha(Path(__file__)),
                   mesh_filter_sha256=file_sha(a.source/"results/mesh_filter.csv"))
    text=json.dumps(stats_out,indent=2,allow_nan=False)
    if a.save:
        require(a.save.resolve().parent==HERE,"save only beside this script")
        with a.save.open("x",encoding="utf-8") as f:
            f.write(text+"\n")
        require(json.loads(a.save.read_text(encoding="utf-8"))==stats_out,"audit readback")
    print("PASS",text)


if __name__=="__main__":
    main()
