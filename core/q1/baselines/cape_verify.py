"""Independent Cape audit from canonical geometry, original-sign resistance and caches.

This file does not import the field loader, inversion code or aggregation code.
The stored numerical acceptability mask and trained predictions are inputs.
No fit, forward solve or location selection is carried out here.
"""
from __future__ import annotations
import argparse
from collections import defaultdict
import csv
from datetime import date
import hashlib
import itertools
import json
import math
import os
from pathlib import Path
from statistics import fmean,median,quantiles
import struct

for env in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[env]="1"
import numpy as np

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
SOURCE=ROOT/"external_na"/"derived"
FLAGS={"t0721_1","t0723_1"}
PAIRS=list(itertools.combinations(range(1,5),2))
MODELS=("B","K","smooth","background","informed","matched")
NAMED=("base","well",*MODELS[2:])
METRICS=("mdae","mae","rmse","p90","bias")
MIRROR=("D","MAE_I","MAE_P","MAE_mid","advantage","mid_advantage","MdAE_I","MdAE_P","MdAE_mid")


def ok(test,why):
    if not test:
        raise ValueError(why)


def read(p):
    with p.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))


def lookup(p,*identifier):
    records=read(p)
    keyed={tuple(row[c] for c in identifier):row for row in records}
    ok(len(records)==len(keyed),("duplicate",p))
    return keyed


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def ihash(idx):
    return hashlib.sha256(struct.pack("<"+"q"*len(idx),*idx)).hexdigest()


def check_table(out):
    info=json.loads((out/"checks.json").read_text(encoding="utf-8"))
    for name,h in info["output_sha256"].items():
        ok(digest(out/name)==h,("output digest",name))
    return info


def check(row,**expected):
    for k,v in expected.items():
        if isinstance(v,str):
            equal=row[k]==v
        elif isinstance(v,(int,np.integer)):
            equal=int(row[k])==int(v)
        else:
            equal=math.isclose(float(row[k]),v,abs_tol=2.e-8,rel_tol=1.e-9)
        ok(equal,(k,v,row[k],row.get("survey"),row.get("fold"),row.get("model")))


def source_inputs():
    wells={}; bands={}
    for v in read(SOURCE/"electrodes.csv"):
        j=int(v["electrode_id"])
        well=int(v["well_id"])
        wells[j]=well
        depth=int(float(v["depth_m"]))
        bands[j]=(well-1)*4+(depth-7)//6
    geoms=read(SOURCE/"geometry.csv")
    res=read(SOURCE/"resistance.csv")
    times=read(SOURCE/"surveys.csv")
    ok(len(times)==34 and len(geoms)==len(res)==7200,"unrecognised source dimensions")
    q={}; wholes={}; code={}
    entries=defaultdict(list)
    for j,(r,z) in enumerate(zip(geoms,res,strict=True),1):
        ok(int(r["row_id"])==int(z["row_id"])==j,"index alignment")
        idx=int(r["key_id"])-1
        electrodes=frozenset(int(r[c]) for c in "ABMN")
        ok(len(electrodes)==4 and electrodes==q.setdefault(idx,electrodes),"canonical electrode set")
        wholes[idx]=frozenset(wells[a] for a in electrodes)
        code[idx]=sum(2**b for b in set(bands[a] for a in electrodes))
        entries[idx].append((float(r["halfspace_g_per_m"]),z))
    n=len(entries)
    ok(set(q)==set(range(3144)),"canonical keys")
    machine={}; eligible=set()
    keys=read(ROOT/"cape/eligibility/keys.csv")
    for key in keys:
        i=int(key["key_id"])-1
        machine[i]=bool(int(key["machine"]))
        fold=PAIRS.index(tuple(sorted(wholes[i])))+1 if len(wholes[i])==2 else 0
        check(key,fold=fold,multiplicity=len(entries[i]),band_code=code[i])
        if int(key["common"]):
            eligible.add(i)
    L=[]
    for r in times:
        s=r["survey_id"]
        good={}
        for idx,group in entries.items():
            # Resistance and geometrical factor here are BOTH in raw electrode
            # orientation. There is no dependency on the loader's sign correction.
            values=[100*math.log(abs(float(z[s]))) for g,z in group if g*float(z[s])>0]
            if len(values)==len(group) and machine[idx]:
                good[idx]=fmean(values)
        L.append(good)
    common=set.intersection(*(set(L[i]) for i in range(1,len(L)) if times[i]["survey_id"] not in FLAGS))
    ok(eligible==common and len(common)==3063 and n==3144,"common membership")
    targets={}
    for j in range(1,len(times)):
        current=times[j]
        s="pre" if j==1 else current["survey_id"]
        d=-1 if j==1 else (date.fromisoformat(current["file_date_from"])-date(2002,7,16)).days
        phase="pre" if d<0 else "near" if d<=2 else "passage" if d<=5 else "late"
        origin=L[0 if j==1 else 1]
        support=set(origin)&set(L[j])&common
        y={i:L[j][i]-origin[i] for i in support}
        targets[s]=(dict(survey=s,day=d,phase=phase,flag=int(s in FLAGS)),y)
    return q,wholes,code,targets


def make_splits(q,wells,code):
    folds={}
    for k,pair in enumerate(PAIRS,1):
        tr=[i for i in range(len(q)) if wells[i].isdisjoint(pair)]
        te=[i for i in range(len(q)) if wells[i]==set(pair)]
        ok(len(tr)==776 and len(te)==398,"pre-QC geometry")
        groups={}
        for j in set(code[i] for i in tr):
            validation=[i for i in tr if code[i]==j]
            blind=frozenset().union(*(q[i] for i in validation))
            groups[j]=([i for i in tr if blind.isdisjoint(q[i])],validation)
        folds[k]=(tr,te,groups)
    return folds


def scores(values,pred):
    signed=[float(x)-a for a,x in zip(values,pred,strict=True)]
    err=[abs(z) for z in signed]
    return dict(mdae=median(err),mae=fmean(err),rmse=math.sqrt(fmean(a*a for a in err)),
                p90=quantiles(err,n=10,method="inclusive")[8],bias=median(signed))


def mirror(y,a,b):
    x=scores(y,a);z=scores(y,b);mid=scores(y,(a+b)/2)
    D=.5*fmean(abs(float(i)-float(j)) for i,j in zip(a,b,strict=True))
    advantage=z["mae"]-x["mae"]
    ok(abs(advantage)<=2*D+1.e-10,"mirror distance bound")
    return dict(D=D,MAE_I=x["mae"],MAE_P=z["mae"],MAE_mid=mid["mae"],
                MdAE_I=x["mdae"],MdAE_P=z["mdae"],MdAE_mid=mid["mdae"],
                advantage=advantage,mid_advantage=mid["mae"]-x["mae"],
                agreement=advantage/(2*D) if D else "")


def audit_aggregate(out,records,reflection=False):
    model="predictor" if reflection else "model"
    fields=MIRROR if reflection else METRICS
    daily=lookup(out/"dates.csv","series","phase","day",model)
    phase=lookup(out/"phases.csv","series","phase",model)
    def average(group):
        val={name:fmean(row[name] for row in group) for name in fields}
        if reflection:
            val["agreement"]=val["advantage"]/(2*val["D"]) if val["D"] else ""
        return val
    for series in ("main","include_flags"):
        by_day=defaultdict(list); by_phase=defaultdict(list)
        for r in records:
            if r["flag"] and series=="main":
                continue
            by_day[series,r["phase"],str(r["day"]),r[model]].append(r)
        for key,batch in by_day.items():
            agg=average(batch)
            check(daily.pop(key),**agg,n_components=len(batch))
            by_phase[key[0],key[1],key[3]].append(agg)
        for key,batch in by_phase.items():
            check(phase.pop(key),**average(batch),n_components=len(batch))
    ok(not daily and not phase,"surplus aggregation rows")


def compare_orbit(base,reflection,orbit):
    """Compare K and B to an independently aggregated, symmetry-aware location run."""
    keys={"folds":("survey","fold","model"),"surveys":("survey","model"),
          "dates":("series","day","model"),"phases":("series","phase","model")}
    deviation={}
    for stem,cols in keys.items():
        local=lookup(base/(stem+".csv"),*cols)
        main=lookup(orbit/(stem+".csv"),*cols)
        seen=0; worst=0.
        for key,r in local.items():
            if key[-1] not in ("B","K"):
                continue
            ext=main[key]
            for c in METRICS:
                worst=max(worst,abs(float(ext[c])-float(r[c])))
            seen+=1
        ok(seen*3==len(local) and worst<1.e-5,("location aggregation discrepancy",stem,worst))
        deviation[stem]=worst
    for filename,key,here in (("mirror.csv","survey","surveys"),("mirror_by_phase.csv","phase","phases")):
        ext={r[key]:r for r in read(orbit/filename) if r["predictor"]=="primary"}
        loc={r[key]:r for r in read(reflection/(here+".csv"))
             if r["predictor"]=="K" and r.get("series","main")=="main"}
        ok(loc.keys()==ext.keys(),"independent K mirror support")
        worst=max(abs(float(row[m])-float(ext[z][m])) for z,row in loc.items()
                  for m in (*MIRROR,"agreement"))
        ok(worst<1.e-5,("independent K mirror scores",worst))
        deviation[here+"_mirror"]=worst
    return deviation


def audit(base,reflection,anchor):
    info=check_table(base)
    ref=check_table(reflection)
    for f,h in info["inputs"].items():
        ok(digest(ROOT/f)==h,("source digest",f))
    ok(ref["signature"]==info["signature"],"different input signatures")
    cache=HERE/"cape/cache"/info["signature"][:16]
    saved=json.loads((cache/"complete.json").read_text(encoding="utf-8"))
    hashes={r["file"]:r["sha256"] for r in saved["files"]}
    q,wells,band,targets=source_inputs()
    pre=make_splits(q,wells,band)
    inner=lookup(base/"inner_splits.csv","survey","fold","inner_id")
    outer=lookup(base/"folds.csv","survey","fold","model")
    fits=lookup(base/"fits.csv","survey","fold","model")
    chosen=lookup(base/"tuning.csv","survey","fold","model","lam")
    survey=lookup(base/"surveys.csv","survey","model")
    mirrors=lookup(reflection/"surveys.csv","survey","predictor")
    with np.load(ROOT/"cape/operators/primary.npz",allow_pickle=False) as op:
        S=op["S"]
    # x ↦ 14−x in block-major order, derived without the model's permutation helper.
    perm=[(7-i//36)*36+i%36 for i in range(288)]+[288]
    main=[]; mir=[]; discrepancy=0.; inner_err=0.; prior_err=0.; counter=0; ninner=0; ntest=0
    for name,(meta,y) in targets.items():
        got=defaultdict(list)
        for k,(geotr,geote,groups) in pre.items():
            tr=[i for i in geotr if i in y]
            te=[i for i in geote if i in y]
            counter+=1
            ntest+=len(te)
            key=(name,str(k))
            active=[]
            for j,(it,iv) in groups.items():
                a=[i for i in it if i in y]; b=[i for i in iv if i in y]
                if b:
                    check(inner.pop((*key,str(j))),n_fit=len(a),n_val=len(b),
                          fit_hash=ihash(a),val_hash=ihash(b),n_shared=0)
                    ninner+=1
                    active.extend(b)
            ok(sorted(active)==tr,"incomplete inner coverage")
            path=cache/f"{name}_f{k}.npz"
            ok(digest(path)==hashes.pop(path.name),"invalid prediction cache")
            with np.load(path,allow_pickle=False) as z:
                ok(z["tr"].tolist()==tr and z["te"].tolist()==te and
                   tuple(z["models"])==NAMED,"outer support/order")
                pr=z["predictions"]; v=z["physical"]; lam=z["lam"]
                val=z["validation"]; family=z["family"]; grid=z["grid"]
            yvalid=np.array([y[i] for i in tr])
            pooled=np.median(np.abs(val-yvalid[:,None]),axis=0)
            for j,(f,l) in enumerate(zip(family,grid,strict=True)):
                row=chosen.pop((*key,f,"limit" if np.isinf(l) else str(float(l))))
                eligible=(family==f)&(pooled<=pooled[family==f].min()+1.e-10)
                check(row,pooled_mdae=pooled[j],selected=int(l==grid[eligible].max()))
                inner_err=max(inner_err,abs(float(row["pooled_mdae"])-pooled[j]))
            actual=[y[i] for i in te]
            for j,m in enumerate(MODELS):
                r=outer.pop((*key,m)); f=fits.pop((*key,m))
                metrics=scores(actual,pr[:,j])
                discrepancy=max(discrepancy,max(abs(float(r[a])-x) for a,x in metrics.items()))
                check(r,**meta,n_train=len(tr),n=len(te),**metrics)
                check(f,**meta,tr_hash=ihash(tr),te_hash=ihash(te),ntr=len(tr),nte=len(te),
                      lam="limit" if np.isinf(lam[j]) else str(float(lam[j])))
                got[m].append(metrics)
                if k==1 and m in ("K","informed","matched","background"):
                    alt=pr[:,j] if m=="background" else pr[:,j]+S[te]@(v[j,perm]-v[j])
                    item=dict(**meta,predictor=m,**mirror(actual,pr[:,j],alt))
                    check(mirrors.pop((name,m)),**item)
                    mir.append(item)
            if anchor:
                with np.load(anchor/path.name,allow_pickle=False) as z:
                    ok(z["tr"].tolist()==tr and z["te"].tolist()==te,"location-run support mismatch")
                    for j,m in enumerate(("B","K")):
                        prior_err=max(prior_err,float(np.max(abs(z[m]-pr[:,j]))))
        for m,g in got.items():
            item=dict(**meta,model=m,**{s:fmean(z[s] for z in g) for s in METRICS})
            check(survey.pop((name,m)),**item,n_components=6)
            main.append(item)
    ok(not any((hashes,inner,outer,fits,chosen,survey,mirrors)),"untested rows")
    ok(prior_err<1.e-5 and counter==198 and ninner==13776,"incomplete validation")
    audit_aggregate(base,main)
    audit_aggregate(reflection,mir,True)
    return dict(signature=info["signature"],outer_cases=counter,inner_partitions=ninner,n_test=ntest,
                raw_readings=7200*34,fold_metrics=counter*6*len(METRICS),inner_options=counter*32,
                mirror_surveys=len(mir),max_abs_outer_metric=float(discrepancy),
                max_abs_pooled_error=float(inner_err),max_abs_B_K_prediction=prior_err if anchor else None,
                code_sha256=digest(Path(__file__)),fold_report_sha256=digest(base/"checks.json"),
                reflection_report_sha256=digest(reflection/"checks.json"))


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--base",type=Path,default=HERE/"cape/full")
    cli.add_argument("--reflection",type=Path,default=HERE/"cape/reflection")
    cli.add_argument("--anchor",type=Path)
    cli.add_argument("--orbit",type=Path)
    cli.add_argument("--save",type=Path)
    args=cli.parse_args()
    summary=audit(args.base,args.reflection,args.anchor)
    if args.orbit:
        summary["independent_location_max_abs"]=compare_orbit(args.base,args.reflection,args.orbit)
    text=json.dumps(summary,indent=2,allow_nan=False)
    if args.save:
        ok(args.save.resolve().parent==HERE/"cape","save audit under cape/ only")
        with args.save.open("x",encoding="utf-8") as f:
            f.write(text+"\n")
        ok(json.loads(args.save.read_text(encoding="utf-8"))==summary,"audit readback")
    print("PASS",text)
