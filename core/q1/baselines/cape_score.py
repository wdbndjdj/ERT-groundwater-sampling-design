"""Score the complete fixed-support Cape panel, never a partial-field subset."""
from __future__ import annotations
from cape_fit import (OUT,ROOT,HERE,MODELS,TUNED,OPTIONS,DIAG,np,cd,json,time,
                      need,sha,memory_mib,plan,verify_npz,digest_json,input_hashes)
from nested import save_csv,save_json,label,score,GRID
from collections import defaultdict,Counter
from pathlib import Path
from statistics import fmean
import argparse

NAME=dict(zip(MODELS,("B","K",*MODELS[2:]),strict=True))
METRICS=("mdae","mae","p90","rmse","bias")
PAIRS=(("B","K"),("B","smooth"),("B","background"),("smooth","K"),("background","K"),
       ("background","matched"),("background","informed"),("smooth","informed"))


def verified_index(meta,sig,cache,jobs):
    frozen=json.loads((cache/"inputs.json").read_text(encoding="utf-8"))
    need(digest_json(frozen)==sig and meta["inputs"]==input_hashes(),"stale inputs")
    done=json.loads((cache/"complete.json").read_text(encoding="utf-8"))
    need(done["signature"]==sig and done["outer"]==len(jobs)==len(done["files"])==198,
         "no complete cache for these inputs")
    entries={r["file"]:r for r in done["files"]}
    for path,signature,*_ in jobs.values():
        f=entries[path.name]
        need(f["signature"]==signature and f["sha256"]==sha(path.read_bytes()),
             "cached signature or digest mismatch: "+path.name)
    return done


def reduce_scores(rows,keys):
    buckets=defaultdict(list)
    for r in rows:
        buckets[tuple(r[k] for k in keys)].append(r)
    return [dict(**dict(zip(keys,k,strict=True)),**{m:fmean(r[m] for r in group) for m in METRICS},
                 n_components=len(group)) for k,group in buckets.items()]


def group_metrics(rows,identifiers):
    groups=defaultdict(dict)
    for r in rows:
        key=tuple(r[k] for k in identifiers)
        need(r["model"] not in groups[key],"duplicate model row")
        groups[key][r["model"]]=r
    summaries=[]; contrasts=[]
    for key,by in groups.items():
        need(set(by)==set(NAME.values()),"incomplete comparison")
        meta=dict(zip(identifiers,key,strict=True))
        for row in by.values():
            extras={}
            for ref in ("B","K","smooth","background"):
                extras["gain_"+ref+"_pct"]=100*(1-row["mdae"]/by[ref]["mdae"])
                extras["delta_"+ref]=by[ref]["mdae"]-row["mdae"]
            summaries.append(dict(**row,**extras))
        for x,y in PAIRS:
            a,b=by[x],by[y]
            contrasts.append(dict(**meta,reference=x,candidate=y,
                                  ref_mdae=a["mdae"],cand_mdae=b["mdae"],
                                  delta_mdae=a["mdae"]-b["mdae"],
                                  **{m+"_gain_pct":100*(1-b[m]/a[m]) for m in METRICS if m!="bias"}))
    return summaries,contrasts


def aggregate(rows):
    """Wells equally within survey, surveys equally within date, then dates equally."""
    surveys=reduce_scores(rows,("survey","phase","day","flag","model"))
    dates=[]; phases=[]
    for name in ("main","include_flags"):
        eligible=[r for r in surveys if not r["flag"] or name=="include_flags"]
        date=reduce_scores(eligible,("phase","day","model"))
        phase=reduce_scores(date,("phase","model"))
        dates.extend(dict(series=name,**r) for r in date)
        phases.extend(dict(series=name,**r) for r in phase)
    taken={}
    groups=(("surveys",surveys,("survey","phase","day","flag")),
            ("dates",dates,("series","phase","day")),
            ("phases",phases,("series","phase")))
    for name,values,ident in groups:
        taken[name],taken["comparisons_"+name]=group_metrics(values,ident)
    # The following ranges omit one whole date at a time; no refitting.
    for row in taken["comparisons_phases"]:
        by=defaultdict(dict)
        for r in dates:
            if r["series"]==row["series"] and r["phase"]==row["phase"]:
                by[r["day"]][r["model"]]=r["mdae"]
        a,b=row["reference"],row["candidate"]
        omitted=[100*(1-fmean(v[b] for d,v in by.items() if d!=day)/
                      fmean(v[a] for d,v in by.items() if d!=day)) for day in by if len(by)>1]
        row.update(n_dates=len(by),dates_better=sum(v[b]<v[a] for v in by.values()),
                   dates_tied=sum(v[b]==v[a] for v in by.values()),
                   omit_date_min_pct=min(omitted) if omitted else "",
                   omit_date_max_pct=max(omitted) if omitted else "")
    _,taken["comparisons_folds"]=group_metrics(rows,("survey","phase","day","flag","fold"))
    need(len(surveys)==33*6 and len(phases)==2*4*6 and all(r["n_components"]==6 for r in surveys),
         "survey or phase count mismatch")
    return taken


def pilot_check(folds,tuning):
    """Check against the earlier scalar timing run if that optional archive exists."""
    pilot=OUT/"pilot"
    if not pilot.is_dir():
        return dict(available=False)
    original=cd.read(pilot/"fits.csv")
    old_tune=cd.read(pilot/"tuning.csv")
    now=[r for r in folds if r["survey"]=="t0716_1" and r["fold"]==1]
    opts=[r for r in tuning if r["survey"]=="t0716_1" and r["fold"]==1]
    need(len(now)==len(original)==6 and len(opts)==len(old_tune)==32,"pilot model order")
    errors=[]
    for a,b in zip(original,now,strict=True):
        need(NAME[a["model"]]==b["model"],"pilot model drift")
        errors.extend(abs(float(a[s])-b[s]) for s in ("mdae","mae","rmse","p90"))
    for a,b in zip(old_tune,opts,strict=True):
        need(a["model"]==b["model"] and a["lam"]==str(b["lam"]) and
             int(a["selected"])==b["selected"],"pilot choice drift")
        errors.append(abs(float(a["pooled_mdae"])-b["pooled_mdae"]))
    need(max(errors)<1.e-7,"pilot packed-training replay changed")
    return dict(available=True,max_abs_difference=max(errors),n_checks=len(errors))


def evaluate(p,jobs):
    fields=[]; fits=[]; tuning=[]; splits=[]
    targets={t.meta["survey"]:t for t in p.targets}
    for (survey,k),job in jobs.items():
        _,_,tr,te,inside,_,_=job
        d=verify_npz(job,materialize=True)
        t=targets[survey]
        header=dict(**t.meta,fold=k)
        # All 198 jobs are committed before any held-out y is opened for scoring.
        actual=t.y[te]
        support=dict(test_wells="-".join(str(i+1) for i in cd.PAIRS[k-1]),ntr=len(tr),nte=len(te),
                     n_inner=len(inside),tr_hash=cd.digest(tr),te_hash=cd.digest(te))
        for j,m in enumerate(MODELS):
            pred=d["predictions"][:,j]
            fields.append(dict(**header,model=NAME[m],n_train=len(tr),n=len(te),**score(actual,pred),
                               bias=float(np.median(pred-actual)),hit=float(np.mean((pred*actual)>0))))
            diagnostic={z:label(d[z][j].item()) if z=="lam" else d[z][j].item() for z in DIAG}
            fits.append(dict(**header,**support,model=NAME[m],**diagnostic))
        for j,(family,lam) in enumerate(OPTIONS):
            pick=d["lam"][MODELS.index(family)]==lam
            tuning.append(dict(**header,model=family,lam=label(lam),pooled_mdae=d["pooled"][j],
                               mean_group_mdae=d["group_mdae"][:,j].mean(),selected=int(pick),
                               on_grid_edge=int(lam in (GRID[0],GRID[-1])),reduced_limit=int(lam==np.inf)))
        for j,(group,it,iv) in enumerate(inside):
            splits.append(dict(**header,inner_id=group,n_fit=len(it),n_val=len(iv),n_shared=0,
                               fit_hash=cd.digest(it),val_hash=cd.digest(iv),
                               max_steps=d["inner_steps"][j].max(),
                               max_relgrad=d["inner_gradient"][j].max()))
    need(len(fields)==len(fits)==198*6 and len(tuning)==198*32 and
         sum(r["selected"] for r in tuning)==198*3,"fit completeness")
    return dict(folds=fields,fits=fits,tuning=tuning,inner_splits=splits,**aggregate(fields))


def run(name):
    start=time.perf_counter()
    out=(OUT/name).resolve()
    need(out.parent==OUT and not out.exists(),"specify fresh output under cape/")
    p,_,meta,sig,cache,jobs=plan()
    done=verified_index(meta,sig,cache,jobs)
    data=evaluate(p,jobs)
    replay=pilot_check(data["folds"],data["tuning"])
    pick=[r for r in data["tuning"] if r["selected"]]
    selected={m:dict(Counter(str(r["lam"]) for r in pick if r["model"]==m)) for m in TUNED}
    need(input_hashes()==meta["inputs"] and len(data["inner_splits"])==done["inner"],
         "input drift or incorrect inner count")
    need(sum(r["n"] for r in data["folds"] if r["model"]=="B")==sum(len(z[3]) for z in jobs.values()),
         "held-out row count")
    out.mkdir(parents=True)
    for stem,values in data.items():
        save_csv(out/(stem+".csv"),values)
    summary=dict(signature=sig,inputs=meta["inputs"],geometry=meta["geometry"],
                 code_sha256=sha(Path(__file__).read_bytes()),protocol=meta["protocol"],
                 selection=meta["aggregation"],pilot_replay=replay,selected=selected,
                 rows={k:len(v) for k,v in data.items()},outer=done["outer"],inner=done["inner"],
                 n_inner_fits=done["inner_fits"],n_heldout=sum(len(z[3]) for z in jobs.values()),
                 max_inner_gradient=max(r["max_relgrad"] for r in data["inner_splits"]),
                 max_outer_gradient=max(r["relative_gradient"] for r in data["fits"]),
                 inner_electrode_overlap=0,outer_well_overlap=0,
                 selected_grid_edges=sum(r["on_grid_edge"] for r in pick),
                 series="main = omit two flagged monitoring files, include_flags = retain them",
                 aggregation="equal folds per survey; equal surveys per day; equal days per phase",
                 output_sha256={p.name:sha(p.read_bytes()) for p in sorted(out.glob("*.csv"))},
                 score_seconds=time.perf_counter()-start,peak_mib=memory_mib())
    save_json(out/"checks.json",summary)
    print("PASS",summary["rows"],"lambda",selected,"pilot",replay,flush=True)
    for row in data["phases"]:
        if row["series"]=="main":
            print(row["phase"],row["model"],round(row["mdae"],6),
                  round(row["gain_background_pct"],3),flush=True)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out",default="full")
    run(cli.parse_args().out)
