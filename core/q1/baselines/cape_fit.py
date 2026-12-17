"""Worker-isolated, resumable Cape Cod fixed-support pooled fits. No outer scoring.

Workers receive predictors, precomputed splits and packed outer-training y only.
No response, measured voltage or measured resistance is written to the cache.
The seedless pilot is repeated to retain the full validation-prediction path.
"""
from __future__ import annotations
from nested import (HERE,np,sys,time,os,hashlib,sha,need,memory_mib,save_json,
                    json,scipy,Path)
from cape_pilot import cd,load_cape,MODELS,TUNED
from smooth_transfer import SmoothComparison,Protocol
from concurrent.futures import ProcessPoolExecutor,as_completed
from dataclasses import asdict
import argparse

OUT=HERE/"cape"
ROOT=HERE.parent
SOURCE=("cape/cape_data.py","cape/operator_cape.py","cape/operators/primary.npz",
        "cape/eligibility/splits.csv","physics/buried.py","physics/spectral.py",
        "challenge/common.py","protocols/02_cape.md",
        "external_na/derived/electrodes.csv","external_na/derived/geometry.csv",
        "external_na/derived/resistance.csv","external_na/derived/surveys.csv",
        "baselines/smooth_transfer.py","baselines/nested.py","baselines/cape_pilot.py",
        "baselines/cape_fit.py","../ert_stage2/ertstudy.py","../ert_stage2/dc3d.py",
        "../ert_stage2/wet_controls.py")
OPTIONS=tuple((m,l) for m in TUNED for l in Protocol().grid+(() if m=="smooth" else (np.inf,)))
DIAG=("lam","n_physical","relative_gradient","iterations","linear_tail")


def digest_json(obj):
    return sha(json.dumps(obj,sort_keys=True,allow_nan=False,separators=(",",":")).encode())


def digest_arrays(*items):
    h=hashlib.sha256()
    for value in items:
        a=np.ascontiguousarray(value)
        h.update(f"{a.dtype.str}:{a.shape}:".encode())
        h.update(a.tobytes())
    return h.hexdigest()


def input_hashes():
    return {f:sha((ROOT/f).read_bytes()) for f in SOURCE}


def plan():
    before=input_hashes()
    p,S,H,U=load_cape()
    geometry=(S,H,U,p.q,p.order)
    meta=dict(inputs=before,geometry=digest_arrays(*geometry),protocol=asdict(Protocol()),
              python=sys.version,numpy=np.__version__,scipy=scipy.__version__,
              population="fixed",aggregation="pooled",models=MODELS)
    root_hash=digest_json(meta)
    cache=OUT/"cache"/root_hash[:16]
    refs={(r["survey"],int(r["fold"])):r for r in cd.read(ROOT/"cape/eligibility/splits.csv")
          if r["population"]=="fixed"}
    jobs={}
    for t in p.targets:
        covered=np.zeros(len(t.fixed),int)
        for k in range(1,7):
            tr,te,inner=cd.split(p,k,t.fixed)
            key=(t.meta["survey"],k)
            row=refs[key]
            need(row["tr_hash"]==cd.digest(tr) and row["te_hash"]==cd.digest(te) and
                 int(row["inner_groups"])==len(inner),"precomputed key mismatch")
            need(not np.intersect1d(p.wq[tr],p.wq[te]).size,"overlapping boreholes")
            covered[te]+=1
            inner_digest=digest_json([(j,digest_arrays(it,iv)) for j,it,iv in inner])
            arrays=digest_arrays(t.fixed,tr,te,t.y[tr])
            sig=digest_json([root_hash,key,t.meta,inner_digest,arrays])
            path=cache/(key[0]+f"_f{k}.npz")
            jobs[key]=(path,sig,tr,te,inner,t.fixed,t.y[tr])
        need(np.array_equal(covered,(t.fixed&p.cross).astype(int)),"cross-well coverage")
    need(len(jobs)==len(refs)==198 and before==input_hashes(),"data changed or missing folds")
    return p,geometry,meta,root_hash,cache,jobs


class Recorder(SmoothComparison):
    """Record inner predictions for auditing the pooled median independently of tuning."""
    def record(self,tr):
        self.lookup=np.full(len(self.S),-1,int)
        self.lookup[tr]=np.arange(len(tr))
        self.path=np.full((len(tr),len(OPTIONS)),np.nan)

    def _fit(self,train,test,y,nuisance,family,lam):
        pred,v,d=super()._fit(train,test,y,nuisance,family,lam)
        idx=self.lookup[test]
        if (idx>=0).all():
            j=OPTIONS.index((family,lam))
            need(np.isnan(self.path[idx,j]).all(),"repeated validation prediction")
            self.path[idx,j]=pred
        else:
            need((idx<0).all(),"mixed validation and test")
        return pred,v,d


def start(geometry,expected):
    global GEO
    need(digest_arrays(*geometry)==expected,"worker geometry changed")
    GEO=geometry


def verify_npz(job,materialize=False):
    path,sig,tr,te,inner,_,y=job
    with np.load(path,allow_pickle=False) as arc:
        d={k:arc[k] for k in arc.files}
    need(str(d["signature"])==sig,"cache signature mismatch: "+path.name)
    digest=d.pop("array_digest")
    need(str(digest)==digest_arrays(*[d[k] for k in sorted(d)]),"cache data digest")
    need(np.array_equal(d["tr"],tr) and np.array_equal(d["te"],te) and
         np.array_equal(d["inner_id"],[j for j,_,_ in inner]),"wrong support")
    need(np.array_equal(d["models"],MODELS) and np.array_equal(d["family"],[m for m,l in OPTIONS])
         and np.array_equal(d["grid"],[l for m,l in OPTIONS]),"wrong model or option order")
    need(d["predictions"].shape==(len(te),6) and d["physical"].shape==(6,289)
         and d["validation"].shape==(len(tr),32) and d["inner_gradient"].shape==(len(inner),32),
         "incomplete prediction matrix")
    need(all(np.isfinite(d[k]).all() for k in ("predictions","physical","validation","pooled",
             "inner_gradient","relative_gradient","group_mdae")),"non-finite cache value")
    errors=abs(d["validation"]-y[:,None])
    pooled=np.median(errors,axis=0)
    need(np.array_equal(d["pooled"],pooled),"pooled inner score mismatch")
    loc=np.full(len(job[5]),-1,int)
    loc[tr]=np.arange(len(tr))
    group=np.array([np.median(errors[loc[v]],axis=0) for _,_,v in inner])
    need(np.array_equal(d["group_mdae"],group),"inner group score mismatch")
    chosen={}
    for m in TUNED:
        ix=d["family"]==m
        val=pooled[ix]
        chosen[m]=max(d["grid"][ix][val<=val.min()+Protocol().tie])
    need(np.array_equal(d["lam"],[np.inf,np.inf,*chosen.values(),chosen["background"]]),
         "wrong lambda")
    need(max(d["relative_gradient"].max(),d["inner_gradient"].max())<1.e-8,"excess gradient")
    if materialize:
        return d
    return dict(file=path.name,sha256=sha(path.read_bytes()),signature=sig,
                seconds=float(d["seconds"]),peak_mib=float(d["peak_mib"]))


def execute(job):
    path,sig,tr,te,inner,valid,y=job
    if path.exists():
        return "cache",verify_npz(job)
    tic=time.perf_counter()
    S,H,U,q,order=GEO
    a=Recorder(S,H,U,q,eligible=valid,order=order,n_electrodes=96)
    a.record(tr)
    r=a.fit_partition(tr,te,[(it,iv) for _,it,iv in inner],y,aggregation="pooled")
    need(np.isfinite(a.path).all(),"missing validation rows")
    d=dict(signature=np.array(sig),models=np.array(MODELS),tr=tr,te=te,
           inner_id=np.array([j for j,_,_ in inner]),
           predictions=np.column_stack([r["predictions"][m] for m in MODELS]),
           physical=np.array([r["physical"][m] for m in MODELS]),
           validation=a.path,family=np.array([m for m,l in OPTIONS]),
           grid=np.array([l for m,l in OPTIONS]),pooled=np.array([r["tuning"][m][l] for m,l in OPTIONS]))
    for col in DIAG:
        d[col]=np.array([r["diagnostics"][m][col] for m in MODELS])
    for field,col in (("group_mdae","mdae"),("inner_steps","iterations"),
                      ("inner_gradient","relative_gradient"),("inner_tail","linear_tail")):
        d[field]=np.array([r0[col] for r0 in r["inner"]]).reshape(len(inner),32)
    d.update(seconds=np.array(time.perf_counter()-tic),peak_mib=np.array(memory_mib()))
    d["array_digest"]=np.array(digest_arrays(*[d[k] for k in sorted(d)]))
    tmp=path.with_suffix(f".{os.getpid()}.part")
    with tmp.open("wb") as stream:
        np.savez_compressed(stream,**d)
    verify_npz((tmp,*job[1:]))
    need(not path.exists(),"concurrent write: "+path.name)
    tmp.rename(path)
    return "fit",verify_npz(job)


def run(workers):
    need(1<=workers<=3,"maximum three single-thread workers")
    tic=time.perf_counter()
    _,geometry,meta,sig,cache,jobs=plan()
    cache.mkdir(parents=True,exist_ok=True)
    manifest=cache/"inputs.json"
    if manifest.exists():
        need(digest_json(json.loads(manifest.read_text(encoding="utf-8")))==sig,"cache input mismatch")
    else:
        save_json(manifest,meta)
    total=sum(len(j[4]) for j in jobs.values())
    print("Prepared",len(jobs),"outer /",total,"inner /",32*total,"inner fits",cache,flush=True)
    done={}; existing=0
    with ProcessPoolExecutor(max_workers=workers,initializer=start,initargs=(geometry,meta["geometry"])) as pool:
        futures={pool.submit(execute,job):key for key,job in jobs.items()}
        try:
            for f in as_completed(futures):
                kind,record=f.result()
                done[record["file"]]=record
                existing+=int(kind=="cache")
                print(len(done),"/",len(jobs),kind,record["file"],round(record["seconds"],2),
                      "elapsed",round(time.perf_counter()-tic,1),flush=True)
        except BaseException:
            for f in futures:
                f.cancel()
            raise
    peak=memory_mib()+workers*max(r["peak_mib"] for r in done.values())
    need(input_hashes()==meta["inputs"] and len(done)==198 and peak<3072,"inputs or budget changed")
    summary=dict(signature=sig,outer=len(done),inner=total,inner_fits=32*total,
                 files=[done[k] for k in sorted(done)])
    final=cache/"complete.json"
    if final.exists():
        need(json.loads(final.read_text(encoding="utf-8"))==summary,"cache index changed")
    else:
        save_json(final,summary)
        save_json(cache/"timing.json",dict(workers=workers,prior_folds=existing,
                  seconds=time.perf_counter()-tic,conservative_peak_mib=peak))
    print("PASS",sig,"cache hits",existing,"peak MiB",peak,flush=True)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--workers",type=int,default=3)
    run(cli.parse_args().workers)
