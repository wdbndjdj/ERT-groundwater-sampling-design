"""Cape Cod: fixed-support pooled inner selection, first authorised timing case only."""
from nested import (HERE,np,sys,time,csv,save_json,save_csv,sha,need,memory_mib,score,label)
sys.path.insert(0,str(HERE.parent/"cape"))
import cape_data as cd
from smooth_transfer import SmoothComparison

MODELS=("base","well","smooth","background","informed","matched")
TUNED=("smooth","background","informed")


def load_cape():
    p=cd.load()
    _,S,H,U,G,geom=cd.design(p)
    need(np.array_equal(geom,p.screen) and S.shape==(3144,289),"geometry mismatch")
    return p,S,H,np.column_stack((U,G[:,-1]))


def case(data,t,k):
    tic=time.perf_counter()
    p,S,H,U3=data
    tr,te,inside=cd.split(p,k,t.fixed)
    a=SmoothComparison(S,H,U3,p.q,eligible=t.fixed,order=p.order,n_electrodes=96)
    outcome=t.y[tr]
    r=a.fit_partition(tr,te,[(it,iv) for _,it,iv in inside],outcome,aggregation="pooled")
    meta=dict(**t.meta,population="fixed",fold=k,
              test_wells="-".join(str(i+1) for i in cd.PAIRS[k-1]),ntr=len(tr),nte=len(te),
              inner_groups=len(inside),tr_hash=cd.digest(tr),te_hash=cd.digest(te))
    actual=t.y[te]
    fits=[dict(**meta,model=m,**{s:label(v) for s,v in r["diagnostics"][m].items()},
               **score(actual,r["predictions"][m])) for m in MODELS]
    opts=[dict(**meta,model=m,lam=label(l),pooled_mdae=z,selected=int(r["selected"][m]==l))
          for m in TUNED for l,z in r["tuning"][m].items()]
    diag=dict(**meta,seconds=time.perf_counter()-tic,peak_mib=memory_mib(),
              inner_fits=len(r["inner"]),max_steps=max(z["iterations"] for z in r["inner"]+fits),
              max_gradient=max(z["relative_gradient"] for z in r["inner"]+fits))
    need(diag["inner_fits"]==len(inside)*32 and diag["max_gradient"]<1e-8,"unverified fits")
    return fits,opts,diag


def pilot():
    out=HERE/"cape"/"pilot"
    need(not out.exists(),"archived pilot exists")
    data=load_cape()
    t,=[z for z in data[0].targets if z.meta["survey"]=="t0716_1"]
    fits,opts,diag=case(data,t,1)
    diag["code_sha256"]={name:sha((HERE/name).read_bytes())
                         for name in ("cape_pilot.py","smooth_transfer.py")}
    out.mkdir(parents=True)
    save_csv(out/"fits.csv",fits)
    save_csv(out/"tuning.csv",opts)
    save_json(out/"checks.json",diag)
    print("PASS",diag,[(r["model"],r["lam"],r["mdae"]) for r in fits],flush=True)


if __name__=="__main__":
    pilot()
