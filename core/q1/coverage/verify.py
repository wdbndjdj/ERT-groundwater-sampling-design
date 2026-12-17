"""Stage 4: independent checks of all masks, all predictive risks and selected direct refits."""
from __future__ import annotations
from shared import (HERE,SOURCE,PLAN,WINDOWS,POPS,DRAWS,CANDIDATES,METRICS,POLICIES,SIZES,
                    Path,sys,np,load_np,js,artifacts,require,text_hash,file_hash,reads,
                    keyhash,batches,seed)
from run import SEAL,check_seal
from summarise import check_fits,TERMS
from freeze import geometry
from scipy.linalg import helmert,block_diag
import argparse

BATCH=dict(batches())


def maxerr(a,b):
    return float(np.max(np.abs(np.asarray(a)-np.asarray(b))))


def assert_rows(pop,k,g,d,row):
    ab=g["abmn"]
    eligible=g["eligible"][list(POPS).index(pop)]
    held=g["folds"]==k
    forbid=np.zeros(96,bool)
    forbid[ab[held].ravel()]=True
    tr,te=d["tr"],d["te"]
    require(np.array_equal(tr,np.where(eligible&~forbid[ab].any(1))[0]),"Purge")
    require(np.array_equal(te,np.where(eligible&held&g["far"])[0]),"Test")
    require(not np.intersect1d(ab[te],ab[tr]).size,"Electrode leakage")
    masks=np.unpackbits(d["keep"],axis=1,count=len(tr)).astype(bool)
    require(np.all(masks[0]) and np.array_equal(masks[1],g["far"][tr]),"Full/near")
    counts=masks.sum(1)
    require((counts[1:]==counts[1]).all() and np.array_equal(counts,d["rows"]),"Rows")
    for field,t in [("full_hash",tr),("near_removed_hash",tr[masks[1]]),("test_hash",te)]:
        require(row[field]==keyhash(g["keys"][t]),"Hash "+field)
    incidence=np.zeros((len(tr),96),np.float32)
    incidence[np.arange(len(tr))[:,None],ab[tr]]=1
    represented=masks.astype(np.float32)@incidence>0
    require(np.array_equal(represented.sum(1),d["n_active"]),"Active counts")
    require(np.array_equal(represented[:,g["near"]].sum(1),d["n_near_ids"]),"Near IDs")
    require(np.array_equal(masks[:,~masks[1]].sum(1),d["n_near_rows"]),"Near rows")
    require(np.sum(represented[0]&~represented[1]&~g["near"])==int(row["collateral"]),"Collateral")
    w=BATCH["electrode"]
    require(np.all(d["n_active"][w]==d["n_active"][1]),"Electrode mismatch")
    require(np.array_equal(represented[w][:,ab[tr]].all(-1),masks[w]),"Whole removal")
    require(len(set([x.tobytes() for x in d["keep"][w]]+[d["keep"][1].tobytes()]))==DRAWS+1,
            "Nonunique electrode masks")
    # Different sort and full 96-column incidence implementation from the generator.
    priority=seed(pop,k,1).random((DRAWS,len(tr)))
    keep=np.argsort(np.argsort(priority,axis=1),axis=1)<counts[1]
    require(np.array_equal(keep,masks[BATCH["uniform"]]),"Generic rows")
    strat=masks[BATCH["stratified"]]
    for h in np.unique(d["stratum"]):
        where=d["stratum"]==h
        rank=np.argsort(np.argsort(priority[:,where],axis=1),axis=1)
        require(np.array_equal(rank<masks[1,where].sum(),strat[:,where]),"Stratified rows")
    expected=seed(pop,k,3).permutation(np.argsort(d["candidate_rms"],kind="stable")[:DRAWS])
    require(len(d["candidate_rms"])==CANDIDATES and np.array_equal(d["selected_candidate"],expected),
            "Candidate ranking")
    x=g["covariates"][tr]
    means=masks.astype(float)@x/counts[:,None]
    delta=(means-means[1])/np.where(x.std(0)>0,x.std(0),1)
    delta[:,x.std(0)==0]=0
    require(maxerr(delta,d["imbalance"])<1e-11,"Imbalances")
    require(maxerr(np.sqrt((delta[w]**2).mean(1)),d["candidate_rms"][expected])<1e-11,"RMS")
    s=g["physical"][tr,2]
    require(maxerr(masks.astype(float)@(s*s)/(s@s),d["screen_energy"])<1e-11,"Energy")
    return masks


def refit(p,g,tr,te,obs,den):
    # Reversed electrode order gives a different orthonormal basis. Zero gains on unseen IDs.
    import ertstudy as es
    from wet_controls import huber
    act=np.unique(p.abmn[tr])[::-1]
    raw=np.zeros((len(p.keys),96))
    raw[np.arange(len(p.keys))[:,None],p.abmn]=.25
    E=raw[:,act]@helmert(len(act)).T
    require(not E[te].any(),"Nonzero test gains")
    O=es.nuisance(p,3)[0][:,1:6]
    O-=O[tr].mean(0)
    out=np.zeros((len(obs),2,2,len(te)))
    # Deliberately erase all responses outside training before invoking the solver.
    erased=np.full_like(obs,np.nan)
    erased[:,tr]=obs[:,tr]
    for j,size in enumerate((2,3)):
        X=np.column_stack((g["physical"][:,:size],O,E))
        P=block_diag(g["prior"][:size,:size],3*np.eye(5),1.2*np.eye(E.shape[1]))
        for h,scale in enumerate((1,len(tr)/den)):
            for e,y in enumerate(erased):
                beta,_=huber(X[tr],y[tr],scale*P)
                out[e,h,j]=X[te]@beta
    return out


def references(path,kind):
    out={}
    for r in reads(path):
        pop=("common" if r.get("population")=="intersection" else "endpoint"+r["epoch"][1:])
        key=(pop,int(r["epoch"][1:]),int(r["fold"]),r["pair_key"])
        require(key not in out,"Duplicate reference row")
        out[key]=[float(r[h]) for h in ("observed","base",kind)]
    return out


def derived(pred,observed):
    """Recalculate all quantities from sorted absolute errors instead of np.quantile."""
    a=abs(pred-observed[:,None,None,None,:])
    avg=a.mean(-1)
    a.sort(-1)
    n=a.shape[-1]
    idx=.9*(n-1);lo=int(idx);frac=idx-lo
    med=(a[...,(n-1)//2]+a[...,n//2])/2
    p90=(1-frac)*a[...,lo]+frac*a[...,min(lo+1,n-1)]
    return np.stack((med,avg,p90),axis=-1)


def crosscheck_summary(results,by_pop):
    errors=[]
    for t in ("risks","by_fold","omit_fold"):
        for r in reads(results/(t+".csv")):
            pop=r["population"]
            a=by_pop[pop][:,POPS[pop].index(int(r["epoch"][1:])),:,POLICIES.index(r["policy"]),
                           :,METRICS.index(r["metric"])]
            if t=="by_fold":a=a[[int(r["fold"])-1]]
            if t=="omit_fold":a=np.delete(a,int(r["omitted"])-1,axis=0)
            b,k=a[:,BATCH[r["method"]]].mean((0,1))
            errors.append(maxerr([b,k,b-k,100*(b-k)/b],[float(r[n]) for n in ("R_B","R_K","G","gain_pct")]))
    path_error=[]
    for t in ("path","omit_path"):
        for r in reads(results/(t+".csv")):
            pop=r["population"]
            a=by_pop[pop][:,POPS[pop].index(int(r["epoch"][1:])),:,:,:,METRICS.index(r["metric"])]
            if t=="omit_path":a=np.delete(a,int(r["omitted"])-1,axis=0)
            gains=a[...,0]-a[...,1]
            seq=[gains[:,BATCH[j],POLICIES.index(r["path"])].mean() for j in
                 ("full","uniform","stratified","electrode","near")]+[gains[:,1,0].mean()]
            path_error.append(maxerr(-np.diff(seq),[float(r[s]) for s in TERMS]))
            path_error.append(abs(float(r["loss"])-sum(float(r[s]) for s in TERMS)))
    require(max(errors)<1e-9 and max(path_error)<1e-10,"Summary mismatch")
    return dict(max_risk_or_pct_error=max(errors),max_term_or_path_error=max(path_error))


def verify(source,root,fits,results,baseline,nuisance,out):
    frozen=check_seal(root,source)
    fitted=check_fits(fits)
    meta=artifacts(results)
    require(meta["fit_seal"]==text_hash(fits/"manifest.json") and meta["frozen_seal"]==SEAL
            and meta["code"]==text_hash(HERE/"summarise.py"),"Summary seal")
    g=load_np(root/"geometry.npz")
    for name,z in geometry(source).items():
        require(np.array_equal(z,g[name],equal_nan=z.dtype.kind=="f"),"Geometry reproduction: "+name)
    import ertstudy as es
    p=es.load_pairs()
    y=load_np(fits/"labels.npz")
    ref=references(baseline,"well")
    old=references(nuisance,"screen")
    coverage={(r["population"],int(r["fold"])):r for r in reads(root/"coverage.csv")}
    stats=dict(max_rebuild_risk=0,max_witness_refit=0,max_baselines=0,max_nuisance=0,max_center=0,
               max_relative_grad=0,n_refits_including_duplicate_full=0,n_baselines=0,n_nuisance=0,
               n_fits=0,n_masks=0,n_control_electrode_masks=0)
    by_pop={}
    for j,(pop,epochs) in enumerate(POPS.items()):
        ok=g["eligible"][j]
        require(np.isnan(y[pop][:,~ok]).all(),"Extraneous labels")
        for i,e in enumerate(epochs):
            clean=100*(np.log(abs(p.r[e+1,ok]))-np.log(abs(p.r[e-1,ok]))).mean(1)
            require(maxerr(clean,y[pop][i,ok])<1e-11,"Rebuilt labels")
        arr=[];tests=[]
        for k in range(1,6):
            name=f"{pop}_{k}.npz"
            d=load_np(root/name);f=load_np(fits/name)
            masks=assert_rows(pop,k,g,d,coverage[pop,k])
            tr,te=d["tr"],d["te"];tests.extend(te)
            stats["n_masks"]+=len(masks)
            stats["n_control_electrode_masks"]+=DRAWS
            stats["n_fits"]+=len(epochs)*(len(masks)*2-1)*2
            stats["max_relative_grad"]=max(stats["max_relative_grad"],float(f["gradient"].max()))
            center=masks.astype(float)@g["order"][tr]/d["rows"][:,None]
            stats["max_center"]=max(stats["max_center"],maxerr(center,f["center"]))
            pred=np.empty(f["coef"].shape[:-1]+(len(te),))
            require(not f["coef"][:,:,:,0,2].any(),"B includes K")
            for i,c in enumerate(center):
                X=np.column_stack((g["physical"][te],g["order"][te]-c))
                pred[:,i]=f["coef"][:,i]@X.T
            risks=derived(pred,y[pop][:,te]);arr.append(risks)
            stats["max_rebuild_risk"]=max(stats["max_rebuild_risk"],maxerr(risks,f["risk"]))
            for i,e in enumerate(epochs):
                observed=np.column_stack((y[pop][i,te],pred[i,0,0].T))
                ids=[(pop,e,k,key) for key in g["keys"][te]]
                for dataset,label in ((ref,"baselines"),(old,"nuisance")):
                    if label=="nuisance" and pop=="common":continue
                    expected=np.array([dataset[key] for key in ids])
                    stats["n_"+label]+=len(ids)
                    stats["max_"+label]=max(stats["max_"+label],maxerr(observed,expected))
            for i in [0,1]+[BATCH[s].start+j for s in ("uniform","stratified","electrode") for j in (0,DRAWS-1)]:
                alt=refit(p,g,tr[masks[i]],te,y[pop],len(tr))
                stats["max_witness_refit"]=max(stats["max_witness_refit"],maxerr(pred[:,i],alt))
                stats["n_refits_including_duplicate_full"]+=len(epochs)*4
        require(np.array_equal(sorted(tests),np.flatnonzero(ok&g["far"])),"Test union")
        by_pop[pop]=np.stack(arr)
    require(stats["n_fits"]==fitted["n_fits"] and stats["n_baselines"]==5424 and
            stats["n_nuisance"]==1287 and stats["max_relative_grad"]<1e-8,"Counts/convergence")
    for name in ("max_rebuild_risk","max_witness_refit","max_baselines","max_nuisance","max_center"):
        require(stats[name]<1e-7,name+" exceeded: "+str(stats[name]))
    checks=crosscheck_summary(results,by_pop)
    digest=js(out,dict(plan=PLAN,frozen_seal=SEAL,fit_seal=text_hash(fits/"manifest.json"),
            result_seal=text_hash(results/"manifest.json"),verification_code=text_hash(HERE/"verify.py"),
            validation_sources={"baselines":file_hash(baseline),"nuisance":file_hash(nuisance)},
            n_source_hashes=len(frozen["inputs"]),no_shared_test_electrode=True,
            all_heldout_excluded_before_restriction=True,exact_sizes_and_active_matches=True,
            regenerated_geometry=True,**stats,**checks))
    print(stats,checks)
    print("Validation SHA256:",digest)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,default=SOURCE)
    p.add_argument("--frozen",type=Path,default=HERE/"frozen")
    p.add_argument("--fits",type=Path,default=HERE/"fits")
    p.add_argument("--results",type=Path,default=HERE/"results")
    p.add_argument("--baselines",type=Path,default=HERE.parent/"baselines/full/predictions.csv")
    p.add_argument("--nuisance",type=Path,default=SOURCE/"nuisance/heldout.csv")
    p.add_argument("--out",type=Path,default=HERE/"validation.json")
    a=p.parse_args()
    verify(*(x.resolve() for x in (a.source,a.frozen,a.fits,a.results,a.baselines,a.nuisance,a.out)))
