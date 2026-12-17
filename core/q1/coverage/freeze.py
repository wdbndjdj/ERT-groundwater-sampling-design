"""Stage 1. Freeze geometry-only deletion choices. Includes QC, never scores an outcome."""
from __future__ import annotations
from shared import (HERE,SOURCE,PLAN,WINDOWS,POPS,DRAWS,CANDIDATES,MAX_TRIES,NAMES,seed,
                    np,Path,sys,json,require,file_hash,text_hash,keyhash,validate_plan,
                    save,js,dump,batches)
import argparse
from time import perf_counter

INPUTS=("ertstudy.py","dc3d.py","wet_controls.py","run_field.py","configs/study.json",
        "configs/specificity.json","configs/inversion.json","configs/nuisance.json",
        "data/derived/observations.csv","data/derived/electrodes.csv",
        "identifiability/basis.csv","split_audit/pair_folds.csv")


def geometry(source):
    sys.path.insert(0,str(source.resolve()))
    import ertstudy as es
    from wet_controls import RIDGE,DELTA,modes
    require(es.HERE==source.resolve(),"Wrong study")
    require(DELTA==1.5 and RIDGE==1/64,"Physical settings")
    p=es.load_pairs()
    l=es.linear(p)
    U=modes()[:,:3]
    phy=l.S@U
    penalty=RIDGE*U.T@es.H@U
    require(tuple(es.CFG["bracketed"])==WINDOWS and len(p.keys)==2347,"Unexpected study")
    require(np.array_equal(p.rid[1:],np.broadcast_to(p.rid[1],p.rid[1:].shape)),"Acquisition order drift")
    x=(p.rid[1,:,0]-1285)/1285
    z=(p.rid[1,:,1]-3872)/1302
    order=np.column_stack((x,z,x*x,z*z,x*z))
    conf=json.loads((source/"configs/specificity.json").read_bytes())
    require(conf["center"]==[10.43754,10.74988,1.75],"Unexpected well")
    near=np.linalg.norm(p.xy-np.asarray(conf["center"][:2]),axis=1)<=2.
    require(int(near.sum())==21,"Well neighbourhood")
    endpoint={e:l.ok&p.ok[e-1]&p.ok[e+1] for e in WINDOWS}
    eligible=np.stack([np.logical_and.reduce(list(endpoint.values())),endpoint[3],endpoint[9]])
    far=~near[p.abmn].any(axis=1)
    require(eligible.sum(1).tolist()==[1810,1932,1947] and (eligible&far).sum(1).tolist()==[591,638,649],
            "Coverage or QC counts changed")
    coords=p.xy[p.abmn]
    a,b,m,n=coords.transpose(1,0,2)
    dist=lambda u:np.linalg.norm(u,axis=1)
    d1,d2=dist(a-b),dist(m-n)
    span=np.maximum.reduce([dist(coords[:,i]-coords[:,j]) for i in range(4) for j in range(i)])
    covars=np.column_stack((order,np.log(np.minimum(d1,d2)),np.log(np.maximum(d1,d2)),
                            np.log1p(.5*dist(a+b-m-n)),np.log(span),
                            np.log(np.maximum(p.cancel,np.finfo(float).tiny))))
    require(covars.shape==(2347,len(NAMES)) and np.isfinite(covars).all(),"Bad geometry covariates")
    return dict(eligible=eligible,abmn=p.abmn,keys=p.keys,folds=p.folds["strict_fold"],near=near,
                far=far,order=order,physical=phy,prior=penalty,covariates=covars,xy=p.xy)


def row_samples(pop,k,features,reference):
    n=len(reference)
    keep=int(reference.sum())
    random=seed(pop,k,1).random((DRAWS,n))
    def smallest(priority,number):
        m=np.zeros(priority.shape,dtype=bool)
        if number>0:
            j=np.argpartition(priority,number-1,axis=1)[:,:number]
            m[np.arange(len(m))[:,None],j]=True
        return m
    generic=smallest(random,keep)
    code=np.zeros(n,dtype=int)
    for i in (0,1,8):
        v=features[:,i];q=np.quantile(v,[.25,.5,.75])
        code=4*code+np.searchsorted(q,v,side="right")
    strat=np.zeros_like(generic)
    movable,free,always=0,0,0
    for h in np.unique(code):
        loc=np.flatnonzero(code==h)
        r=int(reference[loc].sum())
        strat[:,loc]=smallest(random[:,loc],r)
        if 0<r<len(loc):
            movable+=len(loc);free+=r
        if r==len(loc):always+=r
        require((strat[:,loc].sum(1)==r).all(),"Incorrect stratum size")
    require((generic.sum(1)==keep).all() and free+always==keep,"Row matching")
    return generic,strat,code,dict(strata=int(len(np.unique(code))),movable_rows=movable,
                                   movable_retained=free,fixed_retained=always)


def rms(keep,f):
    dif=keep.astype(float)@f/keep.sum(1)[:,None]
    return np.sqrt(np.mean(dif**2,axis=1))


def whole_samples(pop,k,inc,ref,f):
    """Match via incidence bitsets; no approximate fallback or duplicated controls."""
    n,na=inc.shape
    target=int(ref.sum())
    nactive=int(inc[ref].any(0).sum())
    losses=na-nactive
    packed=np.packbits(inc.T,axis=1)
    gen=seed(pop,k,2)
    count=np.unpackbits(np.arange(256,dtype="uint8")[:,None],axis=1).sum(1).astype("uint8")
    got=[]; seen={np.packbits(ref).tobytes()}
    tried=0;exact=0;extra=0;repeat=0
    defins=inc.astype(np.float32)
    while len(got)<CANDIDATES and tried<MAX_TRIES:
        batch=min(MAX_TRIES-tried,4096)
        ids=np.argpartition(gen.random((batch,na)),losses-1,axis=1)[:,:losses]
        # Blocking by electrode avoids allocating a large 3-D choice tensor.
        removed=packed[ids[:,0]].copy()
        for j in range(1,losses):removed|=packed[ids[:,j]]
        hits=np.flatnonzero(count[removed].sum(axis=1)==n-target)
        possible=~np.unpackbits(removed[hits],axis=1,count=n).astype(bool)
        act=(possible.astype(np.float32)@defins>0).sum(1)
        finished=False
        for offset,row,active in zip(hits,possible,act):
            exact+=1
            if active!=nactive:
                extra+=1;continue
            b=np.packbits(row).tobytes()
            if b in seen:
                repeat+=1;continue
            seen.add(b);got.append(row.copy())
            if len(got)==CANDIDATES:
                tried+=int(offset)+1
                finished=True;break
        if not finished:tried+=batch
    require(len(got)==CANDIDATES,
            f"{pop} fold {k}: {len(got)} feasible unique masks at cap; no scoring, no fallback")
    pool=np.stack(got)
    balance=rms(pool,f)
    chosen=np.argsort(balance,kind="stable")[:DRAWS]
    chosen=seed(pop,k,3).permutation(chosen)
    out=pool[chosen]
    require(np.all(out.sum(axis=1)==target),"Control row count")
    alive=out.astype(np.float32)@defins>0
    require(np.all(alive.sum(1)==nactive),"Control electrode count")
    # Every dropped key is explained by a whole omitted electrode.
    rebuilt=(~alive).astype(np.float32)@defins.T==0
    require(np.array_equal(rebuilt,out),"Partial electrode omission")
    info=dict(proposals=tried,exact_count_hits=exact,extra_inactive=extra,duplicate_or_target=repeat,
              unique_candidates=len(got),retained_controls=len(out),
              pool_rms_median=float(np.median(balance)),selected_rms_max=float(balance[chosen].max()),
              selected_rms_median=float(np.median(balance[chosen])))
    return out,chosen,balance,info


def fold(obj,pop,k,root):
    ab=obj["abmn"]
    ok=obj["eligible"][list(POPS).index(pop)]
    held=np.unique(ab[obj["folds"]==k])
    tr=np.flatnonzero(ok & ~np.isin(ab,held).any(axis=1))
    te=np.flatnonzero(ok & (obj["folds"]==k) & obj["far"])
    require(not np.intersect1d(ab[tr],held).size and len(te)>0,"Leakage or no far test")
    local=obj["far"][tr]
    active=np.unique(ab[tr])
    inc=np.zeros((len(tr),len(active)),bool)
    inc[np.arange(len(tr))[:,None],np.searchsorted(active,ab[tr])]=True
    near=obj["near"][active]
    require(np.array_equal(local,~inc[:,near].any(1)),"Near electrode incidence")
    feat=obj["covariates"][tr]
    sd=feat.std(axis=0)
    sf=(feat-feat[local].mean(0))/np.where(sd>0,sd,1.)
    sf[:,sd==0]=0
    uni,st,code,strata=row_samples(pop,k,feat,local)
    wh,chosen,quality,proposals=whole_samples(pop,k,inc,local,sf)
    keep=np.vstack((np.ones_like(local),local,uni,st,wh))
    require(np.all(keep[1:].sum(1)==local.sum()),"Not equal sample sizes")
    count=keep.sum(1)
    alive=keep.astype(np.float32)@inc.astype(np.float32)>0
    nactive=alive.sum(1)
    nnear=alive[:,near].sum(1)
    nr=keep[:,~local].sum(1)
    delta=keep.astype(float)@sf/count[:,None]
    occ=np.sqrt((delta**2).mean(axis=1))
    sign2=obj["physical"][tr,2]**2
    energy=keep.astype(float)@sign2/sign2.sum()
    meta=dict(population=pop,fold=k,n_full=len(tr),n_kept=int(local.sum()),n_removed=int((~local).sum()),
              n_far_test=len(te),n_active=len(active),n_active_far=int(nactive[1]),
              targeted_electrodes=int(near.sum()),collateral=int(len(active)-nactive[1]-near.sum()),
              far_screen_energy=float(energy[1]),full_hash=keyhash(obj["keys"][tr]),
              near_removed_hash=keyhash(obj["keys"][tr[local]]),test_hash=keyhash(obj["keys"][te]),
              **strata,**proposals)
    balance=[]
    for method,sel in batches():
        x=delta[sel]
        balance.append(dict(population=pop,fold=k,method=method,draws=len(x),
                            retained=int(count[sel.start]),active_mean=float(nactive[sel].mean()),
                            active_min=int(nactive[sel].min()),active_max=int(nactive[sel].max()),
                            retained_near_ids_mean=float(nnear[sel].mean()),
                            retained_near_rows_mean=float(nr[sel].mean()),
                            retained_near_rows_min=int(nr[sel].min()),screen_energy_mean=float(energy[sel].mean()),
                            screen_energy_min=float(energy[sel].min()),screen_energy_max=float(energy[sel].max()),
                            rms_mean=float(occ[sel].mean()),rms_max=float(occ[sel].max()),
                            abs_imbalance_max=float(np.max(np.abs(x))),
                            **{f"mean_smd_{name}":float(x[:,i].mean()) for i,name in enumerate(NAMES)}))
    path=root/f"{pop}_{k}.npz"
    digest=save(path,tr=tr,te=te,active=active,keep=np.packbits(keep,axis=1),rows=count,
                n_active=nactive,n_near_ids=nnear,n_near_rows=nr,screen_energy=energy,imbalance=delta,
                selected_candidate=chosen,candidate_rms=quality,stratum=code,full_sd=sd)
    return path.name,digest,meta,balance


def freeze(source,out):
    timer=perf_counter()
    validate_plan()
    out.mkdir(parents=True,exist_ok=False)
    inputs={f:file_hash(source/f) for f in INPUTS}
    obj=geometry(source)
    hashes={"geometry.npz":save(out/"geometry.npz",**obj)}
    info=[];details=[]
    for pop in POPS:
        for k in range(1,6):
            filename,h,row,bal=fold(obj,pop,k,out)
            hashes[filename]=h
            info.append(row);details.extend(bal)
            print(pop,k,"proposals",row["proposals"],"max selected RMS",round(row["selected_rms_max"],3),
                  "elapsed",round(perf_counter()-timer,2),flush=True)
    hashes["coverage.csv"]=dump(out/"coverage.csv",info)
    hashes["balance.csv"]=dump(out/"balance.csv",details)
    seal=js(out/"manifest.json",dict(plan=PLAN,files=hashes,inputs=inputs,numpy=np.__version__,
            code={k:text_hash(HERE/k) for k in ("shared.py","freeze.py")},feature_names=NAMES,
            no_scores_opened=True,n_draws=DRAWS,n_candidates=CANDIDATES,batches={m:[v.start,v.stop] for m,v in batches()}))
    print("Design + geometry + masks manifest SHA256:",seal)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,default=SOURCE)
    p.add_argument("--out",type=Path,default=HERE/"frozen")
    args=p.parse_args()
    freeze(args.source.resolve(),args.out)
