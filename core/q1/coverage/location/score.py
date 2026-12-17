"""Stage 3: open held-out labels only after all candidate decisions have been archived."""
from __future__ import annotations
from control import *
from fit_search import INPUT_SEAL
import argparse

COLUMNS=("gain","local","premium","availability","remaining")


def terms(r):
    b,k,f,u=[float(t) for t in r]
    v=np.array([b-k,b-f,f-k,f-u,u-k])
    require(max(abs(v[0]-v[1]-v[2]),abs(v[2]-v[3]-v[4]))<1e-11,"Gain identities")
    return v


def condition(r,meta):
    b=r[0,0]
    for s,status in enumerate(STATUS):
        d=terms(r[s])
        yield dict(**meta,status=status,R_B=r[s,0],R_K=r[s,1],R_F=r[s,2],R_Fplus=r[s,3],
                   known_pct_own_B=100*d[0]/r[s,0],
                   **{k:z for k,z in zip(COLUMNS,d)},**{k+"_pct_full_B":100*z/b for k,z in zip(COLUMNS,d)})


def contrast(r,meta):
    b=r[0,0]
    for s,policy in enumerate(POLICIES,1):
        t=terms(r[0]);n=terms(r[s])
        d=t-n
        require(abs(d[0]-d[1]-d[2])<1e-11 and abs(d[2]-d[3]-d[4])<1e-11,"Contrast identity")
        yield dict(**meta,policy=policy,full_R_B=b,
            **{m+"_full_minus_near":x for m,x in zip(MODELS,r[0]-r[s])},
            **{k+"_T":v for k,v in zip(COLUMNS,t)},**{k+"_N":v for k,v in zip(COLUMNS,n)},
            **{"delta_"+k:v for k,v in zip(COLUMNS,d)},
            **{"delta_"+k+"_pct_full_B":100*z/b for k,z in zip(COLUMNS,d)})


def choices(F,D,pop,epoch,k):
    swap=int(D["swap"])
    for s,status in enumerate(STATUS):
        indices,a=decide(F["loss"][s],swap)
        require(np.array_equal(F["selected"][s],indices) and np.array_equal(F["details"][s],a),"Grid selection")
        mean=F["loss"][s].mean(0)
        ix,aug=indices[2:]
        v=D["centres"][ix]
        plus=D["centres"][aug]
        d=D["centres"][KNOWN]
        yield dict(population=pop,epoch=epoch,fold=k,status=status,
               F_index=ix,F_x=v[0],F_y=v[1],F_depth=v[2],F_distance_xy=np.linalg.norm(v[:2]-d[:2]),
               Fplus_index=aug,Fplus_x=plus[0],Fplus_y=plus[1],Fplus_depth=plus[2],
               Fplus_distance_xy=np.linalg.norm(plus[:2]-d[:2]),
               F_at_replaced=int(ix==swap),Fplus_at_K=int(aug==KNOWN),changed=int(ix!=aug),
               F_inner=a[0,2],Fplus_inner=a[1,2],K_inner=mean[KNOWN],B_inner=mean[BASE],
               grid_replaced_inner=mean[swap],F_gap=a[0,3]-a[0,2],Fplus_gap=a[1,3]-a[1,2],
               F_within_1e10=int(a[0,4]),Fplus_within_1e10=int(a[1,4]))


def calculate(parent,inputs,fits,prior,out):
    require(text_hash(inputs/"manifest.json")==INPUT_SEAL,"Wrong geometry")
    check_folder(inputs)
    h=check_folder(fits)
    require(h["inputs"]==INPUT_SEAL and h["states"]==list(STATUS) and h["models"]==list(MODELS),"Fit mismatch")
    require(text_hash(parent/"manifest.json")==SEAL,"Parent masks")
    artifacts(parent)
    parent_meta=artifacts(prior)
    require(parent_meta["frozen_seal"]==SEAL,"Parent results")
    y=load_np(prior/"labels.npz")
    g=load_np(parent/"geometry.npz")
    D=load_np(inputs/"bank.npz")
    out.mkdir(parents=True,exist_ok=False)
    tables={k:[] for k in ("risks","contrasts","by_fold","by_fold_contrasts","omit_fold","choices","switches")}
    maxdiff=0.;points=0
    for pop,epochs in POPS.items():
        for ie,e in enumerate(epochs):
            epoch=f"t{e:02d}"
            fold=[]
            for k in range(1,6):
                d=load_np(inputs/f"{pop}_{k}.npz")
                te=d["outer_V"]
                F=load_np(fits/dataset_name(pop,e,k))
                rows=list(choices(F,D,pop,epoch,k))
                tables["choices"].extend(rows)
                pred=F["predictions"]
                old=load_np(prior/f"{pop}_{k}.npz")
                for s,(mask,pol) in enumerate([(0,0),(1,0),(1,1)]):
                    X=np.column_stack((g["physical"][te],g["order"][te]-old["center"][mask]))
                    expected=old["coef"][ie,mask,pol]@X.T
                    maxdiff=max(maxdiff,float(np.max(abs(pred[s,:2]-expected))))
                    points+=expected.size
                a=np.abs(pred-y[pop][ie,te])
                fold.append(np.stack((np.median(a,axis=-1),a.mean(-1),np.quantile(a,.9,axis=-1)),axis=-1))
            full=np.stack(fold)
            require(full.shape==(5,3,4,3) and np.isfinite(full).all(),"Risk shape or values")
            for s,status in enumerate(STATUS):
                z=[r for r in tables["choices"] if (r["population"],r["epoch"],r["status"])==(pop,epoch,status)]
                require(len(z)==5,"Missing fold")
                tables["switches"].append(dict(population=pop,epoch=epoch,status=status,
                   F_at_replaced=sum(r["F_at_replaced"] for r in z),Fplus_at_K=sum(r["Fplus_at_K"] for r in z),
                   changed=sum(r["changed"] for r in z),mean_F_xy_distance=np.mean([r["F_distance_xy"] for r in z]),
                   min_F_gap=min(r["F_gap"] for r in z),min_Fplus_gap=min(r["Fplus_gap"] for r in z)))
            for m,name in enumerate(METRICS):
                meta=dict(population=pop,epoch=epoch,metric=name)
                w=full[:,:,:,m]
                pooled=w.mean(0)
                tables["risks"].extend(condition(pooled,meta))
                tables["contrasts"].extend(contrast(pooled,meta))
                for k in range(5):
                    tables["by_fold"].extend(condition(w[k],dict(**meta,fold=k+1)))
                    tables["by_fold_contrasts"].extend(contrast(w[k],dict(**meta,fold=k+1)))
                    tables["omit_fold"].extend(contrast(np.delete(w,k,axis=0).mean(0),dict(**meta,omitted=k+1)))
    require(maxdiff<1.e-7 and points==32544,"Reproducing B/K")
    hashes={name+".csv":dump(out/(name+".csv"),rows) for name,rows in tables.items()}
    seal=js(out/"manifest.json",dict(plan=PLAN,coverage_frozen=SEAL,inputs=INPUT_SEAL,
            coverage_fits=text_hash(prior/"manifest.json"),search_fits=text_hash(fits/"manifest.json"),
            files=hashes,code={"score.py":text_hash(HERE/"score.py")},max_prediction_delta=maxdiff,n_compared=points,
            n_rows={n:len(rows) for n,rows in tables.items()}))
    print("Scoring SHA256",seal,"B/K max discrepancy",maxdiff)
    print("MdAE: gain loss | local loss | premium loss | one-point replacement loss | prior choice loss")
    for r in tables["contrasts"]:
        if r["metric"]=="mdae":
            print(r["population"],r["epoch"],r["policy"],*[f"{r['delta_'+n]:.6f}" for n in COLUMNS])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--parent",type=Path,default=HERE.parent/"frozen")
    p.add_argument("--inputs",type=Path,default=HERE/"inputs")
    p.add_argument("--fits",type=Path,default=HERE/"fits")
    p.add_argument("--prior",type=Path,default=HERE.parent/"fits")
    p.add_argument("--out",type=Path,default=HERE/"results")
    a=p.parse_args()
    calculate(*(x.resolve() for x in (a.parent,a.inputs,a.fits,a.prior,a.out)))
