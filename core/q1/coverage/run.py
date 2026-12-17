"""Stage 2: process the sealed trial using the study's original convex solver."""
from __future__ import annotations
from shared import (sys,Path,np,HERE,SOURCE,PLAN,WINDOWS,POPS,SIZES,POLICIES,METRICS,
                    require,text_hash,file_hash,artifacts,load_np,save,js)
import argparse
import scipy
from scipy.linalg import helmert
from concurrent.futures import ProcessPoolExecutor,as_completed
from time import perf_counter

SEAL="9d4d27d0028d63e123e5e10b9c985f27f92797323ea9681a6e491d08132f74ae"
NM=sum(SIZES)


def check_seal(root,source):
    require(text_hash(root/"manifest.json")==SEAL,"Unexpected seal; check versions and all frozen design files")
    meta=artifacts(root)
    for name,digest in meta["code"].items():
        require(text_hash(HERE/name)==digest,"Frozen logic changed: "+name)
    for name,digest in meta["inputs"].items():
        require(file_hash(source/name)==digest,"Changed study input: "+name)
    return meta


def targets(g,source):
    sys.path.insert(0,str(source))
    import ertstudy as es
    from wet_controls import DELTA,RIDGE
    require(es.HERE==source and DELTA==1.5 and RIDGE==1/64,"Wrong study/solver")
    p=es.load_pairs()
    require(np.array_equal(p.keys,g["keys"]) and np.array_equal(p.abmn,g["abmn"]),"Wrong ordering")
    labels={}
    for j,(pop,epochs) in enumerate(POPS.items()):
        labels[pop]=np.stack([np.where(g["eligible"][j],p.mean[e+1]-p.mean[e-1],np.nan)
                              for e in epochs])
        require(np.isfinite(labels[pop][:,g["eligible"][j]]).all(),"Missing QC-eligible label")
    return labels


def train_only(A,O,ab,y,ratio,solver):
    """Input arrays contain only the retained training rows; test electrode effects are zero.

    Return coefficients sufficient for predicting on the purged fold: A1,A2,A3,O1..O5.
    """
    n=len(ab)
    require(y.shape[-1]==n and np.isfinite(y).all() and 0<ratio<=1,"Packing")
    ids,rev=np.unique(ab,return_inverse=True)
    inc=np.zeros((n,len(ids)))
    inc[np.arange(n)[:,None],rev.reshape(-1,4)]=.25
    E=inc@helmert(len(ids)).T
    center=O.mean(0)
    aux=np.column_stack((O-center,E))
    coef=np.zeros((len(y),2,2,8))
    stat=np.empty((len(y),2,2,3))
    for model,j in enumerate((2,3)):
        X=np.column_stack((A[0][:,:j],aux))
        P=np.diag(np.r_[np.zeros(j),[3.]*5,np.full(E.shape[1],1.2)])
        P[:j,:j]=A[1][:j,:j]
        for policy,weight in enumerate((1.,ratio) if ratio<1 else (1.,)):
            penalty=P*weight
            for i,label in enumerate(y):
                beta,s=solver(X,label,penalty)
                coef[i,policy,model,:j]=beta[:j]
                coef[i,policy,model,3:]=beta[j:j+5]
                stat[i,policy,model]=s["relative_grad_inf"],s["iterations"],s["n_linear_tail"]
    if ratio==1:
        coef[:,1]=coef[:,0]
        stat[:,1]=stat[:,0]
    return coef,center,stat,len(ids)


def predict(coef,centers,phys,order):
    """All far tests can be reconstructed exactly up to roundoff without saving dense predictions."""
    X=np.column_stack((phys,order))
    intercept=np.sum(coef[...,3:]*centers[None,:,None,None,:],axis=-1)
    return (coef.reshape(-1,8)@X.T).reshape(*coef.shape[:-1],len(X))-intercept[...,None]


def score(pred,observed):
    r=np.abs(pred-observed[:,None,None,None,:])
    require(np.isfinite(r).all(),"Nonfinite predictions")
    med,p90=np.quantile(r,[.5,.9],axis=-1,method="linear")
    return np.stack((med,r.mean(-1),p90),axis=-1)


def fit(job):
    source,root,out,pop,k=job
    sys.path.insert(0,str(source))
    from wet_controls import huber
    g=load_np(root/"geometry.npz")
    name=f"{pop}_{k}.npz"
    d=load_np(root/name)
    y=load_np(out/"labels.npz")[pop]
    tr,te=d["tr"],d["te"]
    require(len(np.intersect1d(g["abmn"][tr],g["abmn"][te]))==0,"Train/test electrode overlap")
    masks=np.unpackbits(d["keep"],axis=1,count=len(tr)).astype(bool)
    require(masks.shape==(NM,len(tr)) and np.array_equal(masks.sum(1),d["rows"]),"Mask mismatch")
    coef=np.empty((len(y),NM,2,2,8))
    center=np.empty((NM,5))
    stat=np.empty((len(y),NM,2,2,3))
    for i,mask in enumerate(masks):
        rows=tr[mask]
        par=(g["physical"][rows],g["prior"])
        coef[:,i],center[i],stat[:,i],count=train_only(par,g["order"][rows],g["abmn"][rows],
                                              y[:,rows].copy(),len(rows)/len(tr),huber)
        require(count==d["n_active"][i],"Active electrodes")
    require(np.isfinite(stat).all() and stat[...,0].max()<1.e-8,"Fit convergence")
    pred=predict(coef,center,g["physical"][te],g["order"][te])
    risk=score(pred,y[:,te])
    digest=save(out/name,epochs=np.array(POPS[pop]),coef=coef,center=center,risk=risk,
                gradient=stat[...,0],iterations=stat[...,1].astype("uint8"),tail=stat[...,2].astype("uint16"))
    return name,digest,dict(n_fits=len(y)*(NM*2-1)*2,max_grad=float(stat[...,0].max()),
                            max_iterations=int(stat[...,1].max()),n_test_keys=len(te))


def run(source,root,out,workers):
    t=perf_counter()
    check_seal(root,source)
    require(workers in (1,2),"Use one or two workers, with the parent at most three processes")
    out.mkdir(parents=True,exist_ok=False)
    g=load_np(root/"geometry.npz")
    hashes={"labels.npz":save(out/"labels.npz",**targets(g,source))}
    counts={}
    with ProcessPoolExecutor(max_workers=workers) as pool:
        jobs=[pool.submit(fit,(source,root,out,pop,k)) for pop in POPS for k in range(1,6)]
        for done in as_completed(jobs):
            name,h,checks=done.result()
            hashes[name]=h;counts[name]=checks
            print(name,"fits",checks["n_fits"],"max relative gradient",f'{checks["max_grad"]:.2g}',
                  "elapsed",round(perf_counter()-t,1),flush=True)
    check_seal(root,source)
    seal=js(out/"manifest.json",dict(plan=PLAN,frozen_seal=SEAL,files=hashes,code=text_hash(HERE/"run.py"),
            checks=counts,n_fits=sum(c["n_fits"] for c in counts.values()),
            numpy=np.__version__,scipy=scipy.__version__,python=sys.version.split()[0],
            model=["B","K"],policy=POLICIES,metric=METRICS,coef=["uniform","shallow","screen","x","z","x2","z2","xz"]))
    print("Fit manifest SHA256:",seal,flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,default=SOURCE)
    p.add_argument("--frozen",type=Path,default=HERE/"frozen")
    p.add_argument("--out",type=Path,default=HERE/"fits")
    p.add_argument("--workers",type=int,default=2)
    a=p.parse_args()
    run(a.source.resolve(),a.frozen.resolve(),a.out.resolve(),a.workers)
