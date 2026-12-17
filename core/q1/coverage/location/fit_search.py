"""Stage 2: the same far validation rows for both 728-location searches and both training supports."""
from __future__ import annotations
from control import *
import argparse,scipy
from concurrent.futures import ProcessPoolExecutor,as_completed
from time import perf_counter

INPUT_SEAL="fb39cb31cade2e5f68e80845377279f2f682e345e3df43699a4a01ec41bbbbd8"


def ensure(source,parent,inputs):
    check_seal(parent,source)
    require(text_hash(inputs/"manifest.json")==INPUT_SEAL,"Unexpected search geometry")
    return check_folder(inputs)


def setup(source,parent,inputs):
    global G,D,SOLVER
    sys.path.insert(0,str(source))
    from wet_controls import huber
    SOLVER=huber
    G=load_np(parent/"geometry.npz")
    D=load_np(inputs/"bank.npz")


def fit(tr,te,labels,weight,indices):
    """Only packed fitting labels enter. The two search libraries share all unchanged candidates."""
    require(len(labels)==len(tr) and np.isfinite(labels).all(),"Bad packed labels")
    X,Z,P=base_features(G,tr,te)
    P*=weight
    design=np.column_stack((X,np.zeros(len(tr))))
    penalty=block_diag(P,0.)
    columns=D["Z"][tr]
    output=D["Z"][te]
    predictions=np.empty((len(indices),len(te)))
    grad=np.empty(len(indices));nit=np.empty(len(indices),dtype="uint8")
    for u,i in enumerate(indices):
        if i==BASE:
            beta,info=SOLVER(X,labels,P)
            predictions[u]=Z@beta[:7]
        else:
            design[:,-1]=columns[:,i]
            penalty[:2,-1]=penalty[-1,:2]=weight*D["cross"][:,i]
            penalty[-1,-1]=weight*D["diag"][i]
            beta,info=SOLVER(design,labels,penalty)
            predictions[u]=Z@beta[:7]+output[:,i]*beta[-1]
        grad[u]=info["relative_grad_inf"]
        nit[u]=info["iterations"]
    require(np.isfinite(predictions).all() and grad.max()<1.e-8,"Fit failure")
    return predictions,grad,nit


def one(job):
    inputs,out,pop,e,k,packed=job
    d=load_np(inputs/f"{pop}_{k}.npz")
    lookup=np.full(len(G["keys"]),-1,dtype=int)
    lookup[d["outer_T"]]=np.arange(len(packed))
    require(len(packed)==len(d["outer_T"]) and (lookup[d["outer_V"]]<0).all(),"Outer label isolation")
    def take(t):
        loc=lookup[t]
        require((loc>=0).all(),"Held-out response requested")
        return packed[loc].copy()
    inner=np.asarray([j for j in range(1,6) if j!=k])
    loss=np.empty((3,4,BASE+1))
    grad=np.empty_like(loss)
    nit=np.empty_like(loss,dtype="uint8")
    pred=np.empty((3,4,len(d["outer_V"])))
    choices=np.empty((3,4),dtype="int16")
    details=np.empty((3,2,5))
    outer_grad=np.empty((3,4))
    outer_iter=np.empty((3,4),dtype="uint8")
    used=0
    for status in range(3):
        for b,j in enumerate(inner):
            train,validate,weight=split_for(d,j,status)
            z,grad[status,b],nit[status,b]=fit(train,validate,take(train),weight,range(BASE+1))
            loss[status,b]=np.median(abs(z-take(validate)),axis=1)
        choices[status],details[status]=decide(loss[status],int(D["swap"]))
        tr,te,weight=split_for(d,0,status)
        todo,idx=np.unique(choices[status],return_inverse=True)
        z,q,r=fit(tr,te,take(tr),weight,todo)
        pred[status]=z[idx]
        outer_grad[status]=q[idx]
        outer_iter[status]=r[idx]
        used+=len(todo)
    name=dataset_name(pop,e,k)
    h=save(out/name,inner=inner,loss=loss,gradient=grad,iterations=nit,selected=choices,details=details,
           predictions=pred,outer_gradient=outer_grad,outer_iterations=outer_iter)
    return name,h,dict(inner=loss.size,outer=used,maxgrad=float(max(grad.max(),outer_grad.max())),
                       max_iterations=int(max(nit.max(),outer_iter.max())))


def start(source,parent,inputs,out,workers):
    timer=perf_counter()
    ensure(source,parent,inputs)
    require(workers in (1,2),"One parent, one or two workers")
    out.mkdir(parents=True,exist_ok=False)
    sys.path.insert(0,str(source))
    import ertstudy as es
    p=es.load_pairs()
    G=load_np(parent/"geometry.npz")
    require(np.array_equal(p.keys,G["keys"]),"Key alignment")
    jobs=[]
    # Never send complete field targets or any test labels to the search workers.
    for pop,epochs in POPS.items():
        for k in range(1,6):
            tr=load_np(inputs/f"{pop}_{k}.npz")["outer_T"]
            for e in epochs:
                packed=p.mean[e+1,tr]-p.mean[e-1,tr]
                jobs.append((inputs,out,pop,e,k,packed))
    hashes={};counts={}
    # Alternate heavy/light folds so the two workers drain together.
    jobs.sort(key=lambda j:-len(j[-1]))
    with ProcessPoolExecutor(max_workers=workers,initializer=setup,initargs=(source,parent,inputs)) as pool:
        tasks=[pool.submit(one,j) for j in jobs]
        for task in as_completed(tasks):
            name,h,diag=task.result()
            hashes[name]=h;counts[name]=diag
            print(len(hashes),name,"maxgrad",f"{diag['maxgrad']:.3g}","seconds",round(perf_counter()-timer,1),flush=True)
    ensure(source,parent,inputs)
    seal=js(out/"manifest.json",dict(plan=PLAN,coverage_frozen=SEAL,inputs=INPUT_SEAL,
            files=hashes,checks=counts,code={"fit_search.py":text_hash(HERE/"fit_search.py")},
            n_inner=sum(v["inner"] for v in counts.values()),n_outer=sum(v["outer"] for v in counts.values()),
            states=STATUS,models=MODELS,numpy=np.__version__,scipy=scipy.__version__,python=sys.version.split()[0]))
    print("Search SHA256",seal)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,default=SOURCE)
    p.add_argument("--parent",type=Path,default=HERE.parent/"frozen")
    p.add_argument("--inputs",type=Path,default=HERE/"inputs")
    p.add_argument("--out",type=Path,default=HERE/"fits")
    p.add_argument("--workers",type=int,default=2)
    a=p.parse_args()
    start(a.source.resolve(),a.parent.resolve(),a.inputs.resolve(),a.out.resolve(),a.workers)
