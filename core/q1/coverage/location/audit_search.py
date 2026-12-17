"""Independent verification: recompute splits, candidate selection, IRLS witnesses and coverage contrasts."""
from __future__ import annotations
import argparse,csv,hashlib,json,os,sys
from pathlib import Path
from types import SimpleNamespace
from itertools import product
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[k]="1"
sys.dont_write_bytecode=True
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"si"))
from audit import response,irls,archive
POPS={"common":(3,4,5,9,10,11,12),"endpoint03":(3,),"endpoint09":(9,)}
STATES=("T","N_fixed","N_scaled")


def verify(b,msg):
    if not b:raise ValueError(msg)


def read(p):
    with p.open(encoding="utf-8-sig",newline="") as f:return list(csv.DictReader(f))


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def original_design(g,source,inputs):
    sys.path.insert(0,str(source))
    import ertstudy as es
    base=read(source/"identifiability/basis.csv")
    c=np.array([[float(r[d+"_m"]) for d in ("x","y","z")] for r in base[:-1]])
    U=np.array([[float(r["uniform"]),float(r["shallow_sheet"])] for r in base])
    centre=np.array([10.43754,10.74988,1.75])
    points=np.array(list(product(range(1,14),range(1,15),[.35,1.075,1.75,2.925]))+[tuple(centre)])
    # Construct a separable Gaussian by multiplication, rather than a single exponential.
    G=np.ones((256,len(points)))
    for j,sd in enumerate([1.25,1.25,.45]):
        G*=np.exp(-.5*((c[:,j,None]-points[None,:,j])/sd)**2)
    G=np.vstack((G/G.max(axis=0),np.zeros(len(points))))
    raw=es.linear(SimpleNamespace(xy=g["xy"],abmn=g["abmn"])).S
    bank=archive(inputs/"bank.npz")
    np.testing.assert_allclose(raw@G,bank["Z"],atol=1e-11,rtol=0)
    np.testing.assert_allclose(U.T@es.H@G/64,bank["cross"],atol=1e-11,rtol=0)
    np.testing.assert_allclose(np.einsum("ij,ij->j",G,es.H@G)/64,bank["diag"],atol=1e-11,rtol=0)
    np.testing.assert_array_equal(points,bank["centres"])
    closest=int(np.argmin(np.linalg.norm(points[:-1]-centre,axis=1)))
    verify(closest==int(bank["swap"])==546,"Wrong one-point substitution")
    return raw,es.H,U,G


def prepare(g,train,validate):
    q=g["abmn"]
    verify(not np.intersect1d(q[train],q[validate]).size,"Shared electrodes")
    ids=np.unique(q[train])
    E=np.zeros((len(train),96))
    E[np.arange(len(train))[:,None],q[train]]=.25
    E=E[:,ids]-1/len(ids)
    O=g["order"]-g["order"][train].mean(axis=0)
    return E,O


def witness(model,g,t,v,y,scale,which,features):
    S,H,U,G=model
    E,O=features
    V=U if which==729 else np.column_stack((U,G[:,which]))
    n=V.shape[1]
    X=np.column_stack((S[t]@V,O[t],E))
    Q=np.column_stack((S[v]@V,O[v]))
    P=np.diag([0.]*n+[3.]*5+[1.2]*E.shape[1])
    P[:n,:n]=V.T@H@V/64
    beta,it=irls(X,y[t],P*scale)
    return Q@beta[:n+5],it


def template_splits(g,k,pop):
    q=g["abmn"]
    total=set(range(len(q)))
    eligible=set(np.where(g["eligible"][list(POPS).index(pop)])[0])
    group=[set(row.tolist()) for row in q]
    far={i for i,ids in enumerate(group) if min(np.linalg.norm(g["xy"][j]-[10.43754,10.74988]) for j in ids)>2}
    def split(pool,h):
        v={i for i in pool if g["folds"][i]==h}
        ids=set().union(*(group[i] for i in v))
        return {i for i in pool if group[i].isdisjoint(ids)},v
    outer,test=split(total,k)
    parts={0:(outer,test)}
    parts.update({j:split(outer,j) for j in range(1,6) if j!=k})
    d={}
    for j,(a,b) in parts.items():
        tag="outer" if not j else f"inner{j}"
        d[tag+"_T"]=np.array(sorted(a&eligible))
        d[tag+"_N"]=np.array(sorted(a&eligible&far))
        d[tag+"_V"]=np.array(sorted(b&eligible&far))
    return d


def physical_profile(model,g,t,v,scale):
    S,H,U,G=model
    E,O=prepare(g,t,v)
    # Verify the profiled bilinear form via the residual-plus-penalty identity.
    V=G[:,[728,546]]
    V-=U@np.linalg.solve(U.T@H@U,U.T@H@V)
    V/=np.sqrt(np.diag(V.T@H@V))
    X=np.column_stack((S[t]@U,O[t],E))
    P=np.diag([0.,0.]+[3.]*5+[1.2]*E.shape[1])
    P[:2,:2]=U.T@H@U/64
    z=S[t]@V
    beta=np.linalg.solve(X.T@X+scale*P,X.T@z)
    resid=z-X@beta
    form=resid.T@resid+scale*beta.T@P@beta
    a,b=form[0,0],form[1,1]
    return np.array([a,b,a/(a+scale/64),abs(form[0,1])/np.sqrt(a*b)])


def changes(a,b):
    out=[]
    for vector in (a,b):
        B,K,F,J=vector
        out.append([B-K,B-F,F-K,F-J,J-K])
    return np.subtract(*out)


def checks(source,parent,inputs,fits,results,out):
    g=archive(parent/"geometry.npz")
    labels=response(source/"data/derived/observations.csv",g["keys"])
    model=original_design(g,source,inputs)
    support={(r["population"],int(r["outer"]),int(r["inner"]),r["status"]):r
              for r in read(inputs/"support.csv")}
    ninner=nouter=decisions=0
    maxpred=maxinner=maxprofile=0.
    maxiter=0
    metrics={}
    minimum_margin=np.inf
    for pop,epochs in POPS.items():
        for k in range(1,6):
            ref=template_splits(g,k,pop)
            archived=archive(inputs/f"{pop}_{k}.npz")
            for z in ref:np.testing.assert_array_equal(ref[z],archived[z])
            for j in range(6):
                if j==k:continue
                key="outer" if j==0 else f"inner{j}"
                for s,status in enumerate(STATES):
                    t=ref[key+("_N" if s else "_T")];v=ref[key+"_V"]
                    weight=len(t)/len(ref[key+"_T"]) if s==2 else 1.
                    row=support[pop,k,j,status]
                    prof=physical_profile(model,g,t,v,weight)
                    old=np.array([float(row[h]) for h in ("q_known","q_grid","curvature_fraction","abs_cosine")])
                    maxprofile=max(maxprofile,float(np.max(abs(old-prof))))
            for e in epochs:
                path=fits/f"{pop}_t{e:02}_k{k}.npz"
                data=archive(path)
                y=labels[e]
                verify(np.all(data["gradient"]<1e-8) and np.all(data["outer_gradient"]<1e-8),"Nonconvergence")
                np.testing.assert_array_equal(data["inner"],[i for i in range(1,6) if i!=k])
                for s in range(3):
                    mean=data["loss"][s].sum(0)/4
                    ix=list(range(728));aug=ix.copy();aug[546]=728
                    f=min(ix,key=mean.__getitem__);u=min(aug,key=mean.__getitem__)
                    for choices in (ix,aug):
                        first,second=sorted(mean[choices])[:2]
                        minimum_margin=min(minimum_margin,second-first)
                    np.testing.assert_array_equal(data["selected"][s],[729,728,f,u])
                    decisions+=2
                    for a,j in enumerate([*data["inner"],0]):
                        key="outer" if not j else f"inner{j}"
                        train=ref[key+("_N" if s else "_T")];val=ref[key+"_V"]
                        weight=len(train)/len(ref[key+"_T"]) if s==2 else 1.
                        features=prepare(g,train,val)
                        selected=[729,728,f,u]
                        if j:
                            ids=sorted(set(selected+[0,546,727]))
                            for candidate in ids:
                                z,it=witness(model,g,train,val,y,weight,candidate,features)
                                maxiter=max(maxiter,it);ninner+=1
                                m=float(np.median(abs(z-y[val])))
                                maxinner=max(maxinner,abs(m-float(data["loss"][s,a,candidate])))
                        else:
                            for col,candidate in enumerate(selected):
                                z,it=witness(model,g,train,val,y,weight,candidate,features)
                                maxiter=max(maxiter,it);nouter+=1
                                maxpred=max(maxpred,float(np.max(abs(z-data["predictions"][s,col]))))
                r=np.abs(data["predictions"]-y[ref["outer_V"]])
                for kind,risk in (("mdae",np.percentile(r,50,axis=-1)),("mae",r.mean(-1)),("p90",np.percentile(r,90,axis=-1))):
                    metrics.setdefault((pop,f"t{e:02}",kind),[]).append(risk)
            print(pop,k,"max outer pred delta",maxpred,"max inner loss delta",maxinner,flush=True)
    err=0.
    for file in ("contrasts","omit_fold","by_fold_contrasts"):
        for r in read(results/(file+".csv")):
            a=np.stack(metrics[r["population"],r["epoch"],r["metric"]])
            if file=="omit_fold":a=np.delete(a,int(r["omitted"])-1,0)
            if file=="by_fold_contrasts":a=a[[int(r["fold"])-1]]
            s=1 if r["policy"]=="fixed" else 2
            d=np.mean([changes(z[0],z[s]) for z in a],axis=0)
            ref=[float(r["delta_"+j]) for j in ("gain","local","premium","availability","remaining")]
            pct=[float(r["delta_"+j+"_pct_full_B"]) for j in ("gain","local","premium","availability","remaining")]
            err=max(err,float(np.max(abs(d-ref))),float(np.max(abs(100*d/a[:,0,0].mean()-pct))))
    verify(maxprofile<1e-10 and maxpred<1e-6 and maxinner<1e-6 and err<1e-10,"Mismatch")
    verify(nouter==540 and decisions==270,"Missing audit rows")
    report=dict(rebuilt_splits=15,recomputed_decisions=decisions,minimum_inner_gap=float(minimum_margin),
        max_profile_error=maxprofile,inner_IRLS=ninner,outer_IRLS_including_duplicate_models=nouter,
        max_IRLS_iterations=maxiter,max_outer_prediction_delta=maxpred,max_inner_loss_delta=maxinner,
        max_contrast_or_pct_error=err,audit=digest(Path(__file__)),IRLS_code=digest(HERE.parent/"si/audit.py"),
        response=digest(source/"data/derived/observations.csv"),
        manifests={a.name:digest(a/"manifest.json") for a in [inputs,fits,results]})
    print(report)
    with out.open("x",encoding="utf8",newline="\n") as f:json.dump(report,f,indent=2,sort_keys=True,allow_nan=False);f.write("\n")
    verify(json.loads(out.read_bytes())==report,"Audit roundtrip")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,default=HERE.parents[2]/"ert_stage2")
    p.add_argument("--parent",type=Path,default=HERE.parent/"frozen")
    p.add_argument("--inputs",type=Path,default=HERE/"inputs")
    p.add_argument("--fits",type=Path,default=HERE/"fits")
    p.add_argument("--results",type=Path,default=HERE/"results")
    p.add_argument("--out",type=Path,default=HERE/"validation.json")
    a=p.parse_args()
    checks(*(x.resolve() for x in (a.source,a.parent,a.inputs,a.fits,a.results,a.out)))
