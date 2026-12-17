"""Geometry and validation splits, before any new candidate scores are computed."""
from __future__ import annotations
from control import *
from types import SimpleNamespace
from itertools import product
import argparse


def bank(g,source):
    sys.path.insert(0,str(source))
    import ertstudy as es
    from wet_controls import modes
    require(es.HERE==source,"Wrong study")
    l=es.linear(SimpleNamespace(xy=g["xy"],abmn=g["abmn"]))
    cfg=json.loads((source/"configs/specificity.json").read_bytes())
    xyz=np.array(list(product(cfg["grid_x"],cfg["grid_y"],cfg["grid_depth"])),float)
    well=np.array(cfg["center"])
    require(len(xyz)==GRID and cfg["width"]==[1.25,1.25,.45],"Wrong physical grid")
    loc=np.vstack((xyz,well))
    c=np.array([[float(r[u+"_m"]) for u in "xyz"] for r in reads(source/"identifiability/basis.csv")[:-1]])
    G=np.exp(-.5*(((c[:,None]-loc)/cfg["width"])**2).sum(2))
    G=np.vstack((G/G.max(0),np.zeros((1,len(loc)))))
    U=modes()[:,:3]
    np.testing.assert_allclose(G[:,-1],U[:,2],atol=1.e-12,rtol=0)
    G[:,-1]=U[:,2]
    B=U[:,:2]
    p0=B.T@es.H@B
    cross=B.T@es.H@G
    diag=(G*(es.H@G)).sum(0)
    np.testing.assert_allclose(l.S@U,g["physical"],rtol=0,atol=1e-12)
    np.testing.assert_allclose(U.T@es.H@U/64,g["prior"],rtol=0,atol=1e-12)
    require(np.min(diag-(cross*np.linalg.solve(p0,cross)).sum(0))>0,"Nonpositive template precision")
    same=np.where(xyz[:,2]==well[2])[0]
    distance=np.linalg.norm(xyz[same]-well,axis=1)
    index=int(same[np.argmin(distance)])
    require(np.sum(distance==distance.min())==1 and list(xyz[index])==[10.,11.,1.75],"Replacement")
    condition=G[:,[KNOWN,index]]-B@np.linalg.solve(p0,cross[:,[KNOWN,index]])
    condition/=np.sqrt((condition*(es.H@condition)).sum(0))
    return dict(Z=l.S@G,cross=cross/64,diag=diag/64,centres=loc,swap=np.array(index),
                normalised_pair=l.S@condition)


def profile(g,D,tr,te,weight):
    X,_,P=base_features(g,tr,te)
    z=D["normalised_pair"][tr]
    rem=z-X@np.linalg.solve(X.T@X+weight*P,X.T@z)
    w=z.T@rem
    require(w[0,0]>0 and w[1,1]>0,"Invalid profiled norm")
    return dict(q_known=w[0,0],q_grid=w[1,1],curvature_fraction=w[0,0]/(w[0,0]+weight/64),
                abs_cosine=abs(w[0,1])/np.sqrt(w[0,0]*w[1,1]))


def define(g,pop,k,d,D):
    folds,q=g["folds"],g["abmn"]
    allowed=~np.isin(q,q[folds==k]).any(axis=1)
    valid=g["eligible"][list(POPS).index(pop)]
    all_tr=np.where(allowed&valid)[0]
    all_te=np.where((folds==k)&valid&g["far"])[0]
    out=dict(outer_T=all_tr,outer_N=all_tr[g["far"][all_tr]],outer_V=all_te)
    require(np.array_equal(all_tr,d["tr"]) and np.array_equal(all_te,d["te"]),"Parent split")
    visited=[];summary=[]
    for j in [0]+[u for u in range(1,6) if u!=k]:
        if j:
            hold=allowed&(folds==j)
            tr=np.where(allowed&valid&~np.isin(q,q[hold]).any(axis=1))[0]
            val=np.where(hold&valid&g["far"])[0]
            visited.extend(val)
            out[f"inner{j}_T"]=tr
            out[f"inner{j}_N"]=tr[g["far"][tr]]
            out[f"inner{j}_V"]=val
        for state,label in enumerate(STATUS):
            train,score,weight=split_for(out,j,state)
            require(min(len(train),len(score))>0 and not np.intersect1d(q[train],q[score]).size,"Invalid split")
            require(g["far"][score].all() and (state==0 or g["far"][train].all()),"Support")
            summary.append(dict(population=pop,outer=k,inner=j,status=label,n_train=len(train),n_score=len(score),
                weight=weight,train_hash=keyhash(g["keys"][train]),score_hash=keyhash(g["keys"][score]),
                **profile(g,D,train,score,weight)))
    require(np.array_equal(sorted(visited),out["outer_N"]),"Inner far-validation partition")
    return out,summary


def freeze(source,parent,out):
    lock()
    check_seal(parent,source)
    out.mkdir(parents=True,exist_ok=False)
    g=load_np(parent/"geometry.npz")
    D=bank(g,source)
    hashes={"bank.npz":save(out/"bank.npz",**D)}
    summary=[]
    for pop in POPS:
        for k in range(1,6):
            name=f"{pop}_{k}.npz"
            data,counts=define(g,pop,k,load_np(parent/name),D)
            hashes[name]=save(out/name,**data)
            summary.extend(counts)
    hashes["support.csv"]=dump(out/"support.csv",summary)
    digest=js(out/"manifest.json",dict(plan=PLAN,coverage_frozen=SEAL,files=hashes,
                 code={p:text_hash(HERE/p) for p in ("control.py","seal_inputs.py")},
                 swap=int(D["swap"]),source=int(KNOWN),base=int(BASE),grid_count=GRID,labels_opened=False))
    print("Decision SHA256",PLAN,"geometry SHA256",digest,"swap slot",int(D["swap"]))
    for pop in POPS:
        a=[r for r in summary if r["inner"] and r["population"]==pop]
        print(pop,"validation",min(z["n_score"] for z in a),max(z["n_score"] for z in a))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,default=SOURCE)
    p.add_argument("--parent",type=Path,default=HERE.parent/"frozen")
    p.add_argument("--out",type=Path,default=HERE/"inputs")
    a=p.parse_args()
    freeze(a.source.resolve(),a.parent.resolve(),a.out.resolve())
