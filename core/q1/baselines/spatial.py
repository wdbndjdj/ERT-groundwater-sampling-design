"""Matched-penalty directional control, fixed after baseline analysis.

All Huber fits given to workers receive outer training outcomes only.
The coordinator scores the complete directional panel; no post hoc selection.
"""
from nested import (HERE,SOURCE,TAU,GRID,DELTA,np,la,Path,features,load,hashes,
                    split,json,time,sys,sha,need,save_csv,save_json,memory_mib,maxnorm)
from export_physical import read,raw_bases
from run import WINDOWS
from concurrent.futures import ProcessPoolExecutor,as_completed
import itertools,argparse

FROZEN="778dc26b65bb07e5d819f3dbc849e0c5d2f4d93f4ef40987e13a3ebcf6e7faf6"


def make_grid(src,g):
    c=json.loads((src/"configs/specificity.json").read_text(encoding="utf-8"))
    need(c["grid_x"]==list(range(1,14)) and c["grid_y"]==list(range(1,15))
         and c["grid_depth"]==[.35,1.075,1.75,2.925] and c["width"]==[1.25,1.25,.45]
         and c["center"]==[10.43754,10.74988,1.75],"direction grid changed")
    xyz=np.array([[float(r[k]) for k in ("x_m","y_m","z_m")]
                  for r in read(src/"identifiability/basis.csv")[:-1]])
    axes=[c[n] for n in ("grid_x","grid_y","grid_depth")]
    centres=np.vstack([c["center"],np.array(list(itertools.product(*axes)))])
    dif=(xyz[:,None,:]-centres[None,:,:])/np.array(c["width"])
    G=np.exp(-.5*np.sum(dif*dif,axis=2))
    G=np.vstack((G/G.max(axis=0),np.zeros(len(centres))))
    need(G.shape==(257,729) and np.max(abs(G[:,0]-g.U[:,2]))<1e-12, "wrong Gaussian")
    return centres,G


def setup(g,G,source):
    global DATA
    sys.path.insert(0,str(source))
    from wet_controls import huber
    p2,_=raw_bases(g.H,g.U)
    D=(g.H-p2)@G
    norm=np.sqrt(np.sum(G*D,axis=0))
    need(min(norm)>1e-8, "direction collinear with the base")
    DATA=(g,G,p2,D/norm,huber)


def solve(job):
    tr,te,y,lam=job
    g,G,p2,Z,huber=DATA
    tic=time.perf_counter()
    ntr,nte,reg=features(g,tr,te)
    n=G.shape[1]
    nphys=257
    if lam=="limit":
        # Exact lower-dimensional limit; do not approximate with a large number.
        W=g.U[:,:2]
        A=np.column_stack((g.raw[tr]@W,ntr))
        V=np.column_stack((g.raw[te]@W,nte))
        P=la.block_diag(TAU*W.T@g.H@W,np.diag(reg))
        theta,base=huber(A,y,P)
        neutral=V@theta
        GA=g.raw[tr]@G
        GV=g.raw[te]@G
        pred=np.empty((len(te),n))
        grad=[]
        for j in range(n):
            U=np.column_stack((W,G[:,j]))
            X=np.column_stack((A[:,:2],GA[:,j],ntr))
            p=la.block_diag(TAU*U.T@g.H@U,np.diag(reg))
            theta,d=huber(X,y,p)
            pred[:,j]=V[:,:2]@theta[:2]+GV[:,j]*theta[2]+nte@theta[3:]
            grad.append(d["relative_grad_inf"])
        nfast=0
    else:
        lam=float(lam)
        need(lam in GRID,"unfrozen penalty")
        A=np.column_stack((g.raw[tr],ntr))
        V=np.column_stack((g.raw[te],nte))
        P=la.block_diag(lam*g.H+(TAU-lam)*p2,np.diag(reg))
        theta,base=huber(A,y,P)
        neutral=V@theta
        alpha=lam*lam/(lam+TAU)
        if alpha==0:
            # No directional preference: do not manufacture ranks by refitting.
            pred=np.repeat(neutral[:,None],n,axis=1)
            grad=[base["relative_grad_inf"]]*n
            nfast=0
        else:
            # One Newton step using the shared active set, batched by a rank-one
            # inverse update. A candidate is accepted only after re-evaluating
            # the true clipped gradient on its own residuals; all failures are
            # refitted from scratch with the frozen damped solver.
            r=A@theta-y
            core=A[abs(r)<DELTA]
            chol=la.cho_factor(core.T@core+P,check_finite=False)
            neutral_grad=A.T@np.clip(r,-DELTA,DELTA)+P@theta
            beta=theta-la.cho_solve(chol,neutral_grad,check_finite=False)
            Zfull=np.vstack((Z,np.zeros((len(reg),n))))
            aug=la.cho_solve(chol,Zfull,check_finite=False)
            denom=1-alpha*np.sum(Zfull*aug,axis=0)
            need(min(denom)>1e-12,"singular direction update")
            trial=beta[:,None]+aug*(alpha*(beta@Zfull)/denom)
            residual=A@trial-y[:,None]
            truegrad=A.T@np.clip(residual,-DELTA,DELTA)+P@trial-alpha*Zfull*np.sum(Zfull*trial,axis=0)
            grad=np.max(abs(truegrad),axis=0)/max(1.,maxnorm(A.T@np.clip(y,-DELTA,DELTA)))
            fast=grad<1e-10
            nfast=int(fast.sum())
            for j in np.flatnonzero(~fast):
                pr=P.copy()
                pr[:nphys,:nphys]-=alpha*np.outer(Z[:,j],Z[:,j])
                trial[:,j],d=huber(A,y,pr)
                grad[j]=d["relative_grad_inf"]
            pred=V@trial
    need(np.isfinite(pred).all() and max(grad)<1.e-8,"non-stationary fit")
    return pred,neutral,dict(n_test=len(te),n_train=len(tr),lam=lam,n_active_set=nfast,
                             n_newton=n-nfast,max_relgrad=max(max(grad),base["relative_grad_inf"]),
                             seconds=time.perf_counter()-tic,worker_peak_mib=memory_mib())


def compare(scores,actual,eps=1.e-6):
    tol=eps*np.maximum(1.,np.maximum(abs(scores),abs(actual)))
    better=int(np.sum(scores<actual-tol))
    tied=int(np.sum(abs(scores-actual)<=tol))
    return better,tied


def ranking(centres,sel,m,a):
    m0=m[0]; group=m[sel]
    better,tied=compare(group,m0)
    b10,t10=compare(group,m0,1.e-5)
    bmae,tmae=compare(a[sel],a[0])
    minimum=float(group.min())
    best=abs(group-minimum)<=1e-6*np.maximum(1.,np.maximum(abs(group),abs(minimum)))
    xyz=centres[sel][best][0] if best.sum()==1 and tied!=len(group) else ("","","")
    return dict(n=len(group),actual_mdae=m0,n_better=better,n_tied=tied,
                n_worse=len(group)-better-tied,rank_low=better+1,rank_high=better+tied+1,
                n_better_tol10=b10,n_tied_tol10=t10,all_tied=int(tied==len(group)),
                min_mdae=minimum,max_mdae=float(group.max()),n_min_ties=int(best.sum()),
                best_x=xyz[0],best_y=xyz[1],best_z=xyz[2],
                actual_mae=a[0],mae_n_better=bmae,mae_n_tied=tmae)


def tables(centres,results):
    distance=np.linalg.norm(centres[:,:2]-centres[0,:2],axis=1)
    same=centres[:,2]==centres[0,2]
    grid=np.arange(len(centres))!=0
    groups={"all_depths":grid,"same_depth":same&grid,
            "far_all_depths":grid&(distance>=3),"far_same_depth":same&(distance>=3),
            **{f"depth_{z}":centres[:,2]==z for z in (.35,1.075,2.925)}}
    scores,summary,foldwise,control=[],[],[],[]
    for pop,e in WINDOWS:
        ident=dict(population=pop,epoch=f"t{e:02d}")
        data=[results[pop,e,k] for k in range(1,6)]
        med,mean,background=map(np.array,zip(*data,strict=True))
        m,a=med.mean(0),mean.mean(0)
        base=float(background.mean())
        for j,c in enumerate(centres):
            scores.append(dict(**ident,id=j,actual=int(j==0),x=c[0],y=c[1],z=c[2],
                               distance_xy=distance[j],mdae=m[j],mae=a[j],
                               mdae_gain_pct=100*(1-m[j]/base),
                               **{f"fold{k+1}_mdae":med[k,j] for k in range(5)},
                               **{f"fold{k+1}_mae":mean[k,j] for k in range(5)}))
        for group,sel in groups.items():
            out=ranking(centres,sel,m,a)
            omit=[compare(np.delete(med,k,axis=0).mean(0)[sel],
                          np.delete(med[:,0],k).mean()) for k in range(5)]
            summary.append(dict(**ident,group=group,background_mdae=base,
                                actual_gain_pct=100*(1-m[0]/base),**out,
                                omit_min_better=min(z[0] for z in omit),
                                omit_max_better=max(z[0] for z in omit),
                                omit_max_tied=max(z[1] for z in omit)))
            for k in range(5):
                foldwise.append(dict(**ident,fold=k+1,group=group,
                                     **ranking(centres,sel,med[k],mean[k])))
        for k in range(5):
            # Exact mathematical negative control: one common prediction, not
            # distinct model fits. This must yield 728 ties and no unique rank.
            neutral=np.full(len(centres),background[k])
            b,t=compare(neutral[1:],neutral[0])
            need(b==0 and t==728, "degenerate control forced a rank")
            control.append(dict(**ident,fold=k+1,construction="preference_off_single_fit",
                                background_mdae=background[k],n_better=b,n_tied=t,
                                rank_low=1,rank_high=729))
    return dict(directions=scores,summary=summary,foldwise=foldwise,neutral=control)


def run(src,prior,out,workers):
    start=time.perf_counter()
    need(1<=workers<=2 and out.parent==HERE and prior.parent==HERE and not out.exists(),
         "two workers maximum plus coordinator; fresh local output required")
    checks=json.loads((prior/"checks.json").read_text(encoding="utf-8"))
    inputs=hashes(src)
    need(inputs==checks["source_sha256"],"different input bytes")
    choice_file=prior/"tuning.csv"
    need(sha(choice_file.read_bytes())==FROZEN,"frozen inner selections changed")
    choices={(r["population"],int(r["epoch"][1:]),int(r["fold"])):r["lam"]
             for r in read(choice_file) if r["model"]=="background" and r["selected"]=="1"}
    need(len(choices)==45,"not all background strengths were selected")
    study=load(src)
    g=study.geometry
    centres,G=make_grid(src,g)
    need(study.diag["signed_matrix_sha256"]==checks["input"]["signed_matrix_sha256"],"S differs")
    jobs={}; results={}; diagnostics=[]
    # Previous matched predictions are verification targets, not inputs to workers.
    anchor={}
    with ProcessPoolExecutor(max_workers=workers,initializer=setup,initargs=(g,G,src)) as pool:
        for pop,e in WINDOWS:
            valid=study.common if pop=="intersection" else study.good[e]
            for k in range(1,6):
                tr,te,_=split(g,valid,k)
                key=(pop,e,k)
                y=study.mean[e+1,tr]-study.mean[e-1,tr]
                jobs[pool.submit(solve,(tr,te,y,choices[key]))]=(key,te)
        for fut in as_completed(jobs):
            key,te=jobs[fut]
            pop,e,k=key
            preds,neutral,diag=fut.result()
            target=study.mean[e+1,te]-study.mean[e-1,te]
            err=abs(preds-target[:,None])
            results[key]=(np.median(err,axis=0),np.mean(err,axis=0),np.median(abs(neutral-target)))
            for idx,n,a in zip(g.keys[te],neutral,preds[:,0],strict=True):
                anchor[(pop,e,k,idx)]=(n,a)
            diagnostics.append(dict(population=pop,epoch=f"t{e:02d}",fold=k,**diag))
            print(len(results),"/ 45",key,"lambda",diag["lam"],"active-set",diag["n_active_set"],
                  "newton",diag["n_newton"],"sec",round(diag["seconds"],2),flush=True)
    reference=prior/"predictions.csv"
    need(sha(reference.read_bytes())==checks["output_sha256"]["predictions.csv"],"reference drift")
    errors=[]
    for r in read(reference):
        got=anchor.pop((r["population"],int(r["epoch"][1:]),int(r["fold"]),r["pair_key"]))
        errors.append(abs(np.array(got)-np.array([float(r["background"]),float(r["matched"])])))
    need(not anchor and np.max(errors)<1e-5,"matched validation failure")
    output=tables(centres,results)
    output["diagnostics"]=sorted(diagnostics,key=lambda r:(r["population"],r["epoch"],r["fold"]))
    max_mib=memory_mib()+workers*max(r["worker_peak_mib"] for r in diagnostics)
    need(max_mib<3072,"total conservative memory bound exceeded")
    out.mkdir()
    for name,rows in output.items(): save_csv(out/(name+".csv"),rows)
    info=dict(source_hashes=inputs,protocol_sha256=sha((HERE/"SPATIAL_DESIGN.md").read_bytes()),
              code_sha256=sha((HERE/"spatial.py").read_bytes()),
              coordinates_sha256=sha((src/"configs/specificity.json").read_bytes()),
              background_tuning_sha256=FROZEN,rows={k:len(r) for k,r in output.items()},
              conditional_screen_and_decoy_fits=len(diagnostics)*729,neutral_fits=len(diagnostics),
              max_abs_anchor_error=np.max(errors,axis=0),
              max_relgrad=max(r["max_relgrad"] for r in diagnostics),
              n_exact_reduced_limit=sum(r["lam"]=="limit" for r in diagnostics),
              n_active_set=sum(r["n_active_set"] for r in diagnostics),
              n_full_newton=sum(r["n_newton"] for r in diagnostics),
              memory_upper_mib=max_mib,workers=workers,elapsed_seconds=time.perf_counter()-start,
              output_sha256={p.name:sha(p.read_bytes()) for p in sorted(out.glob("*.csv"))})
    save_json(out/"checks.json",info)
    print("PASS",info["rows"],info["max_abs_anchor_error"],info["elapsed_seconds"],flush=True)


if __name__=="__main__":
    par=argparse.ArgumentParser(description=__doc__)
    par.add_argument("--source",type=Path,default=SOURCE)
    par.add_argument("--prior",default="full")
    par.add_argument("--out",default="spatial")
    par.add_argument("--workers",type=int,default=2)
    a=par.parse_args()
    run(a.source.resolve(),(HERE/a.prior).resolve(),(HERE/a.out).resolve(),a.workers)
