"""Read-only audit. Do not package raw/derived data. Output only aggregate diagnostics."""
from __future__ import annotations
from pathlib import Path
import os,sys,csv,gzip,json,math,hashlib,argparse
from collections import defaultdict,Counter
from zipfile import ZipFile
for v in ("MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","NUMEXPR_NUM_THREADS",
          "VECLIB_MAXIMUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[v]="1"
sys.dont_write_bytecode=True
import numpy as np
from scipy import sparse
def configure():
    global Q,MD,CAPE,EU,LAB,RUN,REPORT,worksheet,DC3D
    parser=argparse.ArgumentParser(description="Audit a completed local replay without modifying its inputs.")
    parser.add_argument("--root",type=Path,default=Path.cwd(),help="OUT/study/q1 (default: current directory)")
    parser.add_argument("--report-dir",type=Path,help="optional new reports outside both input trees; default: stdout only")
    opt=parser.parse_args()
    Q=opt.root.resolve()
    if Q.name!="q1" or Q.parent.name!="study" or not Q.is_dir():parser.error("expected OUT/study/q1")
    RUN=Q.parent.parent
    MD=Q.parent/"ert_stage2"
    CAPE=Q/"external_na"
    EU=Q/"external_eu/farum"
    LAB=RUN/"tank_private/q1/external_lab/tank"
    if not LAB.is_dir():parser.error("missing OUT/tank_private/q1/external_lab/tank")
    REPORT=opt.report_dir.resolve() if opt.report_dir else None
    if REPORT and any(REPORT.is_relative_to((RUN/x).resolve()) for x in ("study","tank_private")):
        parser.error("choose a report directory outside the input trees")
    if not __debug__:parser.error("do not disable source-reader assertions")
    sys.path[:0]=[str(MD),str(CAPE)]
    from biff8_read import worksheet
    from dc3d import DC3D
    return Q,MD,LAB
pinned={}
def check(ok,why):
    if not ok: raise ValueError(why)
def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()
def pin(p):
    key=p.relative_to(RUN).as_posix()
    if key not in pinned: pinned[key]=sha(p)
    return p
def recheck():
    for k,v in pinned.items():check(sha(RUN/k)==v,"Changed source "+k)
def emit(name,obj):
    payload=(json.dumps(obj,indent=2,sort_keys=True,allow_nan=False)+"\n").encode()
    if REPORT:
        REPORT.mkdir(parents=True,exist_ok=True)
        path=REPORT/name
        with path.open("xb") as f:f.write(payload)
        check(path.read_bytes()==payload and json.loads(payload)==obj,"Readback")
    print(name if REPORT else "in-memory "+name,"SHA256",hashlib.sha256(payload).hexdigest())
def read(p):
    with pin(p).open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))
def load(p):
    with np.load(pin(p),allow_pickle=False) as f:
        return {k:f[k] for k in f}
def geo(xyz,q,image=True):
    A,B,M,N=xyz[q.T]
    def ip(u,v):
        val=1/np.linalg.norm(u-v,axis=1)
        if image: val+=1/np.linalg.norm(u-v*[1,1,-1],axis=1)
        return val
    t=np.array([ip(A,M),ip(A,N),ip(B,M),ip(B,N)])
    net=np.array([1,-1,-1,1])@t
    return net/(4*np.pi),abs(net)/t.sum(0)
def oriented(q,reciprocal=True):
    a,b,m,n=q
    ab,mn=sorted([a,b]),sorted([m,n])
    s=1 if (a<b)==(m<n) else -1
    if reciprocal and ab>mn:ab,mn=mn,ab
    return tuple(ab+mn),s
def score(yhat,y,rec):
    a=abs(np.array(yhat)-np.array(y))
    keep=[np.median(a),np.mean(a),np.quantile(a,.9)]
    check(len(a)==int(rec["n"]),"Held group length")
    err=max(abs(v-float(rec[k])) for k,v in zip(("mdae","mae","p90"),keep))
    check(err<2.e-9,"Fold agreement")
    return float(err)
def ranks(geo_data,nblocks):
    z=geo_data
    g,c=geo(z["xyz"],z["q"])
    ok=(c>=.01)&(abs(z["raw"]/g-1)<=.25)
    check(np.array_equal(ok,z["ok"]) and np.max(abs(g-z["g"]))<1e-12
          and np.max(abs(c-z["cancel"]))<1e-12,"Half-space screen")
    check(z["S"].shape==(len(g),nblocks+1),"Exterior dimension")
    residual=float(np.max(abs(z["S"][ok].sum(1)+1)))
    check(residual<2e-7,"Uniform sign")
    return g,ok,residual
def maryland():
    src=MD/"data/raw"
    cfg=json.loads(pin(MD/"configs/study.json").read_bytes())
    xy=np.array([(float(r["x"]),float(r["y"])) for r in read(src/"ERI Electrode position.csv")])
    xy=np.round(xy-xy.min(0),3)
    xyz=np.column_stack((xy,np.zeros(len(xy))))
    f=read(MD/"results/mesh_filter.csv")
    keys=[r["pair_key"] for r in f]
    q=np.array([[int(k) for k in name.replace("|","-").split("-")] for name in keys])-1
    idx={tuple(t+1):j for j,t in enumerate(q)}
    g,c=geo(xyz,q)
    check(np.max(abs(g-[float(r["unit_halfspace"]) for r in f]))<1.e-10,"Surface geometry")
    def grow(x,factor,limit=20.):
        edges=[];total=0.
        while total<limit:
            total+=x;edges.append(total);x*=factor
        return np.array(edges)
    tail=grow(.6*1.6,1.6)
    def axis(x):
        n=math.ceil(np.ptp(x)/.6)+2
        core=np.linspace(-n*.3,n*.3,n+1)+(x.min()+x.max())/2
        return np.r_[core[0]-tail[::-1],core,core[-1]+tail]
    z=np.r_[0,grow(.3,1.35)]
    mesh=DC3D(axis(xy[:,0]),axis(xy[:,1]),z,xy,q)
    block=np.array([np.digitize(mesh.centers[:,j],cfg["block_"+t])-1 for j,t in enumerate("xyz")]).T
    inside=((block>=0)&(block<np.array([8,8,4]))).all(1)
    code=np.full(mesh.ncell,256)
    code[inside]=np.ravel_multi_index(block[inside].T,(8,8,4))
    check(len(np.unique(code))==257 and mesh.ncell==16302,"Maryland cell coverage")
    B=sparse.csr_matrix((np.ones(mesh.ncell),(np.arange(mesh.ncell),code)),shape=(mesh.ncell,257))
    r,J=mesh.forward(np.zeros(mesh.ncell),jac=True,basis=B,corrected=False)
    e=abs(r/g-1)
    ok=(e<=.25)&(c>=.01)
    check(np.array_equal(e<=.25,[int(v["kept_pde"]) for v in f]),"Maryland raw-grid threshold")
    residue=float(np.max(abs(J[ok].sum(1)/r[ok]+1)))
    check(residue<2e-7,"Maryland homogeneity")
    level={};qc={};has_negative=Counter()
    windows=cfg["bracketed"]
    for ep in sorted({x+t for x in windows for t in (-1,1)}):
        rec=read(src/f"t{ep:02d}.csv")
        groups=defaultdict(list)
        for item in rec:
            obs={k.strip():v.strip() for k,v in item.items() if k}
            ids=tuple(int(obs[f"Spa.{j}"]) for j in range(1,5))
            key,s=oriented(ids)
            if key not in idx:continue
            i=idx[key];voltage,current=float(obs["Vp"]),float(obs["In"])
            resistance=s*voltage/current if current else math.nan
            valid=(current>=1 and abs(voltage)>=1 and math.isfinite(resistance) and resistance*g[i]>0)
            groups[i].append((resistance,valid,tuple(sorted(ids[:2]))))
            if s<0:has_negative[i]+=1
        check(len(rec)==5174 and len(groups)==2347 and all(len(x)==2 and x[0][2]!=x[1][2] for x in groups.values()),"Maryland reciprocity")
        qc[ep]=ok&np.array([all(x[1] for x in groups[i]) for i in range(2347)])
        level[ep]=np.array([np.mean([100*math.log(abs(x[0])) for x in groups[i]]) if qc[ep][i] else np.nan for i in range(2347)])
    masks={e:qc[e-1]&qc[e+1] for e in windows}
    common=np.logical_and.reduce(list(masks.values()))
    check([int(masks[e].sum()) for e in [3,9]]==[1932,1947] and common.sum()==1810,"Maryland support")
    pred=read(Q/"challenge/full/predictions.csv")
    folds=read(Q/"challenge/full/folds.csv")
    resp=worst=0.;nfold=0
    for t in windows:
        m=[x for x in pred if x["population"]=="intersection" and x["epoch"]==f"t{t:02d}"]
        check({int(x["row0"]) for x in m}==set(np.flatnonzero(common)),"Maryland key order")
        for k in range(1,6):
            a=[x for x in m if x["fold"]==str(k)]
            ix=[int(x["row0"]) for x in a]
            y=level[t+1][ix]-level[t-1][ix]
            resp=max(resp,float(np.max(abs(y-[float(x["observed"]) for x in a]))))
            for r0 in folds:
                if r0["population"]=="intersection" and r0["epoch"]==f"t{t:02d}" and r0["fold"]==str(k) and r0["model"] in ("B","K","F"):
                    worst=max(worst,score([float(x[r0["model"]]) for x in a],y,r0))
                    nfold+=1
    check(resp<1e-9 and nfold==105,"Maryland contrasts")
    return dict(keys=len(q),common=int(common.sum()),endpoints=[1932,1947],raw_surveys=len(level),comparable_y=7*1810,
          reversed_in_common=sum(i in has_negative for i in np.flatnonzero(common)),folds=nfold,
          max_y_difference=resp,max_metric_difference=worst,uniform_sign_error=residue,
          cells=[int(k) for k in mesh.shape],depth_faces_m=z[:7].tolist(),
          nominal_boundaries_m=cfg["block_z"],
          assigned_faces_m=z[np.searchsorted((z[1:]+z[:-1])/2,cfg["block_z"])].tolist(),
          block_shape=[8,8,4],exterior=1)
def cape():
    op=load(Q/"cape/operators/primary.npz")
    g,ok,err=ranks(op,288)
    geometry=read(CAPE/"derived/geometry.csv")
    xyz=np.array([[float(t[k]) for k in ["x_m","y_m","depth_m"]] for t in read(CAPE/"derived/electrodes.csv")])
    check(np.array_equal(op["xyz"],xyz),"Cape electrodes")
    field=read(CAPE/"derived/resistance.csv")
    order=np.array([[int(r[k]) for k in "ABMN"] for r in geometry])
    raw=[oriented(t) for t in order]
    keys=np.array(sorted(set(k for k,s in raw)))
    check(np.array_equal(keys,op["q"]+1),"Cape operator columns")
    lookup={tuple(k):j for j,k in enumerate(keys)}
    ix=np.array([lookup[k] for k,s in raw])
    pol=np.array([s for _,s in raw]);count=np.bincount(ix)
    check(np.array_equal(ix,[int(r["key_id"])-1 for r in geometry]) and
          np.array_equal(pol,[int(r["polarity"]) for r in geometry]),"Cape reciprocal orientation")
    tag="t0716_1"
    bg="bg0711_0715"
    full=ok.copy();levels={}
    archive=pin(CAPE/"raw/ER_data_files.zip")
    with ZipFile(archive) as z:
        for s in read(CAPE/"derived/surveys.csv"):
            key=s["survey_id"]
            if key!=bg and (s["type"]!="monitor" or int(s["n_sign_mismatch"])>72 or s["equal_blocks"]): continue
            val=np.array([float(r[key]) for r in field])
            if key in (bg,tag):
                book=worksheet(z.read(s["zip_member"]))[1:]
                check(np.array_equal(val,[row[9] for row in book]) and np.array_equal(order,[row[2:9:2] for row in book]),"Cape raw XLS J and IDs")
            orient=val*pol
            bad=~np.isfinite(orient)|(orient*g[ix]<=0)
            full[np.unique(ix[bad])]=False
            if key in (bg,tag):
                levels[key]=np.bincount(ix,weights=np.log(np.where(bad,1,abs(orient))))*100/count
    check(full.sum()==3063 and np.array_equal(full,[int(r["common"]) for r in read(Q/"cape/eligibility/keys.csv")]),"Cape quality mask")
    y=levels[tag]-levels[bg]
    work=Q/"cape/runs/fixed_primary_1.25_nested"
    refs=read(work/"folds.csv");tested=[];worst=0.;nfold=0
    for j in range(1,7):
        with np.load(pin(work/f"{tag}_f{j}.npz")) as a:
            ix=a["te"]
            tested.extend(ix.tolist())
            for r in refs:
                if r["survey"]==tag and r["fold"]==str(j) and r["model"] in ("B","K"):
                    worst=max(worst,score(a[r["model"]],y[ix],r))
                    nfold+=1
    check(len(set(tested))==len(tested)==2336 and full[tested].all() and nfold==12,"Cape validation keys")
    return dict(keys=len(keys),common=int(full.sum()),between_holes=len(tested),raw_workbooks=2,folds=nfold,
             max_metric_difference=worst,uniform_sign_error=err,block_shape=[8,6,6],exterior=1,
             multiplicities={str(int(n)):int(np.sum(count==n)) for n in np.unique(count)})
def farum():
    op=load(Q/"farum_test/operators/primary.npz")
    g,ok,err=ranks(op,2145)
    rows=read(EU/"layout_support_audit.csv");meta=read(EU/"inputs.csv")
    ids=np.array([[int(k[t]) for t in "ABMN"] for k in rows])
    coords=read(EU/"electrodes.csv")
    lut={tuple(float(r[k]) for k in ("easting_m","northing_m","depth_m")):int(r["electrode_id"]) for r in coords}
    check(np.array_equal(op["active"][op["q"]]+1,ids),"Farum ID compression")
    xyz=np.array([[float(t[k]) for k in ["x_m","y_m","depth_m"]] for t in coords])
    check(np.array_equal(xyz[op["active"]],op["xyz"]),"Farum coordinate registration")
    free=geo(op["xyz"],op["q"],False)[0]
    manual=np.array([r["manual_window"]=="1" for r in rows])
    endpoints=np.array([[float(t[f"R{j}_ohm"]) for j in (3,4,8,9)] for t in rows])
    sign=np.all(endpoints*g[:,None]>0,1)
    common=manual&ok&sign
    cross=common&(np.ptp((ids-1)//32,axis=1)>0)
    check((manual.sum(),common.sum(),cross.sum())==(1109,1068,943),"Farum support")
    # Reopen each line only once, aligning by actual TX2 line, never row position across files.
    swapped=0;ns=0
    with ZipFile(pin(EU/"selected_tx2.zip")) as z:
        for m in meta:
            line=m["line"];round_id=int(m["round"])
            if line not in ("TZ","NS") or round_id not in (3,4,8,9):continue
            data=z.read(m["member"])
            check(hashlib.sha256(data).hexdigest()==m["sha256"],"TX2 member fingerprint")
            lines=data.decode("ascii").splitlines()
            for i in np.flatnonzero(manual):
                r=rows[i]
                if line!=r["line"]:continue
                tok=lines[int(r[f"R{round_id}_tx2_line"])-1].split()
                vals=[float(x) for x in tok[:25]]
                raw_ids=[lut[(min(vals[8+k],vals[12+k]),max(vals[8+k],vals[12+k]),-vals[4+k])] for k in range(4)]
                key,s=oriented(raw_ids,False)
                swapped+=int(s<0)
                check(np.array_equal(key,ids[i]) and len(tok)==35+4*vals[24],"Farum TX2 order")
                check(1<=vals[21]<=1000 and vals[23]==0 and float(tok[-8])!=0,"Farum DC flag and current")
                check(vals[20]*s==float(r[f"R{round_id}_ohm"]) and vals[20]*s*free[i]>0,"Farum resistance")
                ns+=1
    check(ns==1109*4,"TX2 endpoint coverage")
    preds=read(Q/"farum_test/results/predictions.csv")
    folds=read(Q/"farum_test/results/folds.csv")
    resp=worst=0.;nfold=0
    for u in range(2):
        tag="F"+str(u+1)
        trial=[r for r in preds if r["variant"]=="main" and r["event"]==tag]
        check({int(r["row"]) for r in trial}==set(np.flatnonzero(cross)),"Farum prediction set")
        for r in folds:
            if r["variant"]!="main" or r["event"]!=tag or r["model"] not in ("B","F","L1D1","L2D2"):continue
            a=[s for s in trial if s["fold"]==r["fold"]]
            A=endpoints[[int(s["row"]) for s in a],2*u:2*u+2]
            y=(np.log(abs(A[:,1]))-np.log(abs(A[:,0])))*100
            resp=max(resp,float(np.max(abs(y-[float(s["obs"]) for s in a]))))
            worst=max(worst,score([float(s[r["model"]]) for s in a],y,r))
            nfold+=1
    check(resp<1.e-9 and nfold==48,"Farum fold count")
    return dict(keys=len(ids),manual=int(manual.sum()),common=int(common.sum()),between_holes=int(cross.sum()),
            records_checked=ns,canonical_sign_reversals=swapped,manual_sign_disagreements=int((manual&~sign).sum()),
            max_metric_difference=worst,max_y_difference=resp,folds=nfold,
            uniform_sign_error=err,block_shape=[15,13,11],exterior=1)
def tank():
    d=LAB/"derived"
    op=load(LAB/"physics/solid.npz")
    seq=[r for r in read(d/"sequence.csv") if r["kind"]=="surface"]
    contacts=[int(r["electrode"]) for r in read(d/"electrodes.csv") if r["kind"]=="surface"]
    ids=np.array([[contacts.index(int(r[k])) for k in "abmn"] for r in seq])
    check(np.array_equal(ids,op["q"]) and np.array_equal(op["seq"],[int(r["seq"]) for r in seq]),"Tank surface IDs")
    ok=np.ones(len(seq),bool);worst=0.
    for r,J in [(op["R"],op["J"]),(op["Rf"],op["Jf"])]:
        check(J.shape==(153,960),"Tank latent blocks")
        ok&=(abs(r)>=.001*np.median(abs(r)))&(abs(r)>=.01*np.sum(abs(J),axis=1))
        worst=max(worst,float(np.max(abs(J.sum(1)/r+1))))
    ok&=(op["R"]*op["Rf"]>0)&(abs(op["R"]/op["Rf"]-1)<=.25)
    check(ok.all() and np.array_equal(ok,op["eligible"]) and worst<2e-7,"Tank cancellation and sign test")
    obs=load(d/"observations.npz")
    I=obs["current_ma"];V=obs["voltage_mv"];T=obs["relative_s"]
    resistance=np.divide(V,I,out=np.full_like(V,np.nan,dtype=float),where=I!=0)
    check(np.array_equal(resistance,obs["resistance_ohm"],equal_nan=True),"Tank V/I")
    check((I==0).sum()==1,"Single zero current")
    spot={int(next(v["seq"] for v in seq if v["line"]==line)) for line in "ABD"}
    observed=0
    with gzip.open(pin(d/"observations.csv.gz"),"rt",encoding="utf-8-sig",newline="") as f:
        for r in csv.DictReader(f):
            k=int(r["seq"])
            if k not in spot:continue
            i=int(r["scan"])-1
            check(float(r["Vp_mV"])==V[i,k-1] and float(r["In_mA"])==I[i,k-1],"Tank long-form V/I")
            observed+=1
    check(observed==1796*3,"Tank column coverage")
    R=resistance[:,op["seq"]-1]
    valid=np.isfinite(R)&(R*op["R"]>0)
    stable=((T[:,0]>=0)&(T[:,-1]<72*3600))|(T[:,0]>=72*3600)
    bins=T[:,82]//43200+1
    check(stable.sum()==1695 and (T[:,-1]<0).sum()==99,"Tank bin assignment")
    logs=100*np.log(np.where(valid,abs(R),1.))
    def median(ix):
        use=valid[ix]
        ok[:]&=use.mean(0)>=.8
        select=np.where(use,logs[ix],np.nan)
        return np.nanmedian(select,axis=0)
    reference=median(np.arange(99))
    y=[median(np.arange(50,99))-median(np.arange(49))]
    for j in range(1,26):
        y.append(median(stable&(bins==j))-reference)
    check(ok.sum()==148 and np.array_equal(ok,[x["main"]=="1" for x in read(LAB/"comparison/eligibility.csv")]),"Common tank endpoints")
    folds=read(LAB/"comparison/folds.csv")
    metric=0.;n=0
    with np.load(pin(LAB/"comparison/sealed_predictions.npz")) as a:
        for row in read(LAB/"comparison/prediction_index.csv"):
            if row["setting"]!="main":continue
            k=row["test"];j=int(row["bin"]);name=f"{int(row['id']):03d}_"
            ix=a[name+"idx"]
            check(np.array_equal(ix,np.flatnonzero(ok&(op["line"]=="ABCD".index(k)))),"Tank test line")
            for rec in folds:
                m=rec["model"]
                if rec["test"]!=k or int(rec["bin"])!=j or rec["setting"]!="main" or m not in ("B","K","F"):continue
                metric=max(metric,score(a[name+m],y[j][ix],rec));n+=1
    check(n==312,"Tank clock-folds")
    return dict(nominal_surface=len(seq),valid=int(ok.sum()),n_voltage_current=int(V.size),
       long_form_spots=3,zero_current=int((I==0).sum()),inconsistent_or_missing=int((~valid).sum()),
       folds=n,max_metric_difference=metric,uniform_sign_error=worst,block_shape=[20,12,4],exterior=0)

if __name__=="__main__":
    configure()
    for path in [MD/"dc3d.py",MD/"ertstudy.py",CAPE/"biff8_read.py",
        Q/"challenge/maryland.py",Q/"cape/cape_data.py",Q/"farum_test/compare.py",
        LAB/"bounded.py",LAB/"compare.py",LAB/"readback.py"]:
        pin(path)
    report={}
    for fn in (maryland,cape,farum,tank):
        report[fn.__name__]=fn()
        print(fn.__name__,json.dumps(report[fn.__name__]),flush=True)
    recheck()
    for k,d in [("metrics.json",report),("inputs.json",pinned)]:
        emit(k,d)
