"""Transfer one location test to a cross-well doublet. No score-based windowing or tuning."""
from __future__ import annotations
from cape_data import *
from common import fit_many,scores,aggregate,huber,features
from concurrent.futures import ProcessPoolExecutor
import scipy.linalg as la

def move(day):
    return (min(12.,2.+1.9*max(day,0)),5.)
def augment(d,S,H,U,G,day,sd):
    loc=np.array([I,P,MLS,move(day)])
    _,g,_=phys(loc,sd=sd)
    x=Design(d.q,d.order,d.x,S@g,d.p,U.T@H@g/64.,(g*(H@g)).sum(0)/64.,loc,I,None)
    check(np.max(abs(x.z[:,0]-d.z[:,13]))<1.e-12,'K inconsistent')
    return x
def fixed_only(d,tr,te,y,idx):
    """No acquisition nuisance terms; physical precision remains identical."""
    res={}
    for m,i in idx.items():
        if i==-1:a=d.x;p=d.p
        else:
            a=np.column_stack((d.x,d.z[:,i]));p=la.block_diag(d.p,d.diag[i])
            p[:-1,-1]=p[-1,:-1]=d.cross[:,i]
        v,_=huber(a[tr],y,p);res[m]=a[te]@v
    return res
def nested(d,tr,te,inner,y):
    look=np.full(len(d.q),-1,dtype=int);look[tr]=np.arange(len(tr))
    check((look[te]==-1).all() and len(y)==len(tr) and np.isfinite(y).all(),'outer response')
    n=len(d.alt)
    val=np.full((len(tr),n),np.nan);maxrel=0.;maxnit=0
    foldmed=[]
    for gid,a,b in inner:
        check(np.min(look[a])>=0 and np.min(look[b])>=0,'outer leakage')
        target=look[b];check(np.isnan(val[target]).all(),'duplicate validation')
        p,_,rel,nit=fit_many(d,a,b,y[look[a]],range(n))
        val[target]=p
        foldmed.append(np.median(abs(p-y[target,None]),axis=0))
        maxrel=max(maxrel,rel);maxnit=max(maxnit,nit)
    check(np.isfinite(val).all(),'incomplete inner predictions')
    med=np.median(abs(val-y[:,None]),axis=0)
    rank=np.argsort(med,kind='stable')
    return rank,med,np.mean(foldmed,axis=0),maxrel,maxnit
def start(data,out,sd):
    global BANK,OUT,SD
    BANK=data;OUT=out;SD=sd
def fit(pack):
    meta,tr,te,inside,y,run_inner,repeat=pack
    d,S,H,U,G=BANK
    day=meta['day'];fn=meta['survey']+'_f'+str(meta['fold'])
    x=augment(d,S,H,U,G,day,SD)
    vals,coef,rel,nit=fit_many(x,tr,te,y,[-1,0,1,2,3])
    names=['B','K','pump','centre','flow']
    pred={z:vals[:,i] for i,z in enumerate(names)}
    pred.update(fixed_only(x,tr,te,y,{'raw_B':-1,'raw_K':0}))
    s=dict(**meta,ntr=len(tr),nte=len(te),n_inner=len(inside),maxrel=rel,maxnit=nit,
        x_flow=move(day)[0],known_coef=coef[-1,1],flow_coef=coef[-1,4])
    extra={}
    if run_inner:
        rank,med,means,rv,nv=nested(d,tr,te,inside,y)
        # Score the full dictionary on untouched outer keys only as a diagnostic,
        # after committing the selection. Never pick or refit from the outer scores.
        vv,b,rz,nz=fit_many(d,tr,te,y,range(len(d.alt)))
        check(np.max(abs(vv[:,13]-pred['K']))<1.e-8,'grid/fixed mismatch')
        j=int(rank[0]);j0=int(np.argmin(means))
        pred['F']=vv[:,j];pred['M']=vv[:,rank[:10]].mean(1);pred['F_equal']=vv[:,j0]
        s.update(ix0=j,x=float(d.alt[j,0]),y=float(d.alt[j,1]),f_coef=b[-1,j],inner_F=med[j],inner_K=med[13],
               gap_second=med[rank[1]]-med[j],inner_better_K=int(np.sum(med<med[13])),ix_equal=j0,
               dist_m=float(np.linalg.norm(d.alt[j]-np.array(I))),maxrel=max(rel,rv,rz),maxnit=max(nit,nv,nz))
        extra=dict(inner=med,inner_equal=means,ranking=rank,grid_coef=b,grid_pred=vv)
        if repeat:
            masked=np.full(len(d.q),np.nan);masked[tr]=y
            again=nested(d,tr,te,inside,masked[tr])
            check(np.array_equal(med,again[1]) and np.array_equal(rank,again[0]),'masked label test')
    np.savez_compressed(OUT/(fn+'.npz'),tr=tr,te=te,physical=coef,**extra,**pred)
    return s
def summarise(fields):
    """Equal wells within survey; equal surveys within date and then dates within phase."""
    def reduce(data,group):
        b={}
        for r in data:b.setdefault(tuple(r[g] for g in group),[]).append(r)
        out=[]
        for key,rows in b.items():
            stats={v:float(np.mean([r[v] for r in rows])) for v in ('mdae','mae','p90','rmse','bias')}
            out.append(dict(**dict(zip(group,key)),**stats,n_components=len(rows)))
        return out
    def compare(rows):
        out=[]
        for r in rows:
            group=[j for j in rows if all(j[k]==r[k] for k in ('phase','day','survey') if k in r)]
            b=next(j for j in group if j['model']=='B');f=next((j for j in group if j['model']=='F'),None)
            out.append(dict(**r,gain_B_pct=100*(1-r['mdae']/b['mdae']),
                gain_F_pct=100*(1-r['mdae']/f['mdae']) if f else '',
                over_F_in_B_points=100*(f['mdae']-r['mdae'])/b['mdae'] if f else '',
                delta_B=float(b['mdae']-r['mdae']),delta_F=float(f['mdae']-r['mdae']) if f else ''))
        return out
    a=reduce(fields,['survey','phase','day','flag','model'])
    dated=[];phases=[]
    for setname,sel in [('main',[r for r in a if not r['flag']]),('include_flags',a)]:
        b=reduce(sel,['phase','day','model']);c=reduce(b,['phase','model'])
        dated.extend(dict(series=setname,**r) for r in compare(b));phases.extend(dict(series=setname,**r) for r in compare(c))
    return compare(a),dated,phases
def main(workers,population,variant,sd,mode,pilot):
    t0=time.perf_counter()
    p=load();d,S,H,U,G,good=design(p,variant,sd)
    suffix=f'{population}_{variant}_{sd:g}_{mode}'
    out=HERE/('pilot' if pilot else 'runs')/suffix;out.mkdir(exist_ok=True,parents=True)
    queue=[];hold={}
    for t in p.targets:
        if pilot and t.meta['survey']!='t0716_1':continue
        use=(t.fixed if population=='fixed' else t.support)&good
        seen=np.zeros(len(use),int)
        for k in range(1,7):
            tr,te,inside=split(p,k,use)
            seen[te]+=1
            check(set(np.unique(p.wq[tr])).isdisjoint(np.unique(p.wq[te])),'well overlap')
            meta=dict(**t.meta,fold=k)
            replay=bool(t.meta['survey']=='t0716_1' and k==1)
            queue.append((meta,tr,te,inside,t.y[tr],mode=='nested',replay))
            hold[t.meta['survey'],k]=t.y[te]
        check(np.array_equal(seen,(use&p.cross).astype(int)),'cross-well coverage')
    print('Prepared',len(queue),'pairs',suffix,'inner groups',sum(len(v[3]) for v in queue),flush=True)
    data=[]
    with ProcessPoolExecutor(max_workers=workers,initializer=start,initargs=((d,S,H,U,G),out,sd)) as pool:
        for i,s in enumerate(pool.map(fit,queue)):
            data.append(s)
            if (i+1)%12==0:print('Committed',i+1,'splits in',round(time.perf_counter()-t0,1),'s',flush=True)
    # Scoring occurs only after all fitted predictions and choices have been saved.
    rows=[];ranks=[]
    for obj,job in zip(data,queue,strict=True):
        m,tr,te,_,_,inner,_=job;k=m['fold'];fn=m['survey']+'_f'+str(k)
        y=hold[m['survey'],k]
        with np.load(out/(fn+'.npz')) as saved:
            check(np.array_equal(tr,saved['tr']) and np.array_equal(te,saved['te']),'stored key alignment')
            for name in ['B','K','pump','centre','flow','raw_B','raw_K']+(['F','M','F_equal'] if inner else []):
                rows.append(dict(**m,model=name,n_train=len(tr),**scores(y,saved[name])))
            if inner:
                loss=np.median(abs(saved['grid_pred']-y[:,None]),axis=0)
                check(int(obj['ix0'])==int(np.argmin(saved['inner'])),'choice drift')
                ranks.append(dict(**m,K_mdae=loss[13],F_mdae=loss[int(obj['ix0'])],
                    better_K=int(np.sum(loss<loss[13])),better_F=int(np.sum(loss<loss[int(obj['ix0'])])),
                    x_F=obj['x'],y_F=obj['y']))
    survey,date,phase=summarise(rows)
    for fn,values in [('fits',data),('folds',rows),('surveys',survey),('dates',date),('phases',phase),('diagnostic_ranks',ranks)]:
        if values:table(out/(fn+'.csv'),values)
    for r in phase:
        if r['model'] in ('B','K','F','M','flow') and r['series']=='main':
            print(r['phase'],r['model'],f"{r['mdae']:.5f}",f"{r['gain_B_pct']:.2f}",flush=True)
    report(out/'checks.json',dict(population=population,variant=variant,sd=sd,mode=mode,outer=len(data),
          n_inner=sum(len(x[3]) for x in queue) if mode=='nested' else 0,
          n_inner_fits=len(ALT)*sum(len(x[3]) for x in queue) if mode=='nested' else 0,
          test_rows=sum(len(x[2]) for x in queue),max_inner_or_joint_relgrad=max(x['maxrel'] for x in data),
          maxiter=max(x['maxnit'] for x in data),well_overlap=0,electrode_overlap=0,
          masked_repeats=sum(int(x[-1]) for x in queue) if mode=='nested' else 0,
          phases='Days 0 to 2, 3 to 5, 6 onward; equal dates. Two flagged files set aside, but also scored.'))
    print('OK',suffix,round(time.perf_counter()-t0,2),'seconds',flush=True)
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--workers',type=int,default=4)
    ap.add_argument('--population',choices=['fixed','endpoint'],default='fixed')
    ap.add_argument('--variant',choices=['primary','pad','refined','water'],default='primary')
    ap.add_argument('--sd',type=float,default=1.25)
    ap.add_argument('--mode',choices=['nested','fixed'],default='nested')
    ap.add_argument('--pilot',action='store_true')
    main(**vars(ap.parse_args()))
