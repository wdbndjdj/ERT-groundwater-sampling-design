"""Fixed nested four-by-five, electrode-clean Maryland comparison."""
from common import *
import argparse,time
from concurrent.futures import ProcessPoolExecutor
from ertstudy import load_pairs,linear,H,CFG
from specificity import ALT,CENTRE,shapes
from wet_controls import modes,RIDGE
HERE=Path(__file__).resolve().parent
TASKS=[('endpoints',e,k) for e in (3,9) for k in range(1,6)]+[('intersection',e,k) for e in CFG['bracketed'] for k in range(1,6)]

def bank():
    p=load_pairs();lt=linear(p)
    G=shapes(np.vstack([ALT,CENTRE]));U=modes()
    check(np.allclose(G[:,-1],U[:,2],atol=1e-12),'screen shape')
    G[:,-1]=U[:,2];U=U[:,:2]
    raw=p.rid[3];check(all(np.array_equal(p.rid[e],raw) for e in CFG['bracketed']),'order changed')
    x=(raw[:,0]-1285)/1285;z=(raw[:,1]-3872)/1302
    order=np.column_stack([x,z,x*x,z*z,x*z])
    design=Design(p.abmn,order,lt.S@U,lt.S@G,RIDGE*U.T@H@U,
        RIDGE*U.T@H@G,RIDGE*(G*(H@G)).sum(0),ALT,CENTRE,ALT[:,2]==CENTRE[2]).validate()
    valid={e:lt.ok&p.ok[e-1]&p.ok[e+1] for e in CFG['bracketed']}
    common=np.logical_and.reduce(list(valid.values()))
    check(int(common.sum())==1810,'common support')
    return p,design,valid,common
def block(p,d,valid,common,job):
    pop,e,k=job
    use=valid[e] if pop=='endpoints' else common
    return splits(d.q,p.folds['strict_fold'],k,use)
def init(d,output):
    global D,OUT
    D=d;OUT=output
def one(pack):
    job,training,testing,inner,train_y,repeat=pack
    pop,e,k=job
    name=f'{pop}_t{e:02d}_f{k}'
    obj=fit_nested(D,training,testing,inner,train_y)
    if repeat:
        label=np.full(len(D.q),np.nan);label[training]=train_y
        again=fit_nested(D,training,testing,inner,label[training])
        check(obj['pick']==again['pick'] and all(np.array_equal(obj[key],again[key]) for key in ('losses','pp','coef')),'masked repeat')
    np.savez_compressed(OUT/(name+'.npz'),tr=training,te=testing,loss=obj['losses'],retained=obj['keep'],physical=obj['coef'],
        candidate_pred=obj['pp'],**obj['pred'])
    print(name,'choice',obj['pick']['F'][0],'KKT',f"{obj['rel']:.2g}",flush=True)
    return {key:obj[key] for key in ('rel','nit','sets','pick','keep')}
def main(workers,pilot,geom):
    t=time.perf_counter()
    out=HERE/('pilot' if pilot else 'full');out.mkdir(parents=True,exist_ok=True)
    p,d,valid,common=bank()
    tasks=TASKS[:1] if pilot else TASKS
    packs=[];sizes=[]
    for job in tasks:
        pop,e,k=job;tr,te,inner=block(p,d,valid,common,job)
        for j,a,b in inner:sizes.append(dict(population=pop,epoch=f't{e:02d}',fold=k,ntr=len(tr),nte=len(te),inner=j,
            nfit=len(a),nval=len(b),outer_shared=0,inner_shared=0,tr_sha256=digest(tr),te_sha256=digest(te),inner_tr_sha256=digest(a),val_sha256=digest(b)))
        packs.append((job,tr,te,inner,p.mean[e+1,tr]-p.mean[e-1,tr],(k==1 and e in [3,9] and pop=='endpoints')))
    table(out/'support.csv',sizes)
    print('min/max size',{key:(min(r[key] for r in sizes),max(r[key] for r in sizes)) for key in ('ntr','nte','nfit','nval')},flush=True)
    if geom:return
    with ProcessPoolExecutor(max_workers=workers,initializer=init,initargs=(d,out)) as pool:
        data=list(pool.map(one,packs))
    # Only now reveal the outer-test responses. The packed worker inputs never contained them.
    checks=read(PREVIOUS/'docs/window_folds.csv')
    ref={(r['population'],r['epoch'],int(r['fold'])):r for r in checks if r['clock']=='unscaled'}
    fold_scores=[];selections=[];held=[];maxref=0.;parts={};maxit=max(o['nit'] for o in data)
    for pack,obj in zip(packs,data,strict=True):
        job,tr,te,inner,train_y,repeat=pack
        pop,e,k=job;ep=f't{e:02d}'
        meta=dict(population=pop,epoch=ep,fold=k);y=p.mean[e+1,te]-p.mean[e-1,te]
        name=f'{pop}_t{e:02d}_f{k}'
        parts.setdefault((pop,e),[]).extend(te.tolist())
        with np.load(out/(name+'.npz')) as a:
            check(np.array_equal(te,a['te']) and np.array_equal(tr,a['tr']),'disk split')
            mean=a['loss'].mean(0);pick=options(a['loss'],d);check(pick==obj['pick'],'selection drift')
            for m,idx in pick.items():
                z=a[m];v=scores(y,z)
                if m in ('B','K'):
                    rr=ref[pop,ep,k]
                    maxref=max(maxref,*(abs(float(rr[('base' if m=='B' else 'well')+'_'+term])-v[term]) for term in ('mdae','mae')))
                col=np.array([obj['keep'].index(j) for j in idx]);cc=a['physical'][:,col]
                centers=np.vstack((d.alt,d.known))
                xyz=centers[idx[0]] if len(idx)==1 and idx[0]>=0 else None
                fold_scores.append(dict(**meta,model=m,n_train=len(tr),**v,coef=float(cc[-1,0]) if xyz is not None else '',
                    single_x=xyz[0] if xyz is not None else '',single_y=xyz[1] if xyz is not None else '',single_depth=xyz[2] if xyz is not None else '',
                    distance_xy_m=np.linalg.norm(xyz[:2]-d.known[:2]) if xyz is not None else '',
                    idx0=';'.join(map(str,idx)),mean_inner_mdae=mean[idx[0]+1] if len(idx)==1 else ''))
            rank=np.argsort(mean[1:-1],kind='stable')
            chosen=centers[rank[0]]
            selections.append(dict(**meta,n_grid=len(rank),ix0=int(rank[0]),x=chosen[0],y=chosen[1],z=chosen[2],
                dist_xy_m=float(np.linalg.norm(chosen[:2]-d.known[:2])),dist_xyz_m=float(np.linalg.norm(chosen-d.known)),
                B=mean[0],K=mean[-1],F=mean[rank[0]+1],gap_2to1=mean[rank[1]+1]-mean[rank[0]+1],
                n_better_K=int(np.sum(mean[1:-1]<mean[-1])),top10=';'.join(map(str,rank[:10])),max_relgrad=obj['rel'],max_iterations=obj['nit'],repeat=int(repeat)))
            for i,j in enumerate(te):
                held.append(dict(**meta,row0=int(j),pair_key=p.keys[j],observed=y[i],**{m:float(a[m][i]) for m in pick}))
    check(maxref<1e-6,'old comparison mismatch')
    if not pilot:
        for (pop,e),ids in parts.items():
            check(np.array_equal(sorted(ids),np.flatnonzero(valid[e] if pop=='endpoints' else common)),'out-of-fold coverage')
    avg=aggregate(fold_scores,['population','epoch'])
    for r in avg:
        if r['model'] in ('K','F','M'):
            print(r['population'],r['epoch'],r['model'],f"{r['mdae']:.5f}",f"{r['gain_B_pct']:.2f}",f"{r['gain_F_pct']:.2f}")
    table(out/'means.csv',avg);table(out/'folds.csv',fold_scores);table(out/'choices.csv',selections);table(out/'predictions.csv',held)
    check(len(held)==len(set((v['population'],v['epoch'],v['pair_key']) for v in held)),'test duplicate')
    report(out/'checks.json',dict(outer=len(tasks),inner=len(sizes),candidate_count=len(d.alt),
      fits_inner=len(sizes)*(len(d.alt)+2),fits_outer=sum(len(r['keep']) for r in data),
      keys_scored=len(held),max_reference_error=maxref,max_iterations=maxit,max_relgrad=max(r['rel'] for r in data),
      repetitions=sum(int(a[-1]) for a in packs),electrode_overlap=0,outer_predictions_after_inner_selection=True,
      note='Inner and outer samples were disjoint within each evaluation, not independent across folds. Repeated pilots excluded from fit counts.'))
    print('OK',round(time.perf_counter()-t,1),'s',flush=True)
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--workers',type=int,default=4);ap.add_argument('--pilot',action='store_true')
    ap.add_argument('--geometry-only',action='store_true')
    ar=ap.parse_args();main(ar.workers,ar.pilot,ar.geometry_only)
