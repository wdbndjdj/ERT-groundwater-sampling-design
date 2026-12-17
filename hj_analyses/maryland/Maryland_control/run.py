"""Crossed location/depth controls, single worker. See README.md."""
from pathlib import Path
import argparse, hashlib, json, csv, os, sys, subprocess, dataclasses
for v in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[v]='1'
sys.dont_write_bytecode=True

def require(ok,msg):
    if not ok: raise ValueError(msg)

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--release',type=Path,required=True,help='Unpacked WH_Reproduction with q1/')
    ap.add_argument('--out',type=Path,required=True,help='New output directory')
    ap.add_argument('--cache',action='store_true',help='Read existing released rebuild and 45 verified folds in --release')
    args=ap.parse_args()
    src=args.release.resolve()
    out=args.out.resolve()
    out.mkdir(parents=True,exist_ok=False)
    rule=src/'q1/bridge_md/release'
    require(sha(rule/'allowlist.csv')=='c3600298515d216c0a003dfba1cf8bb1f43d5fb25d5ef4ffb667a2dbfc1d70f2','Release inventory')
    with (rule/'allowlist.csv').open(encoding='utf8') as f:
        for row in csv.DictReader(f):
            require(sha(src/row['release_path'])==row['sha256'],row['release_path'])
    if args.cache:
        root=src
    else:
        root=out/'staged'
        def run(cwd,*cmd):
            subprocess.run([sys.executable,'-B',*cmd],cwd=cwd,check=True)
        run(src,'q1/bridge_md/release/run_maryland.py','--stage-only','--out',str(root))
        run(root,'q1/bridge_md/rebuild.py','--out','ert_stage2','--report','reconstruction.json')
        run(root,'q1/challenge/maryland.py','--workers','1')
    with (root/'q1/bridge_md/inventory.csv').open(encoding='utf8') as f:
        for r in csv.DictReader(f):
            require(sha(root/'ert_stage2'/r['path'])==r['release_sha256'],r['path'])
    ref=json.loads((rule/'reference.json').read_bytes())
    matched=0
    for name,obj in ref.items():
        if name.startswith('q1/challenge/full/'):
            b=(root/name).read_bytes()
            if not name.endswith('.npz'): b=b.replace(b'\r\n',b'\n')
            require(hashlib.sha256(b).hexdigest()==obj.get('sha256_lf',obj.get('sha256')),name)
            matched+=1
    require(matched==51,'released challenge fingerprints')
    sys.path.insert(0,str(root/'q1/challenge'))
    import maryland as md, common as cm
    import numpy as np
    ORIGINAL_ALT = md.ALT.copy()
    checks={'baseline_fingerprints':matched,'source_inventory':46,'outer_jobs':0,'inner_groups':0,'extra_inner_fits':0,'extra_outer_fits':0,'cache_jobs':0,'max_new_gradient':0.}
    p,d,valid,common=md.bank()
    uniq=np.unique(d.alt[:,2])
    # Candidate order is the released 728 grid followed by the surveyed XY at
    # the measured depth and then its three other prescribed depths.
    extras=np.array([[*d.known[:2],z] for z in uniq if z!=d.known[2]])
    coords=np.vstack([d.alt,d.known,extras])
    require(coords.shape==(732,3) and len(np.unique(coords,axis=0))==732,'candidate identities')
    # Reuse the exact K column (index 728) also in searches. Append only new depths.
    g=md.shapes(extras)
    U=md.modes()[:,:2]
    sens=md.linear(p).S
    # fit_many uses each integer directly as a design-column index.
    # Keep every released column intact. Index 728 is already K.
    extended=dataclasses.replace(d,z=np.column_stack([d.z,sens@g]),
             cross=np.column_stack([d.cross,md.RIDGE*U.T@md.H@g]),
             diag=np.r_[d.diag,md.RIDGE*(g*(md.H@g)).sum(0)])
    require(extended.z.shape[1]==732 and np.array_equal(extended.z[:,728],d.z[:,-1]),'K index')
    grid=np.arange(732)
    fixed_orig=np.flatnonzero(np.isclose(ORIGINAL_ALT[:,2],d.known[2]))
    # 182 is the original fixed-depth grid.  183 appends the surveyed XY at
    # the measured depth exactly once.  In the 732 array this is candidate 728
    # because the known-depth point is inserted before the three other depths.
    sets={728:grid[:728],732:grid,182:fixed_orig,183:np.r_[fixed_orig,728]}
    require(all(len(idx)==n for n,idx in sets.items()),'search size')
    released=root/'q1/challenge/full'
    baserows={(r['population'],r['epoch'],int(r['fold']),r['model']):r for r in cm.read(released/'folds.csv')}
    splitrows={(r['population'],r['epoch'],int(r['fold']),int(r['inner'])):r for r in cm.read(released/'support.csv')}
    def fit(tr,te,inner,y,cached):
        # No held-out observation vector is passed into this function.
        lookup=np.full(len(d.q),-1,dtype=int)
        lookup[tr]=np.arange(len(tr))
        require(len(y)==len(tr) and (lookup[te]==-1).all(),'label separation')
        old=0 if cached is None else 729
        loss=np.empty((4,732))
        pp={}
        if cached is not None:
            require(np.array_equal(cached['tr'],tr) and np.array_equal(cached['te'],te),'original partition')
            loss[:,:old]=cached['loss'][:,1:]
            pp=dict(zip(cached['retained'],cached['candidate_pred'].T))
            checks['cache_jobs']+=1
        for i,(_,a,b) in enumerate(inner):
            require(min(lookup[a].min(),lookup[b].min())>=0,'inner labels')
            pred,_,rel,_=cm.fit_many(extended,a,b,y[lookup[a]],range(old,732))
            loss[i,old:]=np.median(abs(pred-y[lookup[b],None]),axis=0)
            checks['extra_inner_fits']+=732-old
            checks['max_new_gradient']=max(checks['max_new_gradient'],float(rel))
        mean=loss.mean(axis=0)
        require(np.isfinite(mean).all(),'inner loss')
        ranks={n:ids[np.argsort(mean[ids],kind='stable')] for n,ids in sets.items()}
        picked=sorted({728}|{int(r[0]) for r in ranks.values()})
        need=[k for k in picked if k not in pp]
        if need:
            res,_,rel,_=cm.fit_many(extended,tr,te,y,need)
            pp.update(zip(need,res.T))
            checks['extra_outer_fits']+=len(need)
            checks['max_new_gradient']=max(checks['max_new_gradient'],float(rel))
        if cached is not None:
            for n,name in ((728,'F'),(182,'Z')):
                require(np.array_equal(pp[ranks[n][0]],cached[name]),name+' mismatch')
            require(np.array_equal(pp[728],cached['K']),'K mismatch')
        return loss,mean,ranks,pp
    folds=[]; summaries=[]; support=[]; losses=[]; obs=[]; predictions=[]; ids=[]
    for pop in ('intersection','endpoints'):
        for e in md.CFG['bracketed']:
            ep=f't{e:02d}'
            acc={n:[] for n in sets}
            seen=[]
            for k in range(1,6):
                tr,te,inner=md.block(p,d,valid,common,(pop,e,k))
                meta={'support':pop,'epoch':ep,'fold':k}
                cache=(pop,e,k) in md.TASKS
                for j,a,b in inner:
                    h=[cm.digest(x) for x in (tr,te,a,b)]
                    if cache:
                        row=splitrows[pop,ep,k,j]
                        require(h==[row[q] for q in ('tr_sha256','te_sha256','inner_tr_sha256','val_sha256')],'split masks')
                    support.append(dict(**meta,inner=j,ntr=len(tr),nte=len(te),nfit=len(a),nval=len(b),tr=h[0],te=h[1],fit=h[2],val=h[3]))
                yt=p.mean[e+1,tr]-p.mean[e-1,tr]
                if cache:
                    with np.load(released/f'{pop}_{ep}_f{k}.npz') as saved:
                        loss,mean,ranks,pp=fit(tr,te,inner,yt,saved)
                else:
                    loss,mean,ranks,pp=fit(tr,te,inner,yt,None)
                y=p.mean[e+1,te]-p.mean[e-1,te]
                seen.extend(te.tolist())
                rk=cm.scores(y,pp[728])['mdae']
                if cache: require(rk==float(baserows[pop,ep,k,'K']['mdae']),'K score')
                predictions.append(np.stack([pp[728]]+[pp[r[0]] for r in ranks.values()]).T)
                obs.append(y); ids.append(te); losses.append(loss)
                checks['outer_jobs']+=1
                checks['inner_groups']+=len(inner)
                for n,rank in ranks.items():
                    j=int(rank[0])
                    rf=cm.scores(y,pp[j])['mdae']
                    if cache and n in (728,182):
                        orig=baserows[pop,ep,k,'F' if n==728 else 'Z']
                        require(rf==float(orig['mdae']) and j==int(orig['idx0']),'search score')
                    line=dict(**meta,n=n,n_test=len(te),winner=j,x=coords[j,0],y=coords[j,1],depth=coords[j,2],
                              chose_xy=int(j>=728),chose_K=int(j==728),rank_K=int(np.where(rank==728)[0][0]+1) if 728 in rank else '',
                              gap=mean[rank[1]]-mean[j],near_min=int((mean[rank]<=mean[j]+1e-10).sum()),
                              K=rk,F=rf,delta=rf-rk)
                    folds.append(line); acc[n].append(line)
            mask=common if pop=='intersection' else valid[e]
            require(np.array_equal(sorted(seen),np.flatnonzero(mask)),'test coverage')
            summ=dict(support=pop,epoch=ep,rows=len(seen),K=np.mean([r['K'] for r in acc[728]]))
            for n,rr in acc.items():
                rf=np.mean([r['F'] for r in rr])
                summ[f'F{n}']=rf
                summ[f'gain{n}_pct']=100*(rf-summ['K'])/rf
                summ[f'K_win{n}']=sum(r['delta']>1e-10 for r in rr)
                summ[f'tie{n}']=sum(abs(r['delta'])<=1e-10 for r in rr)
                summ[f'XY{n}']=sum(r['chose_xy'] for r in rr)
            summaries.append(summ)
            cm.table(out/'summary.csv',summaries); cm.table(out/'folds.csv',folds)
            print(pop,ep,len(seen),*[f"{summ[f'gain{n}_pct']:.5f}" for n in sets],flush=True)
    cm.table(out/'splits.csv',support)
    np.savez_compressed(out/'audit_arrays.npz',coord=coords,loss=np.stack(losses),test_row=np.concatenate(ids),
                        truth=np.concatenate(obs),pred=np.vstack(predictions),lengths=np.array(list(map(len,ids))))
    checks.update(test_total=sum(map(len,ids)),min_gap=float(min(r['gap'] for r in folds)),
                  inner_tied_minima=sum(r['near_min']>1 for r in folds),order=['K','728','732','182','183'])
    cm.report(out/'checks.json',checks)
    print(checks)
if __name__=='__main__': main()
