"""Protocol-locked three-source surface comparison. No fluid sample or buried outcome is read here."""
from __future__ import annotations
import argparse
from collections import Counter
import json
import sys
import time

from bounded import HERE, DATA, PHYS, OUT as OP, PIN, DIMS, EDGES, PARAM, check, geometry, sha, verify, table, save, putcsv, np

sys.path.insert(0,str(PHYS))
sys.path.insert(0,str(HERE.parents[1]/'challenge'))
import common as c
from buried import gauss_avg, precision
from wet_controls import DELTA, RIDGE

OUT = HERE/'comparison'
FOLDS = 'ABCD'
CONTROL, N_PERIODS = 0,25
K = 120
GRID = list(range(118))
FIXED = {'B':[-1], 'K':[K], 'line_B':[118], 'mirror':[119]}
SHARED = ('B','K','F','M','add_K','line_B','mirror')
METRICS = ('mdae','mae','p90','rmse','bias')
PHASES = ('pre_control','on','off_early','off_late','off_all')


def phase(bin_id):
    return 'pre_control' if bin_id==0 else 'on' if bin_id<=6 else 'off_early' if bin_id<=12 else 'off_late'


def phase_ids(label):
    return [p for p in range(26) if phase(p)==label or (label=='off_all' and p>6)]


def operators(xyz,q,seq,line):
    a=json.loads((OP/'audit.json').read_text(encoding='utf8'))
    check(a['protocol']==PIN and a['source_sha256']==sha(HERE/'bounded.py'),'solver cache provenance')
    d={}
    for mode in ['solid','plain']:
        p=OP/(mode+'.npz')
        check(a[mode]['npz_sha256']==sha(p),'solver cache mismatch')
        with np.load(p,allow_pickle=False) as arr:
            for col,v in [('q',q),('seq',seq),('line',line)]:
                check(np.array_equal(arr[col],v),'operator ordering')
            d[mode]={x:arr[x] for x in arr.files}
    return d


def chronology(op,seq,line):
    verify('observations.npz','scans.csv')
    with np.load(DATA/'observations.npz',allow_pickle=False) as inp:
        r=inp['resistance_ohm'][:,seq-1]
        times=inp['relative_s']
    check(r.shape==(1796,153) and times.shape==(1796,165),'survey dimensions')
    timespan=table('scans.csv')
    check(np.array_equal(times[:,82],np.array([int(x['mid_s']) for x in timespan])),'midpoint')
    phases=np.array([x['phase'] for x in timespan])
    complete=(phases=='injection')|(phases=='post')
    check(np.array_equal(np.flatnonzero(~complete & (phases!='pre'))+1,[100,513]),'not straddling')
    good=np.isfinite(r)&(r*op['solid']['R'][None,:]>0)
    with np.errstate(invalid='ignore',divide='ignore'):
        logR=np.where(good,100*np.log(abs(r)),np.nan)
    diagnostics=[]
    def med(indices,tag):
        n=len(indices)
        check(n>0,'empty time bin')
        use=good[indices].sum(0)*5>=4*n
        a=np.full(r.shape[1],np.nan)
        a[use]=np.nanmedian(logR[np.ix_(indices,use)],axis=0)
        diagnostics.append(dict(endpoint=tag,scans=n,first_scan=int(indices.min()+1),
            last_scan=int(indices.max()+1),first_mid_s=int(times[indices[0],82]),
            last_mid_s=int(times[indices[-1],82]),invalid_readings=int((~good[indices]).sum()),
            **{f'n_{v}':int(np.sum(use&(line==j))) for j,v in enumerate(FOLDS)}))
        return a
    pre=np.flatnonzero(phases=='pre')
    check(np.array_equal(pre,np.arange(99)),'pre scans')
    ref=med(pre,'reference')
    early=med(pre[:49],'early_pre')
    late=med(pre[-49:],'late_pre')
    y=[late-early]
    taken=[]
    for k in range(N_PERIODS):
        scans=np.flatnonzero(complete&(times[:,82]//43200==k))
        taken.extend(scans)
        y.append(med(scans,f'bin_{k+1:02d}')-ref)
    check(np.array_equal(taken,np.flatnonzero(complete)) and len(taken)==1695,'temporal coverage')
    Y=np.vstack(y)
    common=np.isfinite(Y).all(0)
    geo=op['solid']['eligible']
    primary=common&geo
    both=primary&op['plain']['eligible']&(op['plain']['R']*op['solid']['R']>0)
    eligibility=[]
    for i,j in enumerate(seq):
        eligibility.append(dict(seq=int(j),line=FOLDS[line[i]],geometry=int(geo[i]),
            valid_baseline=int(np.isfinite(ref[i])),valid_pre_control=int(np.isfinite(Y[0,i])),
            valid_injection_bins=int(np.isfinite(Y[1:7,i]).sum()),
            valid_washout_bins=int(np.isfinite(Y[7:,i]).sum()),
            invalid_readings=int((~good[:,i]).sum()),main=int(primary[i]),both=int(both[i])))
    putcsv(OUT/'eligibility.csv',eligibility)
    putcsv(OUT/'time_support.csv',diagnostics)
    audit={'sign_or_finite_failures_all_surface':int((~good).sum()),'used_complete_scans':len(taken),
           'times_exhaustive':True,'excluded_straddlers':[100,513],'bins':N_PERIODS,
           'available':np.bincount(line,minlength=4),'geometry':np.bincount(line[geo],minlength=4),
           'common_support':np.bincount(line[primary],minlength=4),
           'both_support':np.bincount(line[both],minlength=4)}
    save(OUT/'support.json',audit)
    print('temporal QC',audit,flush=True)
    check(audit['common_support'].min()>=5 and audit['both_support'].min()>=5,'insufficient coverage')
    return Y,primary,both


def bank(barriers):
    verify('sources.csv')
    sources=table('sources.csv')
    check(np.allclose(sorted(float(s['y_m']) for s in sources),[.815,1.215,1.625]) and
          all(float(s['x_m'])==.495 and float(s['water_table_approx_depth_m'])==.08 for s in sources),'source')
    offsets=[-.400,0.,.410]
    xy=[(ix/5,iy/5) for ix in range(1,21) for iy in range(3,10)
        if not any(x0<=ix/5<=x1 and y0<=iy/5+dy<=y1 for x0,x1,y0,y1 in barriers for dy in offsets)]
    check(len(xy)==118,'grid size')
    candidates=np.array(xy+[(2.0955,1.215),(3.7976,1.215),(.495,1.215)])
    for xx,yy in candidates:
        check(not any(x0<=xx<=x1 and y0<=yy+dy<=y1 for x0,x1,y0,y1 in barriers for dy in offsets),'in barrier')
    x,y,z=EDGES
    gx=gauss_avg(x,candidates[:,0],.20)
    gy=sum(gauss_avg(y,candidates[:,1]+dy,.20) for dy in offsets)
    gz=gauss_avg(z,.08,.06)[:,0]
    G=np.einsum('ia,ja,k->ijka',gx,gy,gz).reshape(np.prod(PARAM),len(candidates))
    H=precision(EDGES)[:-1,:-1]
    U=np.column_stack((np.ones(len(H)),np.tile([1.,0.,0.,0.],PARAM[0]*PARAM[1])))
    check(DELTA==1.5 and RIDGE==1/64 and len(H)==960,'reference prior')
    return U,G,H,candidates


def design(q,seq,op,U,G,H,candidates,fine=False):
    r=op['Rf'] if fine else op['R']
    jac=op['Jf'] if fine else op['J']
    S=np.divide(jac,r[:,None],out=np.zeros_like(jac),where=op['eligible'][:,None])
    check(abs(S[op['eligible']].sum(1)+1).max()<2e-7,'signed derivative')
    u=(seq-83.)/82.
    d=c.Design(q,np.c_[u,u*u],S@U,S@G,RIDGE*U.T@H@U,RIDGE*U.T@H@G,
               RIDGE*(G*(H@G)).sum(0),candidates[:-1],candidates[-1],np.ones(len(candidates)-1,bool))
    return d.validate()


def split_records(q,line,mask):
    records=[]
    splits=[]
    for k in range(4):
        tr,te,inner=c.splits(q,line,k,mask)
        splits.append((tr,te,inner))
        for j,it,iv in inner:
            records.append(dict(outer=FOLDS[k],inner=FOLDS[j],n_train=len(tr),n_test=len(te),
                n_fit=len(it),n_validation=len(iv),outer_shared=int(len(np.intersect1d(q[tr],q[te]))),
                inner_shared=int(len(np.intersect1d(q[it],q[iv]))),train_hash=c.digest(tr),test_hash=c.digest(te),
                fit_hash=c.digest(it),validation_hash=c.digest(iv)))
    check(np.array_equal(np.sort(np.concatenate([te for tr,te,inn in splits])),np.flatnonzero(mask)),'outer coverage')
    return splits,records


def no_nuisance(d,tr,te,y):
    c.guard(d.q,tr,te)
    X=np.column_stack([d.x,d.z[:,K]])
    H=np.block([[d.p,d.cross[:,K:K+1]],[d.cross[:,K:K+1].T,np.array([[d.diag[K]]])]])
    V=np.zeros((3,2))
    rel=0.;nit=0
    for j in (0,1):
        v,diag=c.huber(X[tr,:2+j],y,H[:2+j,:2+j])
        V[:2+j,j]=v
        rel=max(rel,diag['relative_grad_inf'])
        nit=max(nit,diag['iterations'])
    return X[te]@V,V,rel,nit


def fit(d,tr,te,inner,y_train,rule):
    """No test responses, raw measurements or fluid data supplied to selection."""
    check(len(tr)==len(y_train) and np.isfinite(y_train).all(),'packed labels')
    c.guard(d.q,tr,te)
    choice={k:v for k,v in FIXED.items() if rule in ('nested','direction') or k in ('B','K')}
    errs=[]
    rel=0.;nit=0
    num=0
    if rule=='nested':
        lookup=np.full(len(d.q),-1,dtype=int)
        lookup[tr]=np.arange(len(tr))
        check((lookup[te]==-1).all(),'outer leakage')
        ids=GRID+[K]
        for j,it,iv in inner:
            check(min(lookup[it].min(),lookup[iv].min())>=0,'outside packed labels')
            pred,_,r,n=c.fit_many(d,it,iv,y_train[lookup[it]],ids)
            errs.append(np.median(abs(pred-y_train[lookup[iv],None]),axis=0))
            rel=max(rel,r);nit=max(nit,n);num+=len(ids)
        mean=np.mean(errs,axis=0)
        rank=np.argsort(mean[:-1],kind='stable')
        check(len(rank)==118 and np.isfinite(mean).all(),'inner errors')
        choice.update(F=[int(rank[0])],M=rank[:10].tolist(),add_K=[ids[int(np.argmin(mean))]])
    selected=sorted({j for indices in choice.values() for j in indices})
    if rule=='no_nuisance':
        check(selected==[-1,K],'fixed columns')
        p,v,r,n=no_nuisance(d,tr,te,y_train)
    else:
        p,v,r,n=c.fit_many(d,tr,te,y_train,selected)
    rel=max(rel,r);nit=max(nit,n);num+=len(selected)
    check(np.isfinite(p).all() and rel<1e-8,'fit convergence')
    yhat={name:p[:,[selected.index(i) for i in idx]].mean(1) for name,idx in choice.items()}
    coefs={name:v[:,selected.index(idx[0])] for name,idx in choice.items() if len(idx)==1}
    return dict(pred=yhat,coefs=coefs,pick=choice,relative_grad=rel,iterations=nit,
                nfits=num,losses=np.asarray(errs))


def save_predictions(out,records):
    """Serialize a complete prediction-only stage before evaluating held-out responses."""
    n=len(records)
    check(n>0,'empty predictions')
    content={}
    for j,(meta,s,_,te,obj) in enumerate(records):
        base=f'{j:03d}_'
        content[base+'idx']=te
        for name,p in obj['pred'].items(): content[base+name]=p
        if len(obj['losses']): content[base+'inner']=obj['losses']
    p=out/'sealed_predictions.npz'
    np.savez_compressed(p,**content)
    with np.load(p,allow_pickle=False) as z:
        check(set(z.files)==set(content),'sealed file keys')
        check(all(np.array_equal(z[k],v) for k,v in content.items()),'sealed prediction mismatch')
    return sha(p)


def summarize(rows):
    """Equal lines in each bin; equal bins per phase. Never average percentages."""
    bybin=[];period=[];byline=[];components=[]
    for setting in dict.fromkeys(r['setting'] for r in rows):
        src=[r for r in rows if r['setting']==setting]
        mods=list(dict.fromkeys(r['model'] for r in src))
        folds=list(dict.fromkeys(r['test'] for r in src))
        lookup={(r['bin'],r['test'],r['model']):r for r in src}
        check(len(lookup)==len(src)==26*len(mods)*len(folds),'score coverage')
        for p in range(26):
            for m in mods:
                r=[lookup[p,t,m] for t in folds]
                bybin.append(dict(setting=setting,bin=p,phase=phase(p),model=m,n_test=sum(w['n'] for w in r),
                    **{a:float(np.mean([w[a] for w in r])) for a in METRICS}))
        for ph in PHASES:
            ids=phase_ids(ph)
            vals={}
            for t in folds:
                for m in mods:
                    q=[lookup[p,t,m] for p in ids]
                    byline.append(dict(setting=setting,phase=ph,test=t,model=m,bins=len(ids),
                        **{a:float(np.mean([w[a] for w in q])) for a in METRICS}))
            for m in mods:
                selected=[r for r in bybin if r['setting']==setting and r['bin'] in ids and r['model']==m]
                check(len(selected)==len(ids),'bin summary')
                vals[m]={a:float(np.mean([w[a] for w in selected])) for a in METRICS}
            b,k=vals['B']['mdae'],vals['K']['mdae']
            check(b>0.,'empty risk')
            for m in mods:
                risk=vals[m]['mdae']
                period.append(dict(setting=setting,phase=ph,bins=len(ids),folds=len(folds),model=m,**vals[m],
                    gain_B_pct=100*(b-risk)/b,gain_K_over_this_pct=100*(risk-k)/risk))
            if 'F' in mods:
                f=vals['F']['mdae']
                check(np.isclose(b-k,(b-f)+(f-k),atol=1e-12),'decomposition')
                per_fold=[r for r in byline if r['setting']==setting and r['phase']==ph]
                line_m={(r['test'],r['model']):r['mdae'] for r in per_fold}
                bins_m={(r['bin'],r['model']):r['mdae'] for r in bybin if r['setting']==setting and r['bin'] in ids}
                components.append(dict(setting=setting,phase=ph,n_bins=len(ids),B=b,K=k,F=f,M=vals['M']['mdae'],
                    total_BK_in_B_pct=100*(b-k)/b,local_BF_in_B_pct=100*(b-f)/b,
                    fixed_FK_in_B_pct=100*(f-k)/b,direct_K_vs_F_pct=100*(f-k)/f,
                    folds_K_better_B=sum(line_m[t,'K']<line_m[t,'B'] for t in folds),
                    folds_K_better_F=sum(line_m[t,'K']<line_m[t,'F'] for t in folds),
                    bins_K_better_B=sum(bins_m[p,'K']<bins_m[p,'B'] for p in ids),
                    bins_K_better_F=sum(bins_m[p,'K']<bins_m[p,'F'] for p in ids)))
    for name,records in [('bins',bybin),('periods',period),('lines',byline),('decomposition',components)]:
        putcsv(OUT/(name+'.csv'),records)
    return components


def evaluate(records,Y,U,G,centers):
    rows=[]; choices=[]; groups=[]
    # The four required model fields are used later, not any EC values.
    fields=np.empty((26,4,4,len(U)))
    names=['K','F','line_B','mirror']
    fields.fill(np.nan)
    for j,(setting,p,tr,te,obj) in enumerate(records):
        fold=int(obj['fold'])
        meta=dict(setting=setting,bin=p,phase=phase(p),test=FOLDS[fold])
        groups.append(dict(id=j,**meta,n_train=len(tr),n_test=len(te),tr_hash=c.digest(tr),te_hash=c.digest(te)))
        for name,pred in obj['pred'].items():
            s=c.scores(Y[p,te],pred)
            pick=obj['pick'][name]
            rows.append(dict(**meta,model=name,n_train=len(tr),**s))
            coeff=obj['coefs'].get(name)
            if setting=='main' and name in names:
                check(len(pick)==1,'unexpected mixture in validation')
                fields[p,fold,names.index(name)]=U@coeff[:2]+G[:,pick[0]]*coeff[2]
            if setting in ('main','plain','joint_main') and name in ('F','K','M','add_K'):
                ch=centers[pick[0]] if len(pick)==1 else ['','']
                choices.append(dict(**meta,model=name,indices0=';'.join(map(str,pick)),x_m=ch[0],y_m=ch[1],
                    local_coef=coeff[2] if coeff is not None else '',distance_to_K_m=float(np.linalg.norm(ch-centers[K])) if len(pick)==1 else ''))
    check(np.isfinite(fields).all(),'missing surface predictions')
    np.savez_compressed(OUT/'held_fields.npz',names=np.asarray(names),fields=fields)
    putcsv(OUT/'folds.csv',rows)
    putcsv(OUT/'selections.csv',choices)
    putcsv(OUT/'prediction_index.csv',groups)
    return summarize(rows)


def main(support_only):
    t=time.perf_counter()
    OUT.mkdir(parents=True,exist_ok=True)
    xyz,q,seq,line,barriers=geometry()
    op=operators(xyz,q,seq,line)
    Y,primary,both=chronology(op,seq,line)
    splits,mask_records=split_records(q,line,primary)
    alt_splits,shared_records=split_records(q,line,both)
    putcsv(OUT/'splits.csv',mask_records)
    putcsv(OUT/'joint_splits.csv',shared_records)
    U,G,H,centers=bank(barriers)
    d=design(q,seq,op['solid'],U,G,H,centers)
    dr=design(q,seq,op['solid'],U,G,H,centers,True)
    dp=design(q,seq,op['plain'],U,G,H,centers)
    putcsv(OUT/'library.csv',[dict(index0=i,centre_x_m=x,centre_y_m=y,
        kind='translation' if i<118 else ('line_B','mirror','K')[i-118]) for i,(x,y) in enumerate(centers)])
    if support_only: return
    tasks=[('main',d,splits,'nested'),('plain',dp,alt_splits,'nested'),
           ('refined',dr,splits,'fixed'),('no_nuisance',d,splits,'no_nuisance')]
    if not np.array_equal(primary,both):
        tasks.insert(1,('joint_main',d,alt_splits,'nested'))
    records=[]
    for setting,design0,parts,rule in tasks:
        for p in range(26):
            for k,(tr,te,inner) in enumerate(parts):
                fitted=fit(design0,tr,te,inner,Y[p,tr].copy(),rule)
                if setting=='main' and p==1 and k==0:
                    # Check deterministic recovery with every non-training label poisoned.
                    poisoned=np.full(len(Y[p]),np.nan)
                    poisoned[tr]=Y[p,tr]
                    again=fit(design0,tr,te,inner,poisoned[tr],rule)
                    check(again['pick']==fitted['pick'] and np.array_equal(again['losses'],fitted['losses']) and
                          all(np.array_equal(v,again['pred'][a]) for a,v in fitted['pred'].items()),'holdout isolation')
                fitted['fold']=k
                records.append((setting,p,tr,te,fitted))
            if p%6==0 or p==25:
                print('sealed fit',setting,p,f'{time.perf_counter()-t:.1f}s',flush=True)
    # The reverse direction (B+C+D -> A) already exists as the A test in main.
    for p in range(26):
        tr=np.flatnonzero(primary&(line==0))
        for k in (1,2,3):
            te=np.flatnonzero(primary&(line==k))
            obj=fit(d,tr,te,None,Y[p,tr].copy(),'direction')
            obj['fold']=k
            records.append(('A_to_cross',p,tr,te,obj))
    pred_hash=save_predictions(OUT,records)
    components=evaluate(records,Y,U,G,centers)
    audit=dict(protocol_sha256=PIN,comparison_sha256=sha(__file__),solver_sha256=sha(HERE/'bounded.py'),
        sealed_prediction_sha256=pred_hash,field_sha256=sha(OUT/'held_fields.npz'),
        training_engine_sha256=sha(c.__file__),candidate_count=len(GRID),settings=dict(Counter(r[0] for r in records)),
        identical_joint_membership=bool(np.array_equal(primary,both)),inner_outer_shared=0,
        n_fits_excluding_masked_repeat=sum(r[-1]['nfits'] for r in records),
        max_relative_gradient=max(r[-1]['relative_grad'] for r in records),
        max_iterations=max(r[-1]['iterations'] for r in records),
        reproducible_packed_repeat=True,elapsed_seconds=time.perf_counter()-t)
    save(OUT/'audit.json',audit)
    print(json.dumps(audit,indent=2))
    for row in components:
        s=[row[k] for k in ('setting','phase','B','K','F','M','total_BK_in_B_pct','fixed_FK_in_B_pct')]
        print(*s[:2],*[round(float(x),5) for x in s[2:]])


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--support-only',action='store_true')
    main(parser.parse_args().support_only)

