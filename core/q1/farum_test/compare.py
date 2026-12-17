"""Farum: compare a recorded layout with a swapped layout or a selected translation.

No campaign is exchangeable with its predecessor. Differences are predictive; no
physical source is re-estimated. See ../protocols/04_farum.md for the order of tests.
"""
from __future__ import annotations
from operator_field import *
from common import Design,guard,purge,digest,fit_many,scores,huber
from types import SimpleNamespace
from scipy.linalg import block_diag
from concurrent.futures import ProcessPoolExecutor

RESULTS=HERE/'results'
LABELS=['L1D1','L1D2','L2D1','L2D2']
SHIFTS=np.array(list(itertools.product(np.arange(-2.,2.01,.5),repeat=2)))
ORIGIN=40
check(len(SHIFTS)==81 and not np.any(SHIFTS[ORIGIN]),'translation order')
def archive():
    xy,q,active,rows=data()
    with np.load(HERE/'operators/primary.npz') as f:
        g=f['g'];ok=f['ok'];check(np.array_equal(f['q'],q),'primary order')
    with np.load(HERE/'operators/refined.npz') as f:
        check((~ok|f['ok']).all() and np.allclose(f['g'],g) and np.array_equal(f['q'],q),'matched grid support')
    ids=active[q];w=ids//32+1
    holes=np.array(['-'.join('E'+str(k) for k in np.unique(wi)) for wi in w])
    check(np.array_equal(holes,[r['holes'] for r in rows]),'borehole labels')
    check(len(np.unique([r['q_key'] for r in rows]))==len(q),'duplicate measurement')
    cross=w.min(1)!=w.max(1)
    check(all(len(set(t))<=2 for t in w),'unrecognized measurement')
    flag=lambda k:np.array([int(t[k]) for t in rows],bool)
    manual=flag('manual_window');eligible=flag('positive_no_window')
    control=flag('same_line_control')&manual
    check([manual.sum(),eligible.sum(),control.sum()]==[1109,1135,847],'screen version')
    measured=np.array([[float(t['R'+k+'_ohm']) for k in '3489'] for t in rows])
    sign=(measured*g[:,None]>0).all(1)
    common=manual&ok&sign
    z=np.full(len(q),np.nan)
    prior={(r['q_key'],r['line']):r for r in read(DATA/'pairs.csv') if r['contrast']=='R1_R3'}
    for i in np.flatnonzero(control):
        r=rows[i];s=prior[r['q_key'],r['line']]
        v=float(s['res_after_ohm']);u=float(s['res_before_ohm'])
        check(v==measured[i,0] and int(s['tx2_after_line'])==int(r['R3_tx2_line']),'R3 reference')
        if v*g[i]>0 and u*g[i]>0:z[i]=100.*np.log(abs(v/u))
    masks={'main':common,'pre_shared':common&control&np.isfinite(z),
           'no_E7':common&~(w==7).any(1),'positive':ok&sign&eligible}
    check(eligible[manual].all() and np.all(common<=masks['positive']),'mask hierarchy')
    obs={'pre':z}
    for k,(a,b) in enumerate([(0,1),(2,3)],1):
        y=np.full(len(q),np.nan)
        y[sign]=100.*np.log(np.abs(measured[sign,b]/measured[sign,a]))
        obs['F'+str(k)]=y
    # Only the ordered set of occupied depth-band IDs defines a validation group.
    band=np.array([sum(1<<int(i) for i in np.unique(ix//8)) for ix in q],dtype=np.int64)
    return SimpleNamespace(q=q,w=w,cross=cross,holes=holes,band=band,obs=obs,masks=masks,rows=rows)
def splits(p,mask,run_inner=False):
    seen=np.zeros(len(mask),int);out=[]
    for key in np.unique(p.holes[p.cross]):
        outer=p.holes==key
        wells=np.unique(p.w[outer]);check(len(wells)==2,'hole pair')
        eligible=~np.isin(p.w,wells).any(1)
        tr=np.flatnonzero(mask&eligible);te=np.flatnonzero(mask&outer)
        if not len(te):
            out.append((key,tr,te,[],[]));continue
        guard(p.q,tr,te);seen[te]+=1
        check(not np.intersect1d(p.w[tr],p.w[te]).size,'borehole leak')
        inside=[];excluded=[]
        if run_inner:
            coverage=np.zeros(len(mask),int)
            for code in np.unique(p.band[eligible]):
                v=eligible&(p.band==code)
                training=purge(p.q,eligible,v)
                a=np.flatnonzero(training&mask);b=np.flatnonzero(v&mask)
                if not len(b):excluded.append(int(code));continue
                if not len(a):raise RuntimeError(f'{key} band {code} has no training rows')
                guard(p.q,a,b);coverage[b]+=1;inside.append((int(code),a,b))
            check(np.array_equal(coverage,(eligible&mask).astype(int)),'incomplete validation')
        out.append((key,tr,te,inside,excluded))
    check(np.array_equal(seen,(p.cross&mask).astype(int)),'incomplete outer coverage')
    return out
def matrix(q,U,G,S,H,x):
    return Design(q,np.empty((len(q),0)),S@U,S@G,(U.T@(H@U))/64.,
                  (U.T@(H@G))/64.,(G*(H@G)).sum(0)/64.,x,np.zeros(2),np.ones(len(x),bool))
def design(p,name):
    h=sparse_precision()
    version='refined' if name=='refined' else 'primary'
    with np.load(HERE/'operators'/(version+'.npz')) as f:
        S=f['S']
    depth={'D2_short':(DEF_Z[0],(14.,16.)),'D2_wide':(DEF_Z[0],(13.,17.))}.get(name,DEF_Z)
    sd={'width_small':.625,'width_large':2.5}.get(name,1.25)
    U,G=basis(layouts(name),depth,sd)
    return matrix(p.q,U,G,S,h,np.arange(4))
def shifted(p,event):
    with np.load(HERE/'operators/primary.npz') as f:S=f['S']
    j=int(event[1])-1
    U,G=basis();xy=layouts()[j]
    g=np.column_stack([screens(EDGES,xy+v,DEF_Z[j],1.25,.45)[1].mean(1) for v in SHIFTS])
    check(np.allclose(g[:,ORIGIN],G[:,3*j],rtol=1.e-14,atol=1.e-14),'shift issue')
    return matrix(p.q,U,g,S,sparse_precision(),SHIFTS)
def unconstrained_no_e(d,tr,te,y):
    pred=[];coef=[];worst=0.
    for j in range(-1,4):
        if j<0:a=d.x;P=d.p
        else:
            a=np.column_stack((d.x,d.z[:,j]));P=block_diag(d.p,d.diag[j])
            P[:-1,-1]=P[-1,:-1]=d.cross[:,j]
        val,r=huber(a[tr],y,P)
        pred.append(a[te]@val);coef.append(np.r_[val,0.] if j<0 else val)
        worst=max(worst,r['relative_grad_inf'])
    return np.column_stack(pred),np.column_stack(coef),worst
def fixed(d,tr,te,y,gains=True):
    guard(d.q,tr,te);check(len(tr)==len(y) and np.all(np.isfinite(y)),'packed response')
    if gains:
        val,c,r,_=fit_many(d,tr,te,y,range(-1,4))
    else:val,c,r=unconstrained_no_e(d,tr,te,y)
    pred={'B':val[:,0]};coef={'B':0.}
    for j,name in enumerate(LABELS,1):
        pred[name]=val[:,j];coef[name]=c[-1,j]
        pred['pos_'+name]=val[:,j] if c[-1,j]>=0 else val[:,0]
        coef['pos_'+name]=max(c[-1,j],0.)
    return pred,coef,r
def init(bank):
    global BANK
    BANK=bank
def nested(job):
    event,key,tr,te,inner,y=job
    d=BANK[event];n=len(d.alt);check(n==81,'library')
    lookup=np.full(len(d.q),-1,int);lookup[tr]=np.arange(len(tr))
    check((lookup[te]<0).all() and len(y)==len(tr) and np.isfinite(y).all(),'outer leakage')
    val=np.full((len(tr),n),np.nan);worst=0.
    for code,a,b in inner:
        check(min(lookup[a].min(),lookup[b].min())>=0,'inner run outside training')
        out,_,r,_=fit_many(d,a,b,y[lookup[a]],range(n));worst=max(worst,r)
        check(np.isnan(val[lookup[b]]).all(),'validation reused')
        val[lookup[b]]=out
    check(np.isfinite(val).all(),'missing predictions')
    med=np.median(abs(val-y[:,None]),axis=0)
    rank=np.argsort(med,kind='stable')
    # Fit the nominated shift and the ten leading training choices, not a test oracle.
    ix=np.unique(np.r_[ORIGIN,rank[:10]])
    pred,c,r,_=fit_many(d,tr,te,y,ix);worst=max(worst,r)
    z=np.searchsorted(ix,rank[:10]);i=int(rank[0])
    np.savez_compressed(RESULTS/f'{event}_{key}.npz',tr=tr,te=te,inner=med,rank=rank,ix=ix,pred=pred,coef=c)
    info=dict(event=event,fold=key,ntr=len(tr),nte=len(te),inner=len(inner),nfit=len(inner)*n,
              ix=i,dx=SHIFTS[i,0],dy=SHIFTS[i,1],gap=med[rank[1]]-med[i],K_inner=med[ORIGIN],
              F_inner=med[i],K_amplitude=c[-1,np.searchsorted(ix,ORIGIN)],F_amplitude=c[-1,z[0]],grad=worst)
    return info,pred[:,np.searchsorted(ix,ORIGIN)],pred[:,z[0]],pred[:,z].mean(1)
def summarize(scores_in):
    results=[];cmp=[]
    groupkeys=list(dict.fromkeys((r['variant'],r['event']) for r in scores_in))
    for v,e in groupkeys:
        rr=[r for r in scores_in if r['variant']==v and r['event']==e]
        groups={m:[r for r in rr if r['model']==m] for m in dict.fromkeys(r['model'] for r in rr)}
        B=groups['B'];assert B
        for m,g in groups.items():
            check([j['fold'] for j in g]==[j['fold'] for j in B],'fold sort')
            med=np.array([j['mdae'] for j in g]);zero=np.array([j['mdae'] for j in B])
            results.append(dict(variant=v,event=e,model=m,folds=len(g),n=sum(j['n'] for j in g),
                    **{k:np.mean([j[k] for j in g]) for k in ('mdae','mae','rmse','bias','p90')},
                    gain_B_pct=100*(1-med.mean()/zero.mean()),wins_B=int((med<zero).sum())))
        def compare(a,b,contrast):
            x=groups[a];z=groups[b]
            mx=np.array([j['mdae'] for j in x]);mz=np.array([j['mdae'] for j in z])
            delta=mz-mx
            diff_mae=np.mean([i['mae']-j['mae'] for i,j in zip(z,x,strict=True)])
            without=(delta.sum()-delta)/(len(delta)-1)
            cmp.append(dict(variant=v,event=e,contrast=contrast,actual=a,alternative=b,nfold=len(mx),
                       delta_mdae=delta.mean(),gain_pct=100*(1-mx.mean()/mz.mean()),wins=int((delta>0).sum()),
                       delta_mae=diff_mae,omit_min=without.min(),omit_max=without.max()))
        compare('L1D1','L2D1','layout_D1');compare('L1D2','L2D2','layout_D2')
        compare('L1D1','L1D2','depth_L1');compare('L2D1','L2D2','depth_L2')
        if e!='pre':
            i,swapped,full=('L1D1','L2D1','L2D2') if e=='F1' else ('L2D2','L1D2','L1D1')
            compare(i,'B','recorded_B');compare(i,swapped,'recorded_horizontal');compare(i,full,'recorded_swap')
            compare('pos_'+i,'pos_'+swapped,'positive_horizontal');compare('pos_'+i,'B','positive_B')
            if 'F' in groups:
                compare(i,'F','recorded_search');compare(i,'M','recorded_ensemble');compare('F','B','search_B')
    table(RESULTS/'means.csv',results);table(RESULTS/'contrasts.csv',cmp)
    for x in cmp:
        if x['contrast'].startswith('recorded') and x['variant'] in ('main','no_E7','pre_shared'):
            print(x['variant'],x['event'],x['contrast'],round(x['gain_pct'],3),x['wins'],'of',x['nfold'],flush=True)
def main(workers):
    RESULTS.mkdir(exist_ok=True)
    p=archive();jobs=[];index=[];bands=[];masks=[];detail=[]
    for name,mask in p.masks.items():
        for k,tr,te,inside,dropped in splits(p,mask,name=='main'):
            index.append(dict(variant=name,fold=k,ntrain=len(tr),ntest=len(te),ninner=len(inside),
                nempty_val=len(dropped),empty_codes=';'.join(map(str,dropped)),tr_hash=digest(tr),te_hash=digest(te)))
            if len(te) and name=='main':
                for code,a,b in inside:
                    bands.append(dict(fold=k,code=code,ntrain=len(a),nvalidate=len(b),train_hash=digest(a),val_hash=digest(b)))
                for e in ('F1','F2'):
                    jobs.append((e,k,tr,te,inside,p.obs[e][tr]))
        print(name,int(mask.sum()),'all;',int(np.sum(mask&p.cross)),'cross-hole',flush=True)
        masks.append(dict(variant=name,n=int(mask.sum()),cross=int(np.sum(mask&p.cross)),used=digest(np.flatnonzero(mask))))
    table(RESULTS/'splits.csv',index);table(RESULTS/'bands.csv',bands);table(RESULTS/'members.csv',masks)
    bank={e:shifted(p,e) for e in ('F1','F2')}
    print('outer',len(jobs),'inner fits',sum(len(t[4])*81 for t in jobs),flush=True)
    # Commit all nested choices without giving any worker an outer-test label.
    with ProcessPoolExecutor(max_workers=workers,initializer=init,initargs=(bank,)) as pool:
        selected={(v['event'],v['fold']):(v,K,F,M) for v,K,F,M in pool.map(nested,jobs)}
    table(RESULTS/'choices.csv',[u[0] for u in selected.values()])
    all_scores=[];maxgrad=max(t[0]['grad'] for t in selected.values());maxpred=0.
    variants=['main','pre_shared','no_E7','positive','no_gain','other_figure','affine',
              'D2_short','D2_wide','width_small','width_large','refined']
    for var in variants:
        m=var if var in p.masks else 'main'
        d=design(p,var)
        for k,tr,te,_,_ in splits(p,p.masks[m]):
            if not len(te):continue
            for e in (['pre'] if m=='pre_shared' else [])+['F1','F2']:
                y=p.obs[e]
                pred,c,r=fixed(d,tr,te,y[tr],gains=var!='no_gain')
                maxgrad=max(maxgrad,r)
                if var=='main':
                    v,K,F,M=selected[e,k];t='L1D1' if e=='F1' else 'L2D2'
                    maxpred=max(maxpred,float(np.max(abs(pred[t]-K))))
                    check(maxpred<1.e-7,'translation mismatch')
                    pred.update(F=F,M=M);c.update(F=v['F_amplitude'],M='')
                for j,t in pred.items():
                    all_scores.append(dict(variant=var,event=e,fold=k,ntr=len(tr),model=j,amplitude=c[j],**scores(y[te],t)))
                if var in ('main','pre_shared','no_E7'):
                    for a,i in enumerate(te):
                        detail.append(dict(variant=var,event=e,fold=k,row=int(i),obs=y[i],
                           **{j:pred[j][a] for j in ['B']+LABELS},F=pred['F'][a] if 'F' in pred else '',
                           M=pred['M'][a] if 'M' in pred else ''))
    table(RESULTS/'folds.csv',all_scores);table(RESULTS/'predictions.csv',detail)
    summarize(all_scores)
    report(RESULTS/'checks.json',dict(mask_counts=masks,outer_nested=len(jobs),nested_groups=2*len(bands),
               inner_fits=sum(len(t[4])*81 for t in jobs),cross_leak=0,max_relgrad=maxgrad,max_origin_error=maxpred,
               n_score_rows=len(all_scores),empty_inner_validation=sum(u['nempty_val'] for u in index)))
    print('PASS',maxgrad,maxpred,flush=True)
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--workers',type=int,default=3)
    main(ap.parse_args().workers)
