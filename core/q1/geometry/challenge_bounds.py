"""E05 stress curves and bounds for the full nested Maryland challenge.

Contrast signs are literal: B-K means loss(B) minus loss(K), etc. The same
electrode is purged in *every* training fold, so the response perturbations here
cannot change the nested search or outer fits, conditional on frozen support.
"""
import os,sys
for _k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[_k]='1'
sys.dont_write_bytecode=True
import csv,json,hashlib
from collections import defaultdict
from pathlib import Path
import numpy as np
from decompose import HERE,load,write,support,metric,SCENARIOS,check,CHECKS
from contrast import mae_account,shapley,frozen_bounds
from order_bound import median_bounds,witness_labels
from shared_shift import EL,model_curve,values,scores

ROOT=Path(os.getenv('ERT_CHALLENGE_ROOT',str(HERE.parent/'challenge'/'full'))).resolve()
OUT=HERE/'challenge'
MODELS=('B','K','F')
PAIRS=(('B','K'),('F','K'),('B','F'))
STATS=('mdae','mae')
WIDTHS=(1.,2.,5.)


def read(name):
    with (ROOT/f'{name}.csv').open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))


def file_hash(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_nested(obj,labels):
    """Reconstruct *pre-QC* purges and all inner response-access sets.

    This check is independent of the original split routine. A perturbation
    on the E05 scoring rows never changes any training or validation vector.
    """
    key=lambda v:hashlib.sha256(np.ascontiguousarray(v,dtype='<i8').tobytes()).hexdigest()
    original={(r['population'],r['epoch'],int(r['fold']),int(r['inner'])):r for r in read('support')}
    q=obj['abmn'];fold=obj['strict_fold'];impacted=(q==EL).any(axis=1)
    evidence=[]
    for (pop,ep),parts in labels.items():
        eligible=np.zeros(len(q),bool);y=np.full(len(q),np.nan)
        for block in parts.values():
            ids=np.array([int(r['row0']) for r in block])
            assert not eligible[ids].any()
            eligible[ids]=True;y[ids]=[float(r['observed']) for r in block]
        changed=y.copy();changed[impacted]=np.nan
        for k in range(1,6):
            banned=np.unique(q[fold==k]);assert EL in banned
            inside=~np.isin(q,banned).any(axis=1)
            tr=np.flatnonzero(inside&eligible);te=np.flatnonzero((fold==k)&eligible)
            assert np.array_equal(changed[tr],y[tr]) and not np.any(impacted[tr])
            with np.load(ROOT/f'{pop}_{ep}_f{k}.npz',allow_pickle=False) as saved:
                assert np.array_equal(saved['tr'],tr) and np.array_equal(saved['te'],te)
            partition=[]
            for j in range(1,6):
                if j==k:continue
                val_geo=inside&(fold==j)
                val=np.flatnonzero(eligible&val_geo)
                fit=np.flatnonzero(inside&eligible&~np.isin(q,np.unique(q[val_geo])).any(axis=1))
                partition.extend(val.tolist())
                assert np.array_equal(y[fit],changed[fit]) and np.array_equal(y[val],changed[val])
                assert not np.intersect1d(q[fit],q[val]).size
                ref=original[pop,ep,k,j]
                for vv,column in ((fit,'inner_tr_sha256'),(val,'val_sha256'),(tr,'tr_sha256'),(te,'te_sha256')):
                    assert ref[column]==key(vv)
                evidence.append(dict(population=pop,epoch=ep,fold=k,inner=j,nfit=len(fit),nval=len(val),
                    e05_fit=int(sum(impacted[fit])),e05_val=int(sum(impacted[val])),e05_outer_fit=int(sum(impacted[tr])),
                    n_hashes_matched=4,unchanged_after_masking_e05=1))
            assert np.array_equal(np.sort(partition),tr)
    assert len(evidence)==len(original)==180
    write(OUT/'inner_access.csv',evidence)
    return dict(outer=45,inner=len(evidence),matched_index_hashes=4*len(evidence),masked_labels_unchanged=True)


def prepare():
    obj=load('design')
    labels=defaultdict(lambda:defaultdict(list))
    for r in read('predictions'):labels[r['population'],r['epoch']][int(r['fold'])].append(r)
    access=verify_nested(obj,labels)
    reference={(r['population'],r['epoch'],r['model']):[float(r[s]) for s in STATS] for r in read('means')}
    choices={(r['population'],r['epoch'],int(r['fold'])):int(r['ix0']) for r in read('choices')}
    data={};info=[];common=[];attribution=[];gate_counts={'K':0,'F':0}
    for tag,parts in labels.items():
        pop,ep=tag
        dat=[]
        for k in range(1,6):
            rows=parts[k]
            idx=np.array([int(r['row0']) for r in rows])
            keys=np.array([r['pair_key'] for r in rows])
            assert np.array_equal(keys,obj['keys'][idx])
            assert (obj['strict_fold'][idx]==k).all()
            t=np.array([float(r['observed']) for r in rows])
            X=np.array([[float(r[m]) for m in MODELS] for r in rows])
            pick=choices[pop,ep,k]
            with np.load(ROOT/f'{pop}_{ep}_f{k}.npz',allow_pickle=False) as saved:
                tr=saved['tr']
                assert np.array_equal(idx,saved['te'])
                assert not np.intersect1d(obj['abmn'][tr],obj['abmn'][idx]).size
                assert not np.any(obj['abmn'][tr]==EL)
                check('prediction_csv',X,np.column_stack([saved[m] for m in MODELS]))
                assert pick==np.argmin(saved['loss'].mean(axis=0)[1:-1])
                avg=saved['loss'].mean(axis=0)
                selected='K' if avg[-1]<avg[pick+1] else 'F'
                assert np.array_equal(saved['add_K'],saved[selected])
                gate_counts[selected]+=1
                if pop=='endpoints':
                    old=load(f'{ep}_f{k}')
                    check('old_endpoints',X,np.column_stack((old['base'],old['well'],old['alt'][:,pick])))
                    check('old_labels',t,old['y'])
            common.append(set(obj['abmn'][idx].ravel()))
            bad=(obj['abmn'][idx]==EL).any(axis=1)
            assert 0<bad.sum()<.5*len(idx)
            dat.append(dict(y=t,X=X,bad=bad,idx=idx,keys=keys))
            meta=dict(population=pop,epoch=ep,fold=k,n_train=len(tr),n_test=len(idx),n05=int(bad.sum()),
                      fraction05=bad.mean(),n05_train=0,ix0=pick,selection_when_K_included=selected)
            info.append(meta)
            if pop=='intersection' and ep!='t03':
                earlier=data[('intersection','t03')][k-1]
                assert np.array_equal(idx,earlier['idx'])
            s=support(obj,idx)
            for case in SCENARIOS:
                M=metric(s,case)
                f=X[:,1];g=X[:,2]
                a=s['d'];b=s['A'][:,pick]
                parts4=M.cross_split(a,b,f,g)
                ma=mae_account(t,f,g,parts4).mean(axis=0)
                md=shapley(t,g,parts4)[0]
                check('F-K_additivity',np.array([md.sum(),ma.sum()]),
                     np.array([np.median(abs(g-t))-np.median(abs(f-t)),np.mean(abs(g-t))-np.mean(abs(f-t))]))
                r=M.compare(a,b)
                amounts={}
                for stat,term in zip(STATS,(md,ma)):
                    for name,v in zip(('nuisance','cross','K_unique','minus_F_unique'),term):
                        amounts[stat+'_'+name]=v
                attribution.append(dict(**meta,case=case,angle_deg=r['angle_deg'],signed_cos=r['signed_cos'],
                    relative_energy=r['relative_energy'],unit_separation_rms=r['separation_rms'],**amounts))
        for j,m in enumerate(MODELS):
            check('published_scores',scores(as_folds(dat),j),reference[pop,ep,m])
        data[tag]=dat
    assert set.intersection(*common)=={EL}
    assert len(data)==9 and len(data['intersection','t03'])==5
    access['selection_when_K_included']=gate_counts
    return data,info,attribution,access


def as_folds(dat):
    return [(r['y'],r['X'],r['bad']) for r in dat]


def score_rows(dat,mode):
    err=[]
    for r in dat:
        i={'without':~r['bad'],'only':r['bad'],'all':np.ones_like(r['bad'])}[mode]
        z=abs(r['X'][i]-r['y'][i,None])
        err.append(np.stack((np.median(z,axis=0),z.mean(axis=0))))
    return np.mean(err,axis=0)


def nearest_crossing(t,d):
    """Boundary nearest zero leading to a strictly opposite contrast."""
    orig=d[np.searchsorted(t,0.)]
    if orig==0:return 0.
    candidates=[]
    for s in (1,-1):
        j=np.flatnonzero((s*t>=0)&(d*orig<0))
        if not len(j):continue
        i=j[np.argmin(abs(t[j]))]
        k=i-s
        candidates.append(t[k]-d[k]*(t[i]-t[k])/(d[i]-d[k]))
    return min(candidates,key=abs) if candidates else None


def compare_shift(folds,curves,left,right):
    t=np.unique(np.concatenate([c[0] for m in (left,right) for c in curves[m]]+
                               [np.array([0.,*WIDTHS,*[-w for w in WIDTHS]])]))
    delta=values(curves[left],t)-values(curves[right],t)
    j=MODELS.index(left);i=MODELS.index(right)
    out=[]
    for index,d in enumerate(delta):
        pos=np.searchsorted(t,0.)
        ascending=np.sign(d[pos]) if d[pos]!=0 else 1.
        att=int(np.argmin(d*ascending))
        rec=dict(observed=d[pos],shift_min=d.min(),shift_max=d.max(),
                 extreme_shift=t[att],extreme_value=d[att])
        points=[t[att],0.]
        near=nearest_crossing(t,d)
        rec['nearest_zero']='' if near is None else near
        rec['nearest_ratio_pct']='' if near is None else 100*np.expm1(near/100.)
        if near is not None:points.append(near)
        for width in WIDTHS:
            key=str(int(width))
            idx=abs(t)<=width
            rec['min_pm'+key]=min(d[idx]);rec['max_pm'+key]=max(d[idx])
            rec['reversal_pm'+key]=int(np.min(d[idx]*np.sign(d[pos]))<0.)
            points.extend([-width,width])
        for h in points:
            direct=(scores(folds,j,h)-scores(folds,i,h))[index]
            check('shift_direct',direct,np.interp(h,t,d))
            if h==near:check('shift_root',direct,0.)
        out.append(rec)
    return t,delta,out


def attack(dat,i,j):
    """Minimize loss(j) minus loss(i). Construct a common-label witness."""
    scores=[];witnesses=[]
    for k,row in enumerate(dat,1):
        f=row['X'][:,i];g=row['X'][:,j];y=row['y'];bad=row['bad']
        ma=frozen_bounds(y,f,g,bad)[0]
        low,high,r,x=median_bounds(y,f,g[:,None],bad,extra=True)
        exact=witness_labels(y,f,g,bad,r[0],x[0])
        check('median_witness',np.median(abs(exact-g))-np.median(abs(exact-f)),high[0])
        shift=np.where(bad,g,y)
        check('mae_witness',np.mean(abs(shift-g))-np.mean(abs(shift-f)),ma)
        scores.append([[low[0],high[0]],[ma,ma]])
        witnesses+= [dict(fold=k,row0=row['idx'][c],key=row['keys'][c],observed=y[c],
                           mdae_label=exact[c],mae_label=shift[c]) for c in np.flatnonzero(bad)]
    return np.mean(scores,axis=0),witnesses


def main():
    OUT.mkdir(exist_ok=True)
    data,info,attr,access=prepare()
    rows=[];lines=[];replacements=[];means=[];at_means=[];knots={}
    for (pop,ep),dat in data.items():
        folds=as_folds(dat)
        C={m:model_curve(folds,j) for j,m in enumerate(MODELS)}
        sp={z:score_rows(dat,z) for z in ('all','without','only')}
        meta=dict(population=pop,epoch=ep,n=sum(len(r['idx']) for r in dat),n05=sum(int(r['bad'].sum()) for r in dat))
        for mode,v in sp.items():
            for j,m in enumerate(MODELS):
                means.append(dict(**meta,subset=mode,model=m,mdae=v[0,j],mae=v[1,j]))
        for case in SCENARIOS:
            members=[r for r in attr if (r['population'],r['epoch'],r['case'])==(pop,ep,case)]
            assert len(members)==5
            fields=('angle_deg','relative_energy','unit_separation_rms',*[k for k in members[0] if k.startswith(('mae_','mdae_'))])
            at_means.append(dict(**meta,case=case,**{key:np.mean([r[key] for r in members]) for key in fields}))
        sample=np.arange(-160,161)/20.
        waveform={model:values(C[model],sample) for model in MODELS}
        for h_index,h in enumerate(sample):
            lines.append(dict(**meta,h=h,**{model+'_'+stat:waveform[model][l,h_index]
                    for model in MODELS for l,stat in enumerate(STATS)}))
        for a,b in PAIRS:
            p=a+'-'+b;left=MODELS.index(a);right=MODELS.index(b)
            t,d,rec=compare_shift(folds,C,a,b)
            knots[pop+'_'+ep+'_'+p]=np.stack((t,*d))
            lower,wlow=attack(dat,right,left)
            reverse,whigh=attack(dat,left,right)
            for direction,ws in (('minimum',wlow),('maximum',whigh)):
                replacements.extend(dict(population=pop,epoch=ep,contrast=p,extreme=direction,**w) for w in ws)
            for l,stat in enumerate(STATS):
                check('unshifted',sp['all'][l,left]-sp['all'][l,right],rec[l]['observed'])
                z=rec[l]
                z['without']=sp['without'][l,left]-sp['without'][l,right]
                z['only']=sp['only'][l,left]-sp['only'][l,right]
                z['arbitrary_min_lower'],z['arbitrary_min_witness']=lower[l]
                z['arbitrary_max_upper'],z['arbitrary_max_witness']=-reverse[l]
                z['arbitrary_can_reverse']=int((z['observed']>0 and z['arbitrary_min_witness']<0)
                                            or (z['observed']<0 and z['arbitrary_max_witness']>0))
                z['arbitrary_protected']=int((z['observed']>0 and z['arbitrary_min_lower']>0)
                                           or (z['observed']<0 and z['arbitrary_max_upper']<0))
                assert z['arbitrary_min_lower']<=z['shift_min']+1.e-9
                assert z['arbitrary_max_upper']>=z['shift_max']-1.e-9
                rows.append(dict(**meta,contrast=p,stat=stat,**z))
                if stat=='mdae':
                    print(pop,ep,p,'obs,del,lower,upper,nearest,attackL/U',
                        *['NA' if z[f]=='' else round(z[f],5) for f in
                          ('observed','without','shift_min','shift_max','nearest_zero','arbitrary_min_witness','arbitrary_max_witness')])
    np.savez_compressed(OUT/'knots.npz',**knots)
    for fn,table in [('bounds',rows),('exposure',info),('curves',lines),('witnesses',replacements),
                     ('means',means),('attribution_folds',attr),('attribution',at_means)]:
        write(OUT/f'{fn}.csv',table)
    audit=dict(max_abs_error=CHECKS,blocked_everywhere=[EL],source_sha256={name:file_hash(ROOT/(name+'.csv'))
               for name in ('predictions','means','choices','support')},n_contrasts=len(rows),n_folds=len(info),
               nested_access=access,
               fixed_support=True,nested_selection_unchanged=True,
               units='100 ln of geometric-mean absolute transfer resistance ratio',
               direction='left loss minus right loss, averaged over five folds')
    (OUT/'checks.json').write_text(json.dumps(audit,indent=2)+'\n',encoding='utf8')
    print(audit)

if __name__=='__main__':main()
