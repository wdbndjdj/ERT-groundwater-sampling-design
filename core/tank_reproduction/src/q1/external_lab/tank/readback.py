"""Independent readback: long-form V/I, shot groups, folds, inner ranks and sealed scores.

This audit does not import the fitting or processing scripts. No model is
chosen here and the published risk is not used to change any support.
"""
from __future__ import annotations
from collections import defaultdict
import csv
from datetime import datetime
import gzip
from itertools import groupby
import json
import math
from pathlib import Path
import os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[k]='1'

import numpy as np
from scipy.special import ndtr
from scipy.linalg import helmert, block_diag
from scipy.optimize import minimize
from scipy.stats import rankdata
from bounded import HERE, DATA, PIN, verify, check, sha, save

AUDIT=HERE/'acquisition'
ARCHIVE=HERE/'comparison'
SETTINGS=[('nominal',ARCHIVE),('same_keys',AUDIT/'same_keys'),('new_support',AUDIT/'new_support')]
LETTERS='ABCD'
ANCHOR=datetime(2019,3,20,10,15,0)


def read(path):
    with path.open(encoding='utf8',newline='') as f: return list(csv.DictReader(f))


def long_table():
    a=verify()
    for name,digest in a['outputs'].items():
        check(sha(DATA/name)==digest['sha256'],name)
    n=0
    source=read(DATA/'sequence.csv')
    abmn=np.asarray([[int(s[k]) for k in 'abmn'] for s in source],dtype=int)
    samples=np.full((1796,165),np.nan)
    clock=np.zeros_like(samples,dtype=int)
    channels=np.zeros_like(samples,dtype=int)
    with gzip.open(DATA/'observations.csv.gz','rt',encoding='utf8',newline='') as f:
        for row in csv.DictReader(f):
            i,j=divmod(n,165)
            check((int(row['scan']),int(row['seq']),int(row['source_row']))==(i+1,j+1,n+2),'long order')
            check(all(int(row[k])==abmn[j,a] for a,k in enumerate('abmn')),'ABMN')
            t=int((datetime.fromisoformat(row['timestamp'])-ANCHOR).total_seconds())
            check(t==int(row['t_s']) and abs(float(row['t_h'])-t/3600)<1e-10,'clock')
            channels[i,j]=int(row['channel'])
            clock[i,j]=t
            v=float(row['Vp_mV']);current=float(row['In_mA'])
            if current:
                samples[i,j]=v/current
                check(samples[i,j]==float(row['R_ohm']),'V/I')
            else:check(row['R_ohm']=='','zero current')
            n+=1
    with np.load(DATA/'observations.npz',allow_pickle=False) as z:
        check(n==samples.size and np.array_equal(z['resistance_ohm'],samples,equal_nan=True),'resistance')
        check(np.array_equal(z['relative_s'],clock) and np.array_equal(z['channel'],channels),'time and channel')
    # Independently group all records by timestamp globally, not pairwise array differences.
    rejects=set()
    tie_groups=0
    for t,indices in groupby(range(n),key=clock.ravel().__getitem__):
        group=list(indices)
        row_index,seq_idx=np.divmod(group,165)
        labels=channels[row_index,seq_idx]
        drives=set(map(tuple,abmn[seq_idx,:2]))
        if len(set(row_index))>1 or len(drives)>1 or labels.tolist()!=list(range(1,len(labels)+1)):
            rejects.update(row_index)
            tie_groups+=1
    mask=np.isin(np.arange(len(clock)),list(rejects))
    audit=read(AUDIT/'scan_audit.csv')
    check(np.array_equal(mask,[int(r['quarantine'])==1 for r in audit]),'quarantine mismatch')
    ids=np.asarray([i for i,r in enumerate(source) if r['kind']=='surface'])
    lines=np.asarray([source[i]['line'] for i in ids])
    raw_hash=sha(HERE/a['workbook_archive'])
    check(raw_hash==a['workbook_sha256'],'workbook digest')
    return samples,clock,mask,abmn[ids],ids,lines,dict(long_rows=n,inconsistent_timestamp_groups=tie_groups,
        rejected_scans=len(rejects),max_R_error=0.,raw_sha256=raw_hash)


def contrasts(samples,clock,ids,mask):
    # On this geometry all 153 unit transfers were negative. Verify rather than infer from data.
    with np.load(HERE/'physics'/'solid.npz') as op:
        check(np.all(op['R']<0) and op['eligible'].all(),'unexpected transfer signs')
    R=samples[:,ids]
    def summary(where):
        z=R[where]
        keep=z<0
        with np.errstate(divide='ignore',invalid='ignore'):
            result=100*np.nanmedian(np.where(keep,np.log(-z),np.nan),axis=0)
        result[keep.mean(0)<.8]=np.nan
        return result
    before=np.where(clock[:,-1]<0)[0]
    check(len(before)==99,'baseline')
    ref=summary(before)
    all_y=[]
    all_y.append(summary(before[-49:])-summary(before[:49]))
    for i in range(25):
        positions=(clock[:,82]>=i*43200)&(clock[:,82]<(i+1)*43200)
        not_cross=(clock[:,0]>=0) & ((clock[:,0]>=259200)|(clock[:,-1]<259200))
        all_y.append(summary(positions&~mask&not_cross)-ref)
    return np.asarray(all_y)


def sealed_scores(path,Y,valid,q,lines):
    op=json.loads((path/'audit.json').read_text(encoding='utf8'))
    check(op['protocol_sha256']==PIN and sha(path/'sealed_predictions.npz')==op['sealed_prediction_sha256'],'prediction digest')
    ref=read(path/'folds.csv')
    expected={(r['setting'],int(r['bin']),r['test'],r['model']):r for r in ref}
    choices=read(path/'selections.csv')
    pick={(r['setting'],int(r['bin']),r['test'],r['model']):r['indices0'] for r in choices}
    idx=read(path/'prediction_index.csv')
    count=0;maxerr=0.;nl=0
    scores={}
    with np.load(path/'sealed_predictions.npz',allow_pickle=False) as pred:
        for rec in idx:
            key=(rec['setting'],int(rec['bin']),rec['test'])
            f=rec['test'];phase=rec['setting']
            prefix=f"{int(rec['id']):03d}_"
            te=pred[prefix+'idx']
            tr=np.flatnonzero(valid&((lines=='A') if phase=='A_to_cross' else (lines!=f)))
            check(np.array_equal(te,np.flatnonzero(valid&(lines==f))),'held keys')
            check(not np.intersect1d(q[tr],q[te]).size,'shared electrodes')
            check(len(tr)==int(rec['n_train']) and len(te)==int(rec['n_test']),'fold count')
            if phase in ('main','plain'):
                inner=pred[prefix+'inner']
                check(inner.shape==(3,119),'inner ranking shape')
                means=inner.mean(0)
                order=sorted(range(118),key=means.__getitem__)
                added=min([*range(118),120],key=lambda i:means[-1] if i==120 else means[i])
                check(pick[(*key,'F')]==str(order[0]) and pick[(*key,'M')]==';'.join(map(str,order[:10])) and
                      pick[(*key,'add_K')]==str(added),'wrong inner rank')
                nl+=1
            for model in ('B','K','F','M','line_B','mirror','add_K'):
                item=(*key,model)
                if item not in expected:continue
                diff=pred[prefix+model]-Y[key[1],te]
                a=abs(diff)
                face=dict(mdae=np.median(a),mae=np.mean(a),p90=np.percentile(a,90),rmse=np.sqrt(np.mean(diff**2)),bias=np.median(diff))
                maxerr=max(maxerr,max(abs(float(expected[item][k])-v) for k,v in face.items()))
                count+=1
                scores[item]=float(face['mdae'])
    check(count==len(ref) and maxerr<1e-9,'score reproduction')
    periods=read(path/'periods.csv')
    ranges={'pre_control':[0],'on':range(1,7),'off_early':range(7,13),'off_late':range(13,26),'off_all':range(7,26)}
    gap=0.
    for row in periods:
        folds='BCD' if row['setting']=='A_to_cross' else LETTERS
        trial=[scores[row['setting'],i,f,row['model']] for i in ranges[row['phase']] for f in folds]
        gap=max(gap,abs(np.mean(trial)-float(row['mdae'])))
    check(gap<1e-9,'period aggregation')
    return dict(keys=int(valid.sum()),predicted_fold_models=count,inner_decisions=nl,period_rows=len(periods),
                max_abs_endpoint_reproduction_error=maxerr,max_abs_period_error=gap)


def independent_fits(path,Y,valid,q,lines,ids):
    """Construct independent roughness, redundant centred gain basis and BFGS fits.

    Includes the structurally anomalous interval, control, both transitions and last bin.
    Tests all B/K/F models on each of the four complete held lines at those epochs.
    """
    with np.load(HERE/'physics'/'solid.npz',allow_pickle=False) as op:
        S=op['J']/op['R'][:,None]
    choices={(int(r['bin']),r['test']):(float(r['x_m']),float(r['y_m'])) for r in read(path/'selections.csv')
             if r['setting']=='main' and r['model']=='F'}
    scenarios={(int(r['bin']),r['test']):int(r['id']) for r in read(path/'prediction_index.csv') if r['setting']=='main'}
    axis=[np.linspace(0,x,n+1) for x,n in zip([4.2926,2.4384,.36],[20,12,4])]
    def avg(axis,c,s):
        return np.diff(ndtr((axis-c)/s))*s*math.sqrt(2*math.pi)/np.diff(axis)
    def column(centre):
        ux=avg(axis[0],centre[0],.20)
        uy=sum(avg(axis[1],centre[1]+o,.20) for o in [-.4,0,.41])
        uz=avg(axis[2],.08,.06)
        return (ux[:,None,None]*uy[None,:,None]*uz[None,None,:]).ravel()
    worst=0.;count=0;max_grad=0.
    with np.load(path/'sealed_predictions.npz',allow_pickle=False) as pred:
        for bin_id in (0,1,5,7,13,25):
            for fold in LETTERS:
                tr=valid&(lines!=fold);te=valid&(lines==fold)
                spec=scenarios[bin_id,fold]
                y=Y[bin_id,tr]
                positions=np.unique(q[tr])
                W=(ids+1-83.)/82.
                O=np.c_[W,W**2]
                O-=O[tr].mean(0)
                A=np.array([np.isin(positions,terms).astype(float)/4 for terms in q])
                A-=A.mean(1)[:,None]
                check((A[te]==0).all(),'held gain')
                for model,centre in [('B',None),('K',(.495,1.215)),('F',choices[bin_id,fold])]:
                    V=np.c_[np.ones(960),np.tile([1.,0.,0.,0.],240)]
                    if centre:V=np.c_[V,column(centre)]
                    H=V.T@V
                    for k,kappa in enumerate((2.,2.,4.5)):
                        d=np.diff(V.reshape(20,12,4,-1),axis=k).reshape(-1,V.shape[1])
                        H+=kappa*d.T@d
                    P=block_diag(H/64.,3*np.eye(2),1.2*np.eye(len(positions)))
                    X=np.c_[S@V,O,A]
                    def fg(b):
                        residual=X[tr]@b-y
                        r=np.abs(residual)
                        value=np.where(r<=1.5, .5*r**2,1.5*(r-.75)).sum()+.5*b@P@b
                        return value, X[tr].T@np.clip(residual,-1.5,1.5)+P@b
                    opt=minimize(fg,np.zeros(X.shape[1]),jac=True,method='BFGS',options={'gtol':1e-9,'maxiter':300})
                    p=X[te]@opt.x
                    max_grad=max(max_grad,np.max(abs(opt.jac)))
                    error=float(np.max(abs(p-pred[f'{spec:03d}_{model}'])))
                    worst=max(worst,error);count+=1
    check(worst<1e-5,'independent Huber fit mismatch')
    return dict(n_independent_BFGS=count,max_abs_prediction_diff=worst,max_abs_BFGS_gradient=max_grad)


def ec_audit(samples,T,reject):
    wells=[r for r in read(DATA/'fec.csv') if r['kind']=='well']
    ec={(int(r['round']),r['well'],float(r['depth_m'])):float(r['ec_us_cm']) for r in wells
         if r['ec_us_cm'] and 300<=float(r['ec_us_cm'])<=2000}
    time={int(r['round']):float(r['t_h']) for r in wells}
    check(len(time)==32,'fluid rounds')
    stations={r['well']:(float(r['x_m']),float(r['y_m'])) for r in read(DATA/'wells.csv') if r['kind']=='well'}
    def corr(x,y):
        return float(np.corrcoef(rankdata(x),rankdata(y))[0,1])
    def delta(i,w,d):
        if (i,w,d) in ec and (2,w,d) in ec:
            return 100*np.log(ec[i,w,d]/ec[2,w,d])
        return None
    maxerr=0.;tested=0;matched=0;channels=0
    for variant,path in SETTINGS:
        root=HERE/'fluid' if variant=='nominal' else path
        with np.load(path/'held_fields.npz',allow_pickle=False) as z:
            names=z['names'].tolist()
            fields=z['fields'].mean(1).reshape(26,4,20,12,4)
        for r in read(root/'spatial_rounds.csv'):
            i=int(r['round']); d=float(r['depth_m']);epoch=int(time[i]/12)+1
            pred=fields[epoch,names.index(r['model'])]
            xx=[];yy=[]
            # Reproduce searchsorted(side=right), including the explicit base clamp.
            edges=[np.linspace(0,a,b+1) for a,b in zip([4.2926,2.4384,.36],[20,12,4])]
            for well,(x,y) in stations.items():
                v=delta(i,well,d)
                if v is None:continue
                indices=tuple(min(len(e)-2,int(sum(a<=b for a in e)-1)) for b,e in zip((x,y,d),edges))
                xx.append(v);yy.append(pred[indices])
            check(len(xx)==int(r['n_wells']),'spatial support')
            if len(xx)>=8 and len(set(xx))>1 and len(set(yy))>1:
                maxerr=max(maxerr,abs(corr(xx,yy)-float(r['rho'])))
                tested+=1
            else: check(not r['rho'],'spatial undefined')
    for root,mask in [(HERE/'fluid',np.ones(len(samples),bool)),(AUDIT/'fluid',~reject)]:
        for r in read(root/'embedded_channels.csv'):
            j=int(r['seq'])-1
            d=float(r['depth_m']);w=r['well']
            a=samples[:,j]
            ref=np.median(100*np.log(a[:99][a[:99]>0]))
            x=[];y=[]
            for i in range(3,33):
                v=delta(i,w,d)
                win=(abs(T[:,j]-round(3600*time[i]))<=900)&mask
                use=win&(a>0)&np.isfinite(a)
                if v is None or not use.any() or use.sum()<.8*win.sum():continue
                x.append(v);y.append(ref-np.median(100*np.log(a[use])))
            check(len(x)==int(r['pairs']),'embedded pair counts')
            channels+=1;matched+=len(x)
            maxerr=max(maxerr,abs(corr(x,y)-float(r['rho'])))
    check(maxerr<1e-12,'rank values')
    return dict(recomputed_spatial_correlations=tested,recomputed_channel_correlations=channels,
                paired_samples_across_both_variants=matched,max_rank_error=maxerr)


def main():
    samples,clock,reject,q,ids,lines,diag=long_table()
    y_orig=contrasts(samples,clock,ids,np.zeros(len(samples),bool))
    y_clean=contrasts(samples,clock,ids,reject)
    out={'records':diag,'protocol':PIN,'validation_sha256':sha(__file__)}
    for name,where in SETTINGS:
        Y = y_orig if name=='nominal' else y_clean
        keep=np.isfinite(Y).all(0)
        if name=='same_keys':keep&=np.isfinite(y_orig).all(0)
        scores=sealed_scores(where,Y,keep,q,lines)
        scores.update(independent_fits(where,Y,keep,q,lines,ids))
        out[name]=scores
    out['external_channels']=ec_audit(samples,clock,reject)
    save(HERE/'readback.json',out)
    print(json.dumps(out,indent=2,default=lambda x:x.tolist()))


if __name__=='__main__':main()

