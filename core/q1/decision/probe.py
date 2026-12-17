"""Observe a disjoint set of probes, select one of two frozen physical responses.

The full-pair field comparison had already been seen. Never read a final test
outcome to choose an orientation. Histograms for uniform subsets contain counts
of decisions, so there is no need to retain a matrix of per-trial test errors.
"""
from __future__ import annotations
from pathlib import Path
import sys, functools, collections, argparse
HOME=Path(__file__).resolve().parent
sys.path.insert(0,str(HOME.parent/'cape'))
from transfer import *
from common import digest
OUT=HOME/'field'
VARIANTS=[('primary',1.25,'fit'),('primary',1.25,'no_OE'),('refined',1.25,'fit')]
DIRS=['shallow_to_deep','deep_to_shallow','west_to_east','east_to_west']
def geometry_masks(p,use):
    depth=p.xyz[p.q,2]
    axis=(p.fold==1)&use
    lo=(depth<=18).all(1)&axis;hi=(depth>18).all(1)&axis
    west=(p.wq==0).all(1)&use;east=(p.wq==1).all(1)&use
    train=(p.wq>=2).all(1)&use
    tr=np.flatnonzero(train)
    for index,(a,b) in enumerate(((lo,hi),(hi,lo),(west,east),(east,west))):
        pr=np.flatnonzero(a);ts=np.flatnonzero(b)
        guard(p.q,tr,pr);guard(p.q,tr,ts);guard(p.q,pr,ts)
        check(min(len(pr),len(ts))>=32,'quota')
        yield index,tr,pr,ts
def templates(d,tr,pred_idx,y,without=False):
    idx=dict(B=-1,I=13,P=103)
    check(np.max(abs(d.z[tr,13]-d.z[tr,103]))<1.e-10,'asymmetric fit')
    if without:
        pred=fixed_only(d,tr,pred_idx,y,idx)
    else:
        out,c,r,it=fit_many(d,tr,pred_idx,y,list(idx.values()))
        check(np.max(abs(c[:,1]-c[:,2]))<=1.e-6,'indistinguishable coefficient')
        pred={k:out[:,i] for i,k in enumerate(idx)}
    return np.stack([pred[k] for k in idx])
def rank_geometry(d,pr):
    raw=abs(d.z[pr,13]-d.z[pr,103])
    rank=np.lexsort((pr,-np.round(raw,12)))
    check(len(np.unique(rank))==len(pr) and raw[rank[0]]>=raw.max()-2.e-12,'ranking')
    return rank,raw
@functools.lru_cache(None)
def random_order(index,n):
    gen=np.random.Generator(np.random.PCG64(764918+index))
    return np.stack([gen.permutation(n) for _ in range(1024)])
def decision(delta):
    return np.where(delta>1.e-10,1,np.where(delta< -1.e-10,-1,0))
def choices(pr_index,v,y,rank):
    """Return probabilities on I, equal mean, P from probe measurements only."""
    check(v.shape==(3,len(y)) and np.isfinite(y).all(),'probe isolation')
    loss=abs(y-v[2])-abs(y-v[1])
    check(np.all(abs(loss)<=abs(v[1]-v[2])+1.e-9),'absolute loss')
    order=random_order(pr_index,len(y))
    for b in (1,4,12,32,len(y)):
        selected=rank[:b]
        a=decision(np.array([np.mean(loss[selected])]))
        if b==1:z=decision(loss)
        elif b==len(y):z=a
        else:z=decision(np.mean(loss[order[:,:b]],axis=1))
        for rule,answer in [('separation',a),('uniform',z)]:
            count=np.array([(answer==k).sum() for k in (1,0,-1)])
            check(count.sum()==len(answer),'selection count')
            yield dict(budget=str(b) if b!=len(y) else 'all',quota=b,rule=rule,
                   select_I=count[0]/len(answer),select_mid=count[1]/len(answer),select_P=count[2]/len(answer),samples=len(answer))
def evaluate(v,y,act):
    """Final outcomes are used here only, after the orientation is frozen."""
    B,I0,P0=v;mid=.5*(I0+P0)
    LA,LM,LP,LB=[float(np.mean(abs(y-x))) for x in (I0,mid,P0,B)]
    D=np.mean(abs(I0-P0))/2
    E=(LA+LP)/2-D
    check(abs(E-np.mean(np.maximum(0.,abs(y-mid)-abs(I0-P0)/2)))<1.e-10,'outside check')
    check(D>=0 and E>=-1.e-10 and abs(LA-LP)<=2*D+1.e-10,'radius')
    s=np.array([act['select_I'],act['select_mid'],act['select_P']])@[LA,LM,LP]
    perfect=min(LA,LP)
    return dict(MAE_B=LB,MAE_I=LA,MAE_P=LP,MAE_mid=LM,MAE_rule=s,
        D=D,E=E,perfect_end=perfect,mid_minus_best=LM-perfect,mid_minus_rule=LM-s,I_minus_rule=LA-s,
        B_minus_rule=LB-s,oracle_gap=s-perfect,adv_I=LP-LA)
def grouped(rows):
    cols=('select_I','select_mid','select_P','MAE_B','MAE_I','MAE_P','MAE_mid',
        'MAE_rule','D','E','perfect_end','mid_minus_best','mid_minus_rule','I_minus_rule',
        'B_minus_rule','oracle_gap','adv_I')
    def agg(records,by):
        res=collections.defaultdict(list)
        for r in records:res[tuple(r[v] for v in by)].append(r)
        return [dict(**dict(zip(by,k)),**{v:float(np.mean([a[v] for a in rr])) for v in cols},n_units=len(rr)) for k,rr in res.items()]
    base=['variant','design','budget','rule']
    one=agg([r for r in rows if not r['flag']],base+['phase','day'])
    two=agg(one,base+['phase'])
    both=agg(two,base)
    return one,two,both
def main():
    p=load();rows=[];splits=[];queued=[];probes=[]
    for ver,sd,fit_type in VARIANTS:
        d,S,H,U,G,good=design(p,ver,sd)
        tag=ver if fit_type=='fit' else fit_type
        for t in p.targets:
            use=t.fixed&good
            y=t.y;name=t.meta['survey']
            grp=list(geometry_masks(p,use))
            train=grp[0][1]
            combined=np.unique(np.concatenate([a[2] for a in grp]))
            pred=templates(d,train,combined,y[train],fit_type=='no_OE')
            for j,tr,pr,ts in grp:
                check(np.array_equal(train,tr),'changed training')
                zz=np.searchsorted(combined,pr);tt=np.searchsorted(combined,ts)
                check(np.array_equal(combined[zz],pr) and np.array_equal(combined[tt],ts),'index remapping')
                rank,raw=rank_geometry(d,pr);action=list(choices(j,pred[:,zz],y[pr],rank))
                meta=dict(variant=tag,**t.meta,direction=DIRS[j],design='cross' if j<2 else 'single',
                         ntr=len(tr),nprobe=len(pr),ntest=len(ts))
                splits.append(dict(**meta,tr_hash=digest(tr),probe_hash=digest(pr),test_hash=digest(ts),
                    top_key=int(pr[rank[0]]+1),first_gap=raw[rank[0]],mean_gap=np.mean(raw),
                    fit_probe_overlap=0,fit_test_overlap=0,probe_test_overlap=0))
                queued.append((meta,pred[:,tt],ts,action))
                if not t.meta['flag'] and t.meta['phase']=='near' and tag=='primary':
                    for rr,i in enumerate(rank):
                        probes.append(dict(**meta,rank=rr+1,key=pr[i]+1,sensitivity=raw[i],delta=pred[1,zz[i]]-pred[2,zz[i]]))
    table(OUT/'splits.csv',splits);table(OUT/'geometry.csv',probes)
    table(OUT/'decisions.csv',[dict(**meta,**a) for meta,_,_,choices_ in queued for a in choices_])
    lookup={s.meta['survey']:s.y for s in p.targets}
    for meta,v,ts,actions in queued:
        y=lookup[meta['survey']][ts]
        check(np.isfinite(y).all(),'finite targets')
        for a in actions:rows.append(dict(**meta,**a,**evaluate(v,y,a)))
    days,phases,summary=grouped(rows)
    table(OUT/'scores.csv',rows);table(OUT/'dates.csv',days);table(OUT/'phases.csv',phases)
    # The equal-four-group aggregate includes a different pre-salt forcing; diagnostic only.
    table(OUT/'equal_groups.csv',summary)
    for r in phases:
        if r['variant']=='primary' and r['budget'] in ('1','all') and r['rule']=='separation':
            print(r['design'],r['phase'],r['budget'],*[f"{r[k]:.4f}" for k in ('MAE_I','MAE_mid','MAE_P','MAE_rule','D','E','mid_minus_rule','mid_minus_best')])
    report(OUT/'checks.json',dict(n_decisions=len(rows),n_splits=len(splits),n_phases=len(phases),
        max_shared=0,seed=764918,random_subsets=1024,one='all probe keys enumerated',
        min_probe=min(s['nprobe'] for s in splits),min_test=min(s['ntest'] for s in splits),
        n_tie=sum(int(a['select_mid']>0) for a in rows)))
if __name__=='__main__':main()
