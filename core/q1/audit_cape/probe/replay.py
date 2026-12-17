"""Disjoint-electrode, two-template decisions replayed from the archived observations.
No imports from decision, cape, challenge, or any production fitter."""
from pathlib import Path
import os,sys,functools,json,hashlib
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[k]='1'
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
import numpy as np
import pandas as pd
from irls import GRID,KNOWN,NONE,Refit
from geometry_check import G,green,identical
from r5_layout import restriction

PUMP=GRID.index((12,5))
HALVES=['shallow_to_deep','deep_to_shallow','west_to_east','east_to_west']
BANDS=[f'{a:02}_{a+5:02}' for a in [7,13,19,25]]
BUDGETS=['1','4','12','32','all']
METRICS=['select_I','select_mid','select_P','MAE_B','MAE_I','MAE_P','MAE_mid','MAE_rule','D','E','perfect_end',
         'mid_minus_best','mid_minus_rule','I_minus_rule','B_minus_rule','oracle_gap','adv_I']
def digest(v):return hashlib.sha256(np.asarray(v,dtype='<i8').tobytes()).hexdigest()
def plan(d,ok,depth,more):
    tr=np.flatnonzero(ok&(d.well>2).all(1))
    cross=ok&(d.fold_id==1)
    shallow=cross&(depth.max(1)<=18);deep=cross&(depth.min(1)>=19)
    west=ok&(d.well==1).all(1);east=ok&(d.well==2).all(1)
    args=[(shallow,deep),(deep,shallow),(west,east),(east,west)]
    if more:
        for top in [7,13,19,25]:
            inside=(depth>=top)&(depth<top+6)
            args.append((cross&inside.all(1),cross&(~inside).all(1)))
    for i,(pr,ts) in enumerate(args):
        a,b=np.flatnonzero(pr),np.flatnonzero(ts)
        assert min(len(tr),len(a),len(b))>0
        ta,pa,ea=[set(d.q[x].ravel()) for x in (tr,a,b)]
        assert ta.isdisjoint(pa) and ta.isdisjoint(ea) and pa.isdisjoint(ea)
        assert np.intersect1d(d.well[tr],d.well[np.r_[a,b]]).size==0
        if i>=4:
            assert len(a)+len(b)<=cross.sum()
        yield i,tr,a,b

@functools.lru_cache(None)
def draws(i,n):
    rng=np.random.Generator(np.random.PCG64(764918+i))
    out=np.array([rng.permutation(n) for _ in range(1024)])
    assert np.all(np.sort(out,axis=1)==np.arange(n))
    return out

def votes(x):
    a=np.asarray(x).reshape(-1)
    # I lower absolute loss iff the signed difference is positive.
    positive=np.sum(a>1.e-10);negative=np.sum(a< -1.e-10)
    return np.array([positive,len(a)-positive-negative,negative],float)/len(a)

def decide(i,ordering,pred,packed):
    assert pred.shape==(len(packed),3) and np.isfinite(packed).all()
    n=len(packed)
    advantage=abs(packed-pred[:,2])-abs(packed-pred[:,1])
    assert np.all(abs(advantage)<=abs(pred[:,2]-pred[:,1])+1e-12)
    assert np.array_equal(np.sort(ordering),np.arange(n))
    answers=[]
    for label in BUDGETS:
        b=n if label=='all' else int(label)
        if b>n:
            for kind in ['separation','uniform']:
                answers.append((label,kind,b,0,None))
            continue
        best=votes(advantage[ordering[:b]].mean())
        if b==1:random=votes(advantage);samples=n
        elif b==n:random=best;samples=1
        else:
            random=votes(np.mean(advantage[draws(i,n)[:,:b]],axis=1));samples=1024
        for kind,samp,z in [('separation',1,best),('uniform',samples,random)]:
            assert np.isclose(z.sum(),1.) and (z>=0).all()
            answers.append((label,kind,b,samp,z))
    return answers

def score(pred,obs):
    bg,i,p=pred.T;mid=.5*(i+p)
    loss=np.mean(abs(np.column_stack((i,mid,p))-obs[:,None]),axis=0)
    li,lm,lp=loss
    lb=np.mean(abs(bg-obs))
    radius=.5*np.mean(abs(i-p));lo=np.minimum(i,p);hi=np.maximum(i,p)
    outside=np.mean(abs(obs-np.clip(obs,lo,hi)))
    assert abs(outside-((li+lp)*.5-radius))<=1e-11 and abs(li-lp)<=2*radius+1e-11
    return dict(MAE_B=lb,MAE_I=li,MAE_mid=lm,MAE_P=lp,D=radius,E=outside,perfect_end=min(li,lp),
                mid_minus_best=lm-min(li,lp),adv_I=lp-li),loss

def freeze():
    d,_,_=restriction()
    with np.load(G/'operators'/'primary.npz') as z: xyz=z['xyz']
    depth=xyz[d.q,2].astype(int);g,cancel=green(d.q,xyz)
    staged=[];splits=[];geometries=[];coeff_gap=0.;gradient=0.;column_gap=0.;purges=0;actions=[]
    for tag in ['primary','no_OE','refined','R5']:
        op='refined' if tag=='refined' else 'primary'
        with np.load(G/'operators'/(op+'.npz')) as z:
            identical(d.q,z['q']);identical(xyz,z['xyz'])
            raw=z['raw'];d.S=z['S']
        accepted=(cancel>=.01)&(abs(raw/g-1)<=.25)&(raw/g>0)
        assert (d.common&~accepted).sum()==0
        fit=Refit(d)
        col=fit.phys[:,2+KNOWN]-fit.phys[:,2+PUMP]
        for name,(day,phase,flag) in d.meta.items():
            use=d.eligible[name,'R5' if tag=='R5' else 'fixed']&accepted
            all_splits=list(plan(d,use,depth,tag in ('primary','R5')))
            tr=all_splits[0][1]
            te=np.flatnonzero(use&(d.well<=2).all(1))
            assert not np.intersect1d(d.q[tr],d.q[te]).size
            column_gap=max(column_gap,float(np.max(abs(col[tr]))))
            labels=d.y[name];erased=np.full_like(labels,np.nan);erased[tr]=labels[tr]
            poison=np.full_like(labels,1.e7)+np.arange(len(labels));poison[tr]=labels[tr]
            def refit(packed):
                return fit.run(tr,te,[NONE,KNOWN,PUMP],packed,aux=tag!='no_OE')
            pred,beta,nit,grad=refit(erased[tr]);check=refit(poison[tr])[0]
            identical(pred,check)
            coeff_gap=max(coeff_gap,float(np.max(abs(beta[1]-beta[2]))));gradient=max(gradient,float(grad.max()))
            assert coeff_gap<1e-8 and column_gap<1e-10
            packed_predictions=np.full((len(labels),3),np.nan);packed_predictions[te]=pred
            for i,t,pr,final in all_splits:
                identical(tr,t)
                desc=(HALVES+BANDS)[i];design='cross' if i<2 else 'single' if i<4 else 'band'
                ids=dict(variant=tag,survey=name,day=day,phase=phase,flag=flag,direction=desc,design=design,
                         ntr=len(tr),nprobe=len(pr),ntest=len(final))
                resolution=abs(col[pr])
                order=np.array(sorted(range(len(pr)),key=lambda j:(-np.round(resolution[j],12),int(pr[j]))))
                top=pr[order[0]]
                assert float(resolution[order[0]])>=float(resolution.max())-2.e-12
                splits.append(dict(**ids,tr_hash=digest(tr),probe_hash=digest(pr),test_hash=digest(final),top_key=top+1,
                       first_gap=resolution[order[0]],mean_gap=resolution.mean(),
                       fit_probe_overlap=0,fit_test_overlap=0,probe_test_overlap=0))
                if tag=='primary' and i<4 and phase=='near' and not flag:
                    for rank,j in enumerate(order,1):
                        geometries.append(dict(**ids,rank=rank,key=pr[j]+1,sensitivity=resolution[j],
                           delta=packed_predictions[pr[j],1]-packed_predictions[pr[j],2]))
                frozen=erased.copy();frozen[pr]=labels[pr];assert np.isnan(frozen[final]).all()
                bogus=poison.copy();bogus[pr]=labels[pr]; assert np.min(bogus[final])>=1.e7
                first=decide(i,order,packed_predictions[pr],frozen[pr])
                second=decide(i,order,packed_predictions[pr],bogus[pr])
                assert len(first)==len(second)==10
                for (budget,kind,b,reps,z),other in zip(first,second):
                    assert (budget,kind,b,reps)==other[:4]
                    if z is None:assert other[-1] is None
                    else:identical(z,other[-1])
                    rec=dict(**ids,budget=budget,quota=b,rule=kind,samples=reps,available=int(z is not None))
                    rec.update(dict(zip(['select_I','select_mid','select_P'],z if z is not None else (np.nan,)*3)))
                    actions.append(rec)
                staged.append((ids,packed_predictions[final],final,first));purges+=1
    pd.DataFrame(splits).to_csv(HERE/'splits.csv',index=False)
    pd.DataFrame(geometries).to_csv(HERE/'main_geometry.csv',index=False)
    pd.DataFrame(actions).to_csv(HERE/'decisions.csv',index=False,na_rep='N/A')
    audit=dict(splits=purges,models_per_fit=3,training_replays=4*33,zero_electrode_overlap=True,
          label_erasure_canary_bitwise_identical=True,max_coef_gap=coeff_gap,max_rel_gradient=gradient,
          max_held_in_signature_diff=column_gap)
    return d,staged,audit

def final_scores(d,staged):
    rows=[]
    for ids,pred,te,actions in staged:
        obs=d.y[ids['survey']][te];assert np.isfinite(obs).all()
        summary,endpoints=score(pred,obs)
        for label,kind,b,count,z in actions:
            rec=dict(**ids,budget=label,quota=b,rule=kind,samples=count,available=int(z is not None))
            if z is None:rec.update({m:np.nan for m in METRICS})
            else:
                val=z@endpoints
                rec.update(select_I=z[0],select_mid=z[1],select_P=z[2],**summary,
                          MAE_rule=val,mid_minus_rule=summary['MAE_mid']-val,I_minus_rule=summary['MAE_I']-val,
                          B_minus_rule=summary['MAE_B']-val,oracle_gap=val-summary['perfect_end'])
            rows.append(rec)
    df=pd.DataFrame(rows)
    df.to_csv(HERE/'scores.csv',index=False,na_rep='N/A')
    return df

def pooled(df,by):
    g=df.groupby(by,sort=False,dropna=False)
    out=g[METRICS].mean();out['n_units']=g.size();out['available']=g.available.min()
    out.loc[out.available==0,METRICS]=np.nan
    return out.reset_index()
def main():
    d,staged,audit=freeze()
    df=final_scores(d,staged)
    audit['all_decisions_including_NA']=len(df);audit['available_decisions']=int(df.available.sum())
    for separate in [False,True]:
        axis=['variant','design']+(['direction'] if separate else [])+['budget','rule']
        selected=df.loc[df.flag==0]
        dates=pooled(selected,axis+['phase','day'])
        phases=pooled(dates,axis+['phase'])
        group=pooled(phases,axis)
        prefix='direction_' if separate else ''
        for label,tbl in [('dates',dates),('phases',phases),('equal_groups',group)]:
            tbl.to_csv(HERE/(prefix+label+'.csv'),index=False,na_rep='N/A')
    (HERE/'design_checks.json').write_text(json.dumps(audit,indent=2),encoding='utf-8')
    print(json.dumps(audit,indent=2))
if __name__=='__main__':main()
