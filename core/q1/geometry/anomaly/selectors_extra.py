"""Additional retrospective score rules and probe-only drift intervention."""
import json, math
from replay import probe, Q,HERE,read,report,table,EPS,np,sha,loadings,BUDGETS,ALL_DIRS
from scipy.special import ndtr

TAU=EPS/2
N=8192
RULES=('mae','unit','coupled')
ORDERS=('pre','new')

def side(v):
    return 1 if v>TAU else -1 if v< -TAU else 0

def decode(text,idx):
    a=idx if text=='all' else np.array([int(v)-1 for v in text.split()])
    assert len(np.unique(a))==len(a) and set(a)<=set(idx)
    return a

def clipped(r,d,x):
    """All knots, with a second computation using the difference of losses."""
    use=(x!=0.)&(d!=0.)
    a=abs(d)
    t=np.unique(np.r_[-1.,0.,1.,(-a[use]-r[use])/x[use],(a[use]-r[use])/x[use]])
    rt=r+t[:,None]*x
    values=np.mean(np.sign(d)*np.clip(rt,-a,a),axis=1)
    def direct(u):
        v=r+u*x
        return .5*np.mean(abs(v+d)-abs(v-d))
    # Check interpolation by independent interior evaluations.
    for index in np.unique(np.linspace(0,len(t)-2,min(len(t)-1,6),dtype=int)):
        h=.63*t[index]+.37*t[index+1]
        assert abs(direct(h)-np.interp(h,t,values))<1.e-9
    zero=np.searchsorted(t,0.)
    v=values[zero];s=side(v)
    assert abs(v-direct(0.))<1.e-10 and s==side(direct(0.))
    near=None
    if s:
        for way in (-1,1):
            pts=np.arange(zero,-1,-1) if way<0 else np.arange(zero,len(t))
            valid=np.flatnonzero(s*values[pts]<-TAU)
            if len(valid):
                ix=pts[valid[0]];prev=ix-way
                root=t[prev]+(-s*TAU-values[prev])*(t[ix]-t[prev])/(values[ix]-values[prev])
                assert abs(direct(root)+s*TAU)<1.e-9
                if near is None or abs(root)<abs(near):near=root
        # Outside the extreme knots all moving votes have saturated.
        for index,way in ((0,-1),(-1,1)):
            assert abs(values[index]-direct(t[index]+way))<1.e-9
    small=values[abs(t)<=1.]
    return v,small.min(),small.max(),near

def linear(r,d,x):
    den=np.sum(abs(d))
    if den==0.:return 0.,0.,0.,None
    w=d/den
    v=w@r;s=side(v);slope=w@x
    assert slope==0. or abs(slope)>1.e-13,('near-zero slope',slope)
    near=None if not s or slope==0. else (-s*TAU-v)/slope
    if near is not None:
        err=abs((w@(r+x*near))+s*TAU)
        assert err<1.e-9*max(1.,abs(near))
    assert abs(v-abs(slope)-min(w@(r+x),w@(r-x)))<1.e-10
    return v,v-abs(slope),v+abs(slope),near

def actions(lo,hi):
    ans=set()
    if lo < -TAU:ans.add(-1)
    if hi > TAU:ans.add(1)
    if lo<=TAU and hi>=-TAU:ans.add(0)
    return ans

def field(p):
    key=lambda row:(row['survey'],row['direction'],row['budget'])
    ref={key(r):r for r in read(HERE/'replay.csv')}
    rank={key(r):r for r in read(HERE/'rankings.csv')}
    test={key(r):r for r in read(Q/'decision/field/scores.csv') if r['variant']=='primary' and r['rule']=='separation'}
    assert ref.keys()==rank.keys()==test.keys() and len(ref)==660
    desc,*_,good=probe.design(p);selected=[]
    for t in p.targets:
        groups=list(probe.geometry_masks(p,t.fixed&good));tr=groups[0][1]
        pool=np.unique(np.concatenate([g[2] for g in groups]))
        forecast=probe.templates(desc,tr,pool,t.y[tr])
        for j,_,probe_pool,ts in groups:
            for budget in BUDGETS:
                task=t.meta['survey'],ALL_DIRS[j],budget
                for order in ORDERS:
                    keys=rank[task]['pre_keys' if order=='pre' else 'conditional_keys']
                    idx=decode(keys,probe_pool)
                    I,P=forecast[1:,np.searchsorted(pool,idx)]
                    d=.5*(I-P);r=t.y[idx]-.5*(I+P)
                    x=2*p.order[idx,0]
                    F=loadings(p.q[idx],x/2)
                    C=np.eye(len(d))+F@F.T
                    alpha=np.linalg.solve(C,d)
                    assert np.max(abs(C@alpha-d))<1.e-9
                    strategies=[clipped(r,d,x),linear(r,d,x),linear(r,alpha,x)]
                    for rule,(v,lo,hi,near) in zip(RULES,strategies):
                        s=side(v);available=actions(lo,hi)
                        if rule=='mae':assert s==int(ref[task][order+'_side'])
                        assert s in available
                        if s and near is not None and abs(abs(near)-1.)>1.e-8:
                            assert (-s in available)==(abs(near)<1.)
                        selected.append((task,order,rule,s,available,near))
    # Only at this point do we use the archived target losses.
    outputs=[]
    for task,order,rule,s,available,near in selected:
        rec=ref[task];base=test[task]
        losses={side:float(base['MAE_'+lab]) for side,lab in ((1,'I'),(-1,'P'),(0,'mid'))}
        B=float(base['MAE_B']);L=losses[s];mid=losses[0]
        low=min(losses[v] for v in available);high=max(losses[v] for v in available)
        if rule=='mae':assert abs(float(rec[order+'_loss'])-L)<1.e-10
        best=min(losses.values())
        outputs.append(dict(**{k:rec[k] for k in ('survey','day','phase','flag','design','direction','budget')},
            order=order,rule=rule,action=s,
            loss=L,mid_gain=mid-L,B_gain=B-L,both_gain=min(B,mid)-L,
            change_vs_mae=float(rec[order+'_loss'])-L,best_three_regret=L-best,
            mid_available=int(0 in available),can_flip_1=int(s!=0 and -s in available),
            nearest_flip_abs=abs(near) if near is not None else '',
            flip_status='start_tie' if not s else 'never' if near is None else 'finite',
            loss_min_1=low,loss_max_1=high,attainable_improvement_1=L-low,attainable_harm_1=high-L))
    assert len(outputs)==3960
    table(HERE/'rule_field.csv',outputs)
    phases=[]
    for des in ('cross','single'):
        for phase in ('pre','near','passage','late','flagged'):
            for budget in BUDGETS:
                for order in ORDERS:
                    for rule in RULES:
                        unit=[r for r in outputs if (r['design'],r['budget'],r['order'],r['rule'])==(des,budget,order,rule)
                           and (int(r['flag']) if phase=='flagged' else not int(r['flag']) and r['phase']==phase)]
                        dates=set(v['day'] for v in unit)
                        assert len(unit)==2*len(set(r['survey'] for r in unit)) and dates
                        def avg(k):return np.mean([np.mean([r[k] for r in unit if r['day']==v]) for v in sorted(dates)])
                        phases.append(dict(design=des,phase=phase,budget=budget,order=order,rule=rule,
                            tasks=len(unit),dates=len(dates),ties=sum(r['action']==0 for r in unit),
                            **{k:avg(k) for k in ('loss','mid_gain','B_gain','both_gain','change_vs_mae',
                              'best_three_regret','attainable_improvement_1','attainable_harm_1')},
                            wins_vs_mae=sum(r['change_vs_mae']>EPS for r in unit),
                            losses_vs_mae=sum(r['change_vs_mae']< -EPS for r in unit),
                            both_wins=sum(r['both_gain']>EPS for r in unit),
                            flip_within_1=sum(r['can_flip_1'] for r in unit),
                            no_flip_any_amplitude=sum(r['flip_status']=='never' for r in unit),
                            can_improve_1=sum(r['attainable_improvement_1']>EPS for r in unit),
                            can_worsen_1=sum(r['attainable_harm_1']>EPS for r in unit)))
    assert len(phases)==300
    table(HERE/'rule_phases.csv',phases)
    return outputs,phases

def synthetic(p):
    rng=np.random.Generator(np.random.PCG64(20261216))
    with np.load(Q/'decision/sources/fine/outcomes.npz') as z:
        labels=list(z['labels']);Y=z['Y'];assert np.all(z['ok']) and np.array_equal(z['q'],p.q)
    design={(r['direction'],r['level'],r['noise'],r['k']):r for r in read(HERE/'design_fine.csv')}
    rank={(r['direction'],r['budget']):r for r in read(HERE/'rankings.csv')
        if r['phase']=='near' and not int(r['flag'])}
    survey=rank['deep_to_shallow','1']['survey']
    geo=[r for r in read(Q/'decision/field/geometry.csv') if r['variant']=='primary' and r['survey']==survey]
    out=[]
    for direction in ALL_DIRS:
        pool=np.array([int(r['key'])-1 for r in geo if r['direction']==direction])
        F=loadings(p.q[pool],p.order[pool,0])
        V=np.eye(len(pool))+F@F.T
        for strength in ('weak','strong'):
            b=.5*(Y[labels.index('I_'+strength),pool]-Y[labels.index('P_'+strength),pool])
            for noise,sd in (('iid1',1.),('iid3',3.),('coupled',1.)):
                cov=V if noise=='coupled' else np.eye(len(pool))*sd**2
                obs=rng.normal(size=(N,len(pool)))*sd+b
                if noise=='coupled':obs+=rng.normal(size=(N,F.shape[1]))@F.T
                for budget in BUDGETS:
                    ref=design[direction,strength,noise,budget]
                    k=len(pool) if budget=='all' else int(budget)
                    previous={}
                    for order in ORDERS:
                        keys=pool[:k] if order=='pre' else decode(ref['proxy_keys'],pool)
                        idx=np.flatnonzero(np.isin(pool,keys));assert len(idx)==k
                        d=b[idx];C=cov[np.ix_(idx,idx)]
                        w=np.linalg.solve(V[np.ix_(idx,idx)],d)
                        matched='coupled' if noise=='coupled' else 'unit'
                        scores=np.mean(np.sign(d)*np.clip(obs[:,idx],-abs(d),abs(d)),axis=1)
                        records=[]
                        for rule,a in (('mae',None),('unit',d),('coupled',w)):
                            if a is None:
                                values=scores;tol=TAU;exact=''
                            else:
                                values=obs[:,idx]@a;tol=0.
                                exact=ndtr(-(a@d)/math.sqrt(a@C@a))
                                if rule==matched:
                                    expected=float(ref['err_pre' if order=='pre' else 'err_proxy'])
                                    assert abs(exact-expected)<1.e-10
                            loss=(values< -tol).astype(float)+.5*(abs(values)<=tol)
                            rate=loss.mean();se=loss.std(ddof=1)/np.sqrt(N)
                            if order=='pre':previous[rule]=loss
                            paired=loss-previous[rule]
                            if exact!='':assert abs(rate-exact)<max(8.*np.sqrt(exact*(1.-exact)/N),10./N)
                            records.append(dict(direction=direction,level=strength,noise=noise,budget=budget,
                                order=order,rule=rule,matched=int(rule==matched),error_exact=exact,
                                mc_error=rate,mc_se=se,mc_ties=int(np.sum(abs(values)<=tol)),
                                mc_wrong=int(np.sum(values< -tol)),trials=N,
                                paired_change=paired.mean(),paired_change_se=paired.std(ddof=1)/np.sqrt(N),
                                paired_better=int(np.sum(paired<0.)),paired_worse=int(np.sum(paired>0.))))
                        out.extend(records)
    assert len(out)==720
    table(HERE/'rule_synthetic.csv',out)
    return out

def main():
    assert sha(HERE/'RULE_ADDITION.md')==(HERE/'RULE_ADDITION.sha256').read_text().split()[0]
    p=probe.load()
    entries,phases=field(p)
    trials=synthetic(p)
    counts=[]
    for order in ORDERS:
        for rule in RULES:
            clean=[r for r in entries if not int(r['flag']) and r['phase']!='pre' and r['order']==order and r['rule']==rule]
            assert len(clean)==600
            counts.append(dict(order=order,rule=rule,n=len(clean),
                ties=sum(r['action']==0 for r in clean),can_flip_1=sum(r['can_flip_1'] for r in clean),
                no_flip_any_amplitude=sum(r['flip_status']=='never' for r in clean),
                can_improve_1=sum(r['attainable_improvement_1']>EPS for r in clean),
                can_worsen_1=sum(r['attainable_harm_1']>EPS for r in clean),
                wins_vs_mae=sum(r['change_vs_mae']>EPS for r in clean),
                losses_vs_mae=sum(r['change_vs_mae']< -EPS for r in clean)))
    inputs=[HERE/name for name in ('RULE_ADDITION.md','selectors_extra.py','design_fine.csv','rankings.csv','replay.csv',
        'replay.py','design.py','utility.py')]+[Q/'decision/field/scores.csv',Q/'decision/sources/fine/outcomes.npz',
        Q/'cape/operators/primary.npz',Q/'external_na/derived/resistance.csv']
    summary=dict(files_tasks=len(entries),phases=len(phases),synthetic=len(trials),no_pre_no_flags=counts,
        sha256={f.relative_to(Q).as_posix():sha(f) for f in inputs})
    report(HERE/'rule_checks.json',summary)
    print(json.dumps(counts,indent=2))

if __name__=='__main__':main()
