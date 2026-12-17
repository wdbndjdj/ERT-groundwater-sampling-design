"""Retrospective change of probe order only, keeping all original I/P decisions for audit."""
import sys,itertools,functools
from design import Q,HERE,check_design,loadings,greedy,ALL_DIRS,sha,np,read,report,table
sys.path.insert(0,str(Q/'decision'))
import probe
from common import digest
from utility import EPS

SRC=Q/'decision/field'
BUDGETS=('1','4','12','32','all')

def rankings(p,d,idx):
    initial,gap=probe.rank_geometry(d,idx)
    ordered=idx[initial]
    x=d.z[ordered,13]-d.z[ordered,103]
    F=loadings(p.q[ordered],p.order[ordered,0])
    C=np.eye(len(ordered))+F@F.T
    prop,score=greedy(x,F,tie_rel=1.e-12)
    exact_order=greedy(x,F,tie_rel=0.)[0]
    orig=initial
    assert np.array_equal(np.sort(prop),np.arange(len(idx)))
    nominal=np.round(abs(x),12)
    tied=[len(s) for v in np.unique(nominal) if len(s:=np.flatnonzero(nominal==v))>1]
    vrt=np.diag(C)
    equal_var_dif=sum(np.ptp(vrt[nominal==v])>1.e-10 for v in np.unique(nominal))
    tol=1.e-12*max(x*x/vrt)
    maxerr=0.;tied_steps=0
    # Direct solve for the first 32 innovations, independent of the recursive update.
    for j in range(32):
        sel=prop[:j];rem=np.setdiff1d(np.arange(len(idx)),sel)
        if j:
            K=C[np.ix_(sel,sel)];X=C[np.ix_(sel,rem)]
            W=np.linalg.solve(K,X)
            mu=x[rem]-W.T@x[sel]
            variance=vrt[rem]-(W*X).sum(0)
            assert min(variance)>0
        else:mu=x[rem];variance=vrt[rem]
        inc=mu**2/variance
        winners=rem[inc>=max(inc)-tol]
        tied_steps+=len(winners)>1
        assert prop[j]==winners[0]
        maxerr=max(maxerr,abs((score[j]-(score[j-1] if j else 0.))-inc[np.flatnonzero(rem==prop[j])[0]]))
    assert maxerr<1.e-10
    cache={}
    for budget in BUDGETS:
        k=int(budget) if budget!='all' else len(idx)
        old=orig[:k];new=initial[prop[:k]]
        assert len(old)==len(new)
        sc=lambda u: x[u]@np.linalg.solve(C[np.ix_(u,u)],x[u])
        if budget=='all':old=new=np.arange(len(idx))
        cache[budget]=(old,new,dict(n_probe=len(idx),n_unique_gap=len(np.unique(nominal)),nominal_tie_groups=len(tied),
            nominal_tied_rows=sum(tied),ties_unequal_variances=equal_var_dif,initial_rounded_ties_first32=int(tied_steps),
            first_derivative_key=ordered[0]+1,first_conditional_key=ordered[prop[0]]+1,overlap=len(set(old)&set(new)),
            old_derivative_info=sc(np.arange(k)),conditional_derivative_info=score[k-1],
            new_set_different_without_rounding=int(set(prop[:k])!=set(exact_order[:k])),
            variance_min=min(vrt),variance_max=max(vrt),innovation_abs_error=maxerr,
            pre_keys=' '.join(str(i+1) for i in idx[old]) if budget!='all' else 'all',
            conditional_keys=' '.join(str(i+1) for i in idx[new]) if budget!='all' else 'all'))
    return cache

def choice(y,pred,sel):
    I,P=pred[1:,sel];r=y[sel]-(I+P)*.5;d=(I-P)*.5
    half=np.mean(np.sign(d)*np.clip(r,-abs(d),abs(d)))
    diff=np.mean(abs(y[sel]-P)-abs(y[sel]-I))
    assert abs(2*half-diff)<1.e-10
    s=int(diff>EPS)-int(diff< -EPS)
    assert s==int(probe.decision(diff))
    return s,half

def margin(y,pred,k):
    """Necessary and sufficient endpoint feasibility at a fixed quota. Ties need separate handling."""
    I,P=pred[1:];m=(I+P)*.5;d=(I-P)*.5
    votes=np.sign(d)*np.clip(y-m,-abs(d),abs(d))
    sorted_votes=np.sort(votes)
    lo=sorted_votes[:k].mean();hi=sorted_votes[-k:].mean()
    # The interval is a necessary but not generally sufficient test for a tied subset.
    possible_tie=(lo<=EPS/2 and hi>=-EPS/2)
    if k==1:possible_tie=np.any(abs(votes)<=EPS/2)
    return dict(min_H=lo,max_H=hi,I_reachable=int(hi>EPS/2),P_reachable=int(lo< -EPS/2),
        tie_not_excluded=int(possible_tie))

def threshold(H,p,idx):
    # Upper bound on the Lipschitz constant under the declared marginal covariance.
    F=loadings(p.q[idx],p.order[idx,0])
    L=np.sqrt(1./len(idx)+np.sum(np.mean(abs(F),axis=0)**2))
    return max(0.,abs(H)-EPS/2)/L

@functools.lru_cache(maxsize=20)
def tuples(n,m):
    return np.array(list(itertools.combinations(range(n),m)),dtype=int)

def tie_witness(loss,k):
    """Hindsight only. Positive witnesses need direct rechecking; nonexistence only for k=4."""
    n=len(loss)
    if k in (1,n):return (np.flatnonzero(abs(loss)<=EPS)[:1] if k==1 else np.arange(n)),True
    assert k in (4,12,32)
    cap=EPS*k
    p=tuples(n,2);u=loss[p].sum(1)
    # First seek non-overlapping, electrically cancelling pairs.
    hit=[]
    for i in np.argsort(abs(u)):
        if abs(u[i])>EPS:break
        if not set(p[i])&set(hit):hit.extend(p[i])
        if len(hit)==k: return np.array(hit),True
    if k==4:
        # Exhaustive disjoint 2+2 sums. Widen the search to avoid floating-point omissions.
        order=np.argsort(u);v=u[order]
        lc=np.searchsorted(v,-u-2*cap);rc=np.searchsorted(v,-u+2*cap,side='right')
        for a in np.flatnonzero(rc>lc):
            for b in order[lc[a]:rc[a]]:
                test=np.r_[p[a],p[b]]
                if len(np.unique(test))==4 and abs(np.mean(loss[test]))<=EPS:return test,True
        return None,True
    rng=np.random.default_rng(123687+k+n)
    # For larger budgets construct, rather than presume, a tie. No claim of
    # nonexistence if the budgeted witness search fails.
    for _ in range(64):
        m=3 if n>100 else 4
        order=rng.permutation(n)
        # Keep the partial sum near zero so that the last 2m votes can balance it.
        base=[];balance=0.
        remaining=list(order)
        for j in range(k-2*m):
            index=next((u for u,v in enumerate(remaining) if balance*loss[v]<=0.),0)
            base.append(remaining.pop(index));balance+=loss[base[-1]]
        base=np.asarray(base);a,b=np.array_split(remaining,2)
        left=tuples(len(a),m);right=tuples(len(b),m)
        s=loss[a][left].sum(1)+loss[base].sum()
        t=loss[b][right].sum(1);so=np.argsort(t)
        idx=np.searchsorted(t[so],-s-cap*.98)
        ii=np.flatnonzero(idx<len(t))
        if len(ii):
            q=np.argmin(abs(s[ii]+t[so[idx[ii]]]))
            h=ii[q];test=np.r_[base,a[left[h]],b[right[so[idx[h]]]]]
            if abs(np.mean(loss[test]))<=EPS:return test,True
    return None,False

def reduce(rows):
    groups=[]
    for design in ('cross','single'):
        for phase in ('pre','near','passage','late','flagged'):
            def use(r):return bool(r['flag']) if phase=='flagged' else r['phase']==phase and not r['flag']
            for budget in BUDGETS:
                a=[r for r in rows if r['design']==design and r['budget']==budget and use(r)]
                days=sorted({r['day'] for r in a})
                assert len(a)==2*len({r['survey'] for r in a}) and days
                def avg(key):
                    return np.mean([np.mean([r[key] for r in a if r['day']==day]) for day in days])
                s=dict(design=design,phase=phase,budget=budget,directions_files=len(a),dates=len(days))
                for key in ('pre_loss','new_loss','B','mid','oracle','pre_to_new','pre_gain_mid',
                       'new_gain_mid','pre_gain_B','new_gain_B','pre_gain_both','new_gain_both','best_gain_both'):
                    s[key]=avg(key)
                for rule in ('pre','new'):
                    for side in (-1,0,1):
                        s[rule+'_'+{-1:'P',0:'tie',1:'I'}[side]]=sum(r[rule+'_side']==side for r in a)
                    s[rule+'_both']=sum(r[rule+'_gain_both']>EPS for r in a)
                s.update(wins=sum(r['pre_to_new']>EPS for r in a),losses=sum(r['pre_to_new']< -EPS for r in a),
                    unchanged=sum(abs(r['pre_to_new'])<=EPS for r in a),
                    changed=sum(r['new_side']!=r['pre_side'] for r in a))
                if phase!='flagged':
                    ref=next(v for v in read(SRC/'phases.csv') if v['variant']=='primary' and v['design']==design and
                        v['budget']==budget and v['phase']==phase and v['rule']=='separation')
                    assert abs(s['pre_loss']-float(ref['MAE_rule']))<1.e-10
                groups.append(s)
    table(HERE/'replay_phases.csv',groups)
    for s in groups:
        if s['phase'] in ('pre','flagged'):continue
        print(s['design'],s['phase'],s['budget'],*[round(s[k],5) for k in ('pre_to_new','pre_gain_mid','new_gain_mid','new_gain_B')],
              s['wins'],s['losses'],s['new_tie'])

def main():
    check_design()
    p=probe.load();d,S,H,U,G,good=probe.design(p)
    assert list(ALL_DIRS)==probe.DIRS
    ref={(r['survey'],r['direction'],r['budget']):r for r in read(SRC/'scores.csv')
        if r['variant']=='primary' and r['rule']=='separation'}
    split={(r['survey'],r['direction']):r for r in read(SRC/'splits.csv') if r['variant']=='primary'}
    cache={};ranks=[];decisions=[];rows=[];maxerr=0.
    # Complete every ranking without reading any template amplitudes.
    for t in p.targets:
        for j,tr,pr,ts in probe.geometry_masks(p,t.fixed&good):
            key=digest(pr)
            if key not in cache:cache[key]=rankings(p,d,pr)
            for b in BUDGETS:
                ranks.append(dict(**t.meta,direction=ALL_DIRS[j],probe_hash=key,budget=b,**cache[key][b][2]))
    for t in p.targets:
        groups=list(probe.geometry_masks(p,t.fixed&good));tr=groups[0][1]
        panel=np.unique(np.concatenate([pr for j,train,pr,ts in groups]))
        pred=probe.templates(d,tr,panel,t.y[tr])
        for j,train,pr,ts in groups:
            assert np.array_equal(train,tr)
            direction=ALL_DIRS[j];meta=dict(**t.meta,direction=direction,design='cross' if j<2 else 'single')
            verify=split[t.meta['survey'],direction]
            assert [digest(v) for v in (tr,pr,ts)]==[verify[k] for k in ('tr_hash','probe_hash','test_hash')]
            vp=pred[:,np.searchsorted(panel,pr)]
            vt=pred[:,np.searchsorted(panel,ts)]
            for b in BUDGETS:
                old,new,s=cache[digest(pr)][b]
                prior,u=choice(t.y[pr],vp,old);candidate,v=choice(t.y[pr],vp,new)
                baseline=ref[t.meta['survey'],direction,b]
                assert prior==int(float(baseline['select_I'])-float(baseline['select_P']))
                if b=='all':assert prior==candidate
                bounds=margin(t.y[pr],vp,len(old))
                for side in (prior,candidate):
                    assert bounds[{1:'I_reachable',-1:'P_reachable',0:'tie_not_excluded'}[side]]
                decisions.append((dict(**meta,budget=b,pre_side=prior,new_side=candidate,pre_H=u,new_H=v,
                    pre_radius=threshold(u,p,pr[old]),new_radius=threshold(v,p,pr[new]),**bounds),vt,ts,baseline,
                    np.abs(t.y[pr]-vp[2])-np.abs(t.y[pr]-vp[1]),pr))
    # The actual test labels are accessed only after both decisions are made.
    lookup={t.meta['survey']:t.y for t in p.targets}
    for rec,vt,ts,baseline,loss,pr in decisions:
        y=lookup[rec['survey']][ts]
        B,I,P=vt;m=(I+P)/2;d=(I-P)/2
        score=lambda z: np.mean(abs(y-z))
        B0,M,U,V=map(score,(B,m,I,P))
        H=.5*(V-U);G=.5*(U+V)-M
        old=score(m+rec['pre_side']*d);new=score(m+rec['new_side']*d)
        errors=[abs(v-float(baseline[k])) for k,v in zip(('MAE_B','MAE_I','MAE_P','MAE_mid','MAE_rule'),(B0,U,V,M,old))]
        maxerr=max(maxerr,*errors)
        for lab,L in (('pre',old),('new',new)):
            side=rec[lab+'_side']
            maxerr=max(maxerr,abs((M-L)-(side*H-abs(side)*G)))
        feasible=[U for _ in range(rec['I_reachable'])]+[V for _ in range(rec['P_reachable'])]
        if 0 in (rec['pre_side'],rec['new_side']):feasible.append(M)
        relaxed=feasible+[M for _ in range(rec['tie_not_excluded'])]
        lo=min(relaxed);hi=min(feasible)
        assert lo<=hi and hi<=min(old,new)+1.e-10
        rec['tie_audit']='not_needed';rec['tie_keys']=''
        if hi-lo>1.e-10:
            k=int(rec['budget'])
            test,done=tie_witness(loss,k)
            if test is not None:
                assert len(np.unique(test))==len(test)==k and abs(np.mean(loss[test]))<=EPS
                hi=lo
                rec['tie_audit']='direct_witness'
                rec['tie_keys']=' '.join(str(i+1) for i in sorted(pr[test]))
            elif done:
                assert k==4
                rec['tie_audit']='no_disjoint_pair_sum'
                lo=hi
            else:rec['tie_audit']='unresolved'
        if rec['budget'] in ('1','all'):
            if rec['budget']=='1' and rec['tie_not_excluded']:hi=lo
            assert abs(lo-hi)<1.e-10
        rows.append(dict(**rec,B=B0,mid=M,oracle=min(U,V),pre_loss=old,new_loss=new,pre_to_new=old-new,
            attainable_loss_lb=lo,attainable_loss_ub=hi,pre_regret_lb=max(0.,old-hi),pre_regret_ub=max(0.,old-lo),
            new_regret_lb=max(0.,new-hi),new_regret_ub=max(0.,new-lo),
            pre_gain_mid=M-old,new_gain_mid=M-new,pre_gain_B=B0-old,new_gain_B=B0-new,
            pre_gain_both=min(M,B0)-old,new_gain_both=min(M,B0)-new,best_gain_both=min(M,B0)-min(U,V)))
    assert len(rows)==len(ref)==len(ranks)==660 and maxerr<1.e-10
    table(HERE/'replay.csv',rows);table(HERE/'rankings.csv',ranks)
    reduce(rows)
    inputs=[HERE/'replay.py',HERE/'utility.py',HERE/'design.py',HERE/'FIELD_ADDITION.md',Q/'decision/probe.py',
        Q/'external_na/derived/resistance.csv',Q/'cape/operators/primary.npz',SRC/'scores.csv',SRC/'phases.csv',SRC/'splits.csv']
    info=dict(n=len(rows),pools=len(cache),reference_max_error=maxerr,pre_ties=sum(r['pre_side']==0 for r in rows),
        new_ties=sum(r['new_side']==0 for r in rows),new_set_changes_after_rounding=sum(r['new_set_different_without_rounding'] for r in ranks),
        changed=sum(r['new_side']!=r['pre_side'] for r in rows),direct_innovation_error=max(r['innovation_abs_error'] for r in ranks),
        exact_hindsight_loss=sum(abs(r['attainable_loss_lb']-r['attainable_loss_ub'])<1.e-10 for r in rows),
        both_endpoints_reachable=sum(r['I_reachable']*r['P_reachable'] for r in rows))
    print(info)
    info['sha256']={p.relative_to(Q).as_posix():sha(p) for p in inputs}
    report(HERE/'replay_checks.json',info)

if __name__=='__main__':main()
