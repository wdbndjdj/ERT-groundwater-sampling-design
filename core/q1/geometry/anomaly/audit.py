"""Independent checks on stored selections, certificates, counterexamples and TeX extracts."""
import argparse, itertools, json, math, re, subprocess, sys, tempfile
from pathlib import Path
from utility import HERE, Q, EPS, load, sha, read, table, report, np
from scipy.integrate import quad
from scipy.special import ndtr
from design import check_design, greedy, upper_bound
sys.path.insert(0,str(Q/'decision'))
import probe

def approx(a,b,tol=1.e-10):
    assert math.isclose(float(a),float(b),abs_tol=tol,rel_tol=tol),(a,b)

def archive():
    check_design()
    inputs=set()
    for fn in ('design_coarse','design_fine_panel','design_fine','utility_checks','replay_checks'):
        record=json.loads((HERE/(fn+'.json')).read_text(encoding='utf8'))
        for name,digest in record['sha256'].items():
            assert sha(Q/name)==digest,name
            inputs.add(name)
    p1,p2=[read(HERE/('design_'+v+'.csv')) for v in ('fine','fine_panel')]
    for a,b in zip(p1,p2,strict=True):
        a.pop('grid');b.pop('grid')
        assert a==b
    return dict(distinct_inputs=len(inputs),fine_panel_vs_complete_exact=len(p1))

def probability(a,b):
    # Y1,Y2 have independent N(a,1), N(b,1) laws. First/last terms integrate
    # Y2<=-b and Y2>=b. Between the cutoffs retain Y2 itself.
    assert a>b>0.
    def inner(t):
        return ndtr(-a-t)*np.exp(-.5*(t-b)**2)/np.sqrt(2*np.pi)
    val,err=quad(inner,-b,b,epsabs=1.e-15,epsrel=1.e-13)
    assert err<1.e-14
    result=ndtr(-2*b)*ndtr(b-a)+val+.5*ndtr(-a-b)
    # Reverse the integration order, conditioning on Y1 instead.
    def other(t):
        return ndtr(-b-t)*np.exp(-.5*(t-a)**2)/np.sqrt(2*np.pi)
    check=ndtr(-a-b)+quad(other,-b,b,epsabs=1.e-15,epsrel=1.e-13)[0]
    approx(check,result,1.e-14)
    return result

def examples():
    pa,pab,pac=ndtr(-4.),probability(4.,1.),probability(4.,.1)
    matched=ndtr(-np.sqrt(17.))
    assert matched<pa<pac<pab
    d=np.array([1.,.99,-.99]);F=np.array([[0.],[10.],[10.]])
    I=np.eye(3)+F@F.T
    order,scores=greedy(d,F)
    def J(idx):
        ix=np.asarray(idx);return d[ix]@np.linalg.solve(I[np.ix_(ix,ix)],d[ix])
    assert order[0]==0 and J([1,2])>scores[1]
    approx(J([1,2]),1.9602)
    # Non-submodularity: an opposing row increases, not decreases, the gain.
    assert J([1,2])-J([1])>J([2])
    rng=np.random.default_rng(20261216);checks=0;subsets=0
    for _ in range(400):
        n=17
        w=rng.random(n);w/=w.sum()
        m,d0,truth,dd,dm,dy=rng.normal(size=(6,n));d0[::5]=0
        def vote(r,d):return w@(abs(r+d)-abs(r-d))*.5
        h=vote(truth-m,d0);g=w@np.maximum(0.,abs(d0)-abs(truth-m))
        assert abs(vote(truth+dy-m-dm,d0+dd)-h)<=w@(abs(dy-dm)+abs(dd))+1.e-12
        for side in (-1,0,1):
            approx(w@(abs(truth-m)-abs(truth-m-side*d0)),side*h-abs(side)*g)
        # Adversarial error to erase the vote under an endpoint truth.
        for side in (-1,1):
            assert side*vote(side*d0+dy,d0)>=w@(abs(d0)-abs(dy))-1.e-12
            approx(side*vote(side*d0-side*d0,d0),0.)
        A=rng.normal(size=(n,4));z=rng.normal(size=4)
        rhs=np.linalg.norm(np.r_[dy,z])*np.linalg.norm(np.r_[w,abs(A).T@w])
        assert abs(vote(truth-m+dy+A@z,d0)-h)<=rhs+1.e-12
        assert vote(truth-m,0.*d0)==0.
        checks+=1
    # A common fitted offset can reverse the action; a true common shift of
    # response and both templates cannot. Arbitrarily large E needn't change h.
    zz=np.ones(n)
    for x in (3.,1.e5):approx(vote(x*zz,zz),1.)
    approx(vote(2*zz-4*zz,zz),-1.)
    approx(vote((2*zz+4*zz)-4*zz,zz),1.)
    for case in range(8):
        n=8;B=rng.normal(size=(n,4));b=rng.normal(size=n)
        M=np.eye(n)+B@B.T
        order,score=greedy(b,B)
        for k in (1,2,3,4,5,6,7,8):
            _,bound,z=upper_bound(b,B,k,order[:k])
            approx(np.sort((b-B@z)**2)[-k:].sum()+z@z,bound)
            test=[]
            for indexes in itertools.combinations(range(n),k):
                idx=list(indexes)
                test.append(b[idx]@np.linalg.solve(M[np.ix_(idx,idx)],b[idx]))
            assert score[k-1]<=max(test)+1.e-10 and max(test)<=bound+1.e-10
            subsets+=len(test)
    return dict(iid_error_1=pa,iid_error_12=pab,iid_error_13=pac,iid_matched_12=matched,
        correlated_greedy_2=scores[1],correlated_best_2=J([1,2]),random_utility=checks,
        enumerated_random_subsets=subsets)

def decode(s,pool):
    ids=pool if s=='all' else np.array([int(i)-1 for i in s.split()])
    assert len(set(ids))==len(ids) and set(ids)<=set(pool)
    return ids

def synthetic(p,grid):
    ideal=Q/('decision/simulation/'+grid+'/ideal.csv')
    reference={(r['direction'],r['mode'],'iid'+str(int(float(r['sd']))),r['budget']):r for r in read(ideal)}
    assert len(reference)==80
    ranking={(r['direction'],r['budget']):r for r in read(HERE/'rankings.csv')
        if r['phase']=='near' and not int(r['flag'])}
    geo=read(Q/'decision/field/geometry.csv')
    userows=[r for r in geo if r['variant']=='primary' and r['survey']==ranking['deep_to_shallow','1']['survey']]
    pools={s:np.array([int(r['key'])-1 for r in userows if r['direction']==s]) for s in probe.DIRS}
    with np.load(Q/('decision/sources/'+grid+'/outcomes.npz')) as z:
        assert np.array_equal(z['q'],p.q) and np.all(z['ok'])
        Y=z['Y'];labels=list(z['labels'])
    rows=read(HERE/('design_'+grid+'.csv'))
    errors=[];werr=[];independent=0
    for row in rows:
        direction,level,noise,budget=[row[s] for s in ('direction','level','noise','k')]
        pool=pools[direction];n=len(pool)
        k=n if budget=='all' else int(budget)
        assert n==int(row['n'])
        b=(Y[labels.index('I_'+level),pool]-Y[labels.index('P_'+level),pool])/2.
        electrodes=np.unique(p.q[pool])
        Inc=np.array([np.isin(electrodes,line) for line in p.q[pool]],dtype=float)
        F=np.column_stack([Inc,2.*p.order[pool,0]])
        if noise!='coupled':
            F=F[:,:0];b=b/float(noise[-1])
        Sigma=np.eye(n)+F@F.T
        def information(idx):
            assert len(idx)==k
            # Independent square root rather than a full precision solve.
            use=np.flatnonzero(np.isin(pool,idx))
            v=np.linalg.solve(np.linalg.cholesky(Sigma[np.ix_(use,use)]),b[use])
            return v@v
        subset=decode(row['proxy_keys'],pool);best=decode(row['feasible_keys'],pool)
        if budget!='2':
            rank=ranking[direction,budget]
            assert np.array_equal(decode(rank['pre_keys'],pool),pool[:k])
            label='pre_keys' if noise!='coupled' else 'conditional_keys'
            assert np.array_equal(decode(rank[label],pool),subset)
        J0,Js,Jl=[information(idx) for idx in (pool[:k],subset,best)]
        for outcome,key in ((J0,'pre_J'),(Js,'proxy_J'),(Jl,'best_feasible')):
            approx(outcome,row[key])
            errors.append(abs(outcome-float(row[key])))
        z=np.array([float(a) for a in row['upper_witness'].split()])
        assert len(z)==F.shape[1]
        ub=z@z+np.sort((b-F@z)**2)[-k:].sum()
        approx(ub,row['dual_upper'])
        werr.append(abs(ub-float(row['dual_upper'])))
        assert ub>=Jl-1.e-9 and min(Jl-Js,Jl-J0)>-1.e-9
        if noise!='coupled':
            approx(Jl,np.sort(b*b)[-k:].sum())
            if budget!='2':
                ref=reference[direction,level,noise,budget]
                for actual,key in [(ndtr(-np.sqrt(J0)),'risk_coarse'),(ndtr(-np.sqrt(Jl)),'risk_optimal'),
                        (2*float(noise[-1])*np.sqrt(J0),'mean_difference_top'),
                        (2*float(noise[-1])*np.sqrt(Jl),'mean_difference_optimal')]:
                    approx(actual,ref[key],1.e-11)
                independent+=1
        elif k==1:approx(Jl,np.max(b*b/np.diag(Sigma)))
        elif k==2:
            score=0.
            for i in range(n-1):
                cov=Sigma[i,i+1:];v=Sigma[i,i];w=np.diag(Sigma)[i+1:]
                inc=(b[i+1:]-b[i]*cov/v)**2/(w-cov**2/v)
                score=max(score,b[i]**2/v+max(inc))
            approx(Jl,score)
        hi=Jl if int(row['exact_opt']) else ub
        approx(hi,row['upper'])
        for kind,value in (('',J0),('proxy_',Js)):
            approx(value/hi,row[kind+'eff_lower'])
            approx(value/Jl,row[kind+'eff_upper'])
            loss=ndtr(-np.sqrt(value))
            approx(loss,row['err_proxy' if kind else 'err_pre'])
            approx(loss-ndtr(-np.sqrt(Jl)),row[kind+'regret_lower'])
            approx(loss-ndtr(-np.sqrt(hi)),row[kind+'regret_upper'])
    assert independent==80 and len(rows)==144
    top=pools['deep_to_shallow'][:2]
    assert list(top+1)==[580,711]
    gap=(Y[labels.index('I_weak'),top]-Y[labels.index('P_weak'),top])
    variance=5+4*p.order[top,0]**2
    approx(gap[0],-gap[1],1.e-9)
    return dict(rows=len(rows),ideal_reference=independent,max_J_error=max(errors),
        max_witness_error=max(werr),ideal_sha256=sha(ideal),top_keys=top+1,variance=variance,
        first_pair_matched_errors=ndtr(-abs(gap)/2./np.sqrt(variance)))

def four_distance(x):
    # Independent O(n^3 log n) check on sorted triples and the closest admissible
    # fourth term. It never builds a matrix of 4-tuples or calls the pair search.
    u=np.sort(x);n=len(u);best=np.inf
    for i in range(n-3):
        for j in range(i+1,n-2):
            z=np.arange(j+1,n-1)
            target=-(u[i]+u[j]+u[z])
            t=np.searchsorted(u,target)
            for index in (t,t-1):
                p=np.clip(index,z+1,n-1)
                best=min(best,np.min(abs(target-u[p])))
    return best/4.

def field(p):
    rec=lambda r:(r['survey'],r['direction'],r['budget'])
    records={rec(r):r for r in read(HERE/'replay.csv')}
    ranks={rec(r):r for r in read(HERE/'rankings.csv')}
    refs={rec(r):r for r in read(Q/'decision/field/scores.csv')
        if r['variant']=='primary' and r['rule']=='separation'}
    assert len(records)==660 and records.keys()==refs.keys()==ranks.keys()
    d,*_,good=probe.design(p)
    ties=direct=changed=both=0;exception=[];maxloss=0.;flags=0
    for t in p.targets:
        groups=list(probe.geometry_masks(p,t.fixed&good))
        tr=groups[0][1]
        panel=np.unique(np.concatenate([g[2] for g in groups]))
        forecasts=probe.templates(d,tr,panel,t.y[tr])
        for j,_,pr,ts in groups:
            X=forecasts[:,np.searchsorted(panel,pr)]
            vote=(abs(t.y[pr]-X[2])-abs(t.y[pr]-X[1]))
            sorted_votes=np.sort(vote)
            for budget in ('1','4','12','32','all'):
                key=t.meta['survey'],probe.DIRS[j],budget
                r=records[key];rank=ranks[key];ref=refs[key]
                k=len(pr) if budget=='all' else int(budget)
                lo,hi=sorted_votes[:k].mean(),sorted_votes[-k:].mean()
                approx(lo,2.*float(r['min_H']));approx(hi,2.*float(r['max_H']))
                loss={side:float(ref['MAE_'+lab]) for side,lab in ((1,'I'),(0,'mid'),(-1,'P'))}
                actions=set()
                if lo < -EPS: actions.add(-1)
                if hi > EPS: actions.add(1)
                if k<len(pr):
                    assert actions=={-1,1}
                    both+=1
                for name,kl in (('pre','pre_keys'),('new','conditional_keys')):
                    sub=decode(rank[kl],pr)
                    assert len(sub)==k
                    delta=vote[np.searchsorted(pr,sub)].mean()
                    side=1 if delta>EPS else -1 if delta< -EPS else 0
                    approx(delta,2*float(r[name+'_H']))
                    assert side==int(r[name+'_side'])
                    maxloss=max(maxloss,abs(float(r[name+'_loss'])-loss[side]))
                    approx(r[name+'_loss'],loss[side])
                    if side==0: actions.add(0)
                if int(r['pre_side'])!=int(r['new_side']):
                    changed+=1
                    if r['design']=='single' and r['phase']=='late' and not int(r['flag']):
                        assert r['direction']=='east_to_west' and (r['pre_side'],r['new_side'])==('1','-1')
                if '0' in (r['pre_side'],r['new_side']):
                    assert r['pre_side']==r['new_side']=='0' and j==1 and k==4
                    ties+=1;flags+=int(r['flag'])
                if r['tie_audit']=='direct_witness':
                    picked=decode(r['tie_keys'],pr)
                    assert len(picked)==k and abs(vote[np.searchsorted(pr,picked)].mean())<=EPS
                    direct+=1;actions.add(0)
                elif r['tie_audit']=='no_disjoint_pair_sum':
                    assert k==4
                    minabs=four_distance(vote)
                    assert minabs>EPS+1.e-13
                    exception.append(dict(key=key,minimum_abs_mean_gap=minabs))
                elif k==1 and np.min(abs(vote))<=EPS: actions.add(0)
                elif 1<k<len(pr) and lo<=EPS and hi>=-EPS:
                    assert 0 in actions or loss[0]>=min(loss[1],loss[-1])-EPS
                attainable=min(loss[side] for side in actions)
                for which in ('lb','ub'):
                    approx(attainable,r['attainable_loss_'+which])
                    for name in ('pre','new'):
                        approx(float(r[name+'_loss'])-attainable,r[name+'_regret_'+which])
    assert (ties,flags,direct,both,changed,len(exception))==(15,1,14,528,51,1)
    return dict(records=len(records),direction_budget_ties=ties,flagged_ties=flags,
        changed=changed,both_endpoints=both,direct_witnesses=direct,no_tie=exception,
        max_loss_difference=maxloss)

def text_checks():
    groups=read(HERE/'replay_phases.csv')
    records=read(HERE/'replay.csv')
    si=(HERE/'si.tex').read_text(encoding='utf8')
    lines=[line for line in si.splitlines() if re.search(r'& (Pre|Near|Passage|Late|Flagged) &',line)]
    assert len(lines)==10 and len(groups)==50
    for i,line in enumerate(lines):
        design='cross' if i<5 else 'single'
        parts=[s.strip() for s in line.replace('$','').replace('\\\\','').split('&')]
        phase=parts[1].lower()
        for budget,reported in zip(('1','4','12','32','all'),parts[2:],strict=True):
            entries=[r for r in records if r['budget']==budget and r['design']==design and
                (int(r['flag']) if phase=='flagged' else not int(r['flag']) and r['phase']==phase)]
            dayvalues=[]
            for day in set(r['day'] for r in entries):
                sv=[r for r in entries if r['day']==day]
                pair=[]
                for name in set(r['survey'] for r in sv):
                    values=[float(r['pre_loss'])-float(r['new_loss']) for r in sv if r['survey']==name]
                    assert len(values)==2
                    pair.append(np.mean(values))
                dayvalues.append(np.mean(pair))
            result=np.mean(dayvalues)
            ref=next(r for r in groups if (r['design'],r['phase'],r['budget'])==(design,phase,budget))
            approx(result,ref['pre_to_new'])
            assert ('0' if result==0 else f'{result:.4f}')==reported,(parts,result)
    health=[r for r in read(HERE/'whole_panel.csv') if not int(r['flag']) and r['phase']!='pre']
    assert len(health)==30 and all(int(r['n'])==387 for r in health)
    outside=np.median([float(r['outside_fraction']) for r in health])
    assert round(100*outside,1)==97.4 and sum(int(r['scale_feasible']) for r in health)==23
    assert sum(float(r['endpoint_mid_opportunity'])>EPS for r in health)==28
    assert sum(float(r['endpoint_both_opportunity'])>EPS for r in health)==23
    return dict(table_values=50,whole_panel_n=len(health),outside_fraction_median=outside)

def compile_tex():
    import pymupdf
    wrapper=r"""\documentclass[12pt,a4paper]{article}
\usepackage[margin=3cm]{geometry}
\usepackage{fontspec}\setmainfont{Times New Roman}
\usepackage{amsmath,amssymb,booktabs,natbib}
\begin{document}
\section{Main-text extract}
\input{main}
\section{Supplementary information}
\input{si}
\bibliographystyle{plainnat}
\bibliography{anomaly}
\end{document}
"""
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        t=Path(tmp)
        for fn in ('main.tex','si.tex','anomaly.bib'):(t/fn).write_bytes((HERE/fn).read_bytes())
        (t/'proof.tex').write_text(wrapper,encoding='utf8')
        command=['tectonic','-C','--keep-logs','proof.tex']
        p=subprocess.run(command,cwd=t,capture_output=True,text=True,encoding='utf8')
        assert p.returncode==0,p.stderr[-2000:]
        log=(t/'proof.log').read_text(encoding='utf8',errors='replace')
        bad=[s for s in log.splitlines() if any(x in s for x in ('Overfull','undefined','Missing character','multiply defined'))]
        assert not bad,bad
        with pymupdf.open(t/'proof.pdf') as doc:
            pages=len(doc)
            idx=next(i for i,page in enumerate(doc) if '0.2061' in page.get_text() and '0.0346' in page.get_text())
            assert all('??' not in page.get_text() for page in doc)
    return dict(command=' '.join(command),exit_code=0,pages=pages,table_page=idx+1,
        overfull_undefined_missing_duplicate=bad)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--tex',action='store_true')
    args=parser.parse_args()
    p=load()
    results=dict(inputs=archive(),cases=examples(),field=field(p),
        synthetic={g:synthetic(p,g) for g in ('coarse','fine')},text=text_checks())
    if args.tex:
        results['compilation']=compile_tex()
        results['sha256']={p.name:sha(p) for p in HERE.iterdir()
            if p.is_file() and p.name not in ('audit.json','MANIFEST.csv')}
        report(HERE/'audit.json',results)
        entries=[dict(file=p.name,bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(HERE.iterdir())
            if p.is_file() and p.name!='MANIFEST.csv']
        table(HERE/'MANIFEST.csv',entries)
        for entry in read(HERE/'MANIFEST.csv'):
            assert sha(HERE/entry['file'])==entry['sha256']
        results.pop('sha256')
    print(json.dumps(results,indent=2,default=lambda x:x.tolist()))
