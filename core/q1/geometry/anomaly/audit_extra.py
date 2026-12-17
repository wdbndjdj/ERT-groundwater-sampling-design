"""Independent validation of the optional selector/drift extension. No field values exported."""
import argparse, json, sys, tempfile, subprocess
from pathlib import Path
from utility import HERE,Q,load,np,read,report,sha,EPS
from scipy.optimize import brentq
from scipy.special import ndtr
sys.path.insert(0,str(Q/'decision'))
import probe

def same(a,b,tol=1.e-9):
    assert abs(float(a)-float(b))<=tol*max(1.,abs(float(a))),(a,b)

def keys(s,default):
    return default if s=='all' else np.fromstring(s,dtype=int,sep=' ')-1

def profile(p,idx):
    contacts=p.q[idx]
    Z=np.array([np.isin(np.unique(contacts),row) for row in contacts],dtype=float)
    F=np.column_stack([Z,2*p.order[idx,0]])
    return F

def matched(a,F):
    return a-F@np.linalg.solve(np.eye(F.shape[1])+F.T@F,F.T@a)

def inspect_field(p):
    record=lambda r:(r['survey'],r['direction'],r['budget'])
    rank={record(r):r for r in read(HERE/'rankings.csv')}
    field=read(HERE/'rule_field.csv')
    by={(*record(r),r['order'],r['rule']):r for r in field}
    assert len(by)==len(field)==3960
    d,*_,good=probe.design(p)
    count=0;roots=0;stable=0;unreachable=0
    for target in p.targets:
        sets=list(probe.geometry_masks(p,target.fixed&good))
        tr=sets[0][1]
        combined=np.unique(np.concatenate([r[2] for r in sets]))
        array=probe.templates(d,tr,combined,target.y[tr])
        for j,_,pr,ts in sets:
            B,I,P=array[:,np.searchsorted(combined,ts)]
            risks={s:np.mean(abs(target.y[ts]-((1+s)*I+(1-s)*P)/2.)) for s in (-1,0,1)}
            for k in ('1','4','12','32','all'):
                task=(target.meta['survey'],probe.DIRS[j],k)
                for order,k0 in (('pre','pre_keys'),('new','conditional_keys')):
                    idx=keys(rank[task][k0],pr)
                    u,v=array[1:,np.searchsorted(combined,idx)]
                    y=target.y[idx]
                    F=profile(p,idx);x=F[:,-1]
                    h=(u-v)/2.;r=y-(u+v)/2.
                    for rule,weight in (('mae',None),('unit',h),('coupled',matched(h,F))):
                        counted=by[(*task,order,rule)]
                        if weight is None:
                            ok=x!=0.
                            t=np.unique(np.r_[-1.,0.,1.,(u[ok]-y[ok])/x[ok],(v[ok]-y[ok])/x[ok]])
                            shifted=y+t[:,None]*x
                            vote=np.mean(abs(shifted-v)-abs(shifted-u),axis=1)
                            def evaluate(z):
                                return np.mean(abs(y+x*z-v)-abs(y+x*z-u))
                        else:
                            a=2.*weight/sum(abs(weight)) if np.any(weight) else np.zeros(len(idx))
                            t=np.array([-1.,0.,1.])
                            vote=(r+x*t[:,None])@a
                            def evaluate(z):return a@(r+x*z)
                        s=1 if evaluate(0.)>EPS else -1 if evaluate(0.)< -EPS else 0
                        assert s==int(counted['action'])
                        vals=vote[abs(t)<=1.]
                        choices=[]
                        if max(vals)>EPS:choices.append(1)
                        if min(vals)<-EPS:choices.append(-1)
                        if min(vals)<=EPS and max(vals)>=-EPS:choices.append(0)
                        assert s in choices and (0 in choices)==bool(int(counted['mid_available']))
                        assert bool(int(counted['can_flip_1']))==(s!=0 and -s in choices)
                        same(risks[s],counted['loss'])
                        same(min(risks[c] for c in choices),counted['loss_min_1'])
                        same(max(risks[c] for c in choices),counted['loss_max_1'])
                        if s==0:
                            assert counted['flip_status']=='start_tie' and counted['nearest_flip_abs']==''
                        elif weight is None:
                            idx0=np.flatnonzero(vote*s < -EPS)
                            if len(idx0):
                                nearest=idx0[np.argmin(abs(t[idx0]))]
                                other=nearest-int(np.sign(t[nearest]))
                                lo,hi=sorted([t[nearest],t[other]])
                                root=brentq(lambda a:s*evaluate(a)+EPS,lo,hi)
                                same(abs(root),counted['nearest_flip_abs'],1.e-7)
                                roots+=1
                            else:
                                assert counted['flip_status']=='never'
                                unreachable+=1
                        else:
                            slope=a@x
                            assert slope!=0.
                            same(abs((evaluate(0.)+s*EPS)/slope),counted['nearest_flip_abs'],1.e-7)
                        if (k=='all' and j>=2 and not target.meta['flag'] and order=='pre' and
                            target.meta['phase'] in ('passage','late') and rule in ('mae','coupled')):
                            assert choices==[s]
                            stable+=1
                        count+=1
    assert count==3960 and stable==88
    phase=read(HERE/'rule_phases.csv')
    assert len(phase)==300
    for a in phase:
        sub=[r for r in field if all(a[k]==r[k] for k in ('design','budget','order','rule')) and
             (int(r['flag']) if a['phase']=='flagged' else not int(r['flag']) and r['phase']==a['phase'])]
        assert len(sub)==int(a['tasks'])
        days=set(v['day'] for v in sub)
        for col in ('loss','change_vs_mae','attainable_harm_1','attainable_improvement_1'):
            mean=np.mean([np.mean([float(r[col]) for r in sub if r['day']==day]) for day in days])
            same(mean,a[col])
        if a['rule']=='coupled' and a['design']=='single' and a['budget']=='all':
            if a['phase']=='passage':assert int(a['losses_vs_mae'])==16 and round(float(a['change_vs_mae']),3)==-.066
            if a['phase']=='late':assert int(a['losses_vs_mae'])==15 and round(float(a['change_vs_mae']),3)==-.221
    return dict(records=count,phases=len(phase),verified_clip_roots=roots,clip_unreachable=unreachable,
        passage_late_single_all_stable=stable)

def inspect_synthetic(p):
    rng=np.random.Generator(np.random.PCG64(20261216))
    with np.load(Q/'decision/sources/fine/outcomes.npz') as op:
        labels=list(op['labels']);Y=op['Y']
    results=read(HERE/'rule_synthetic.csv')
    matrix={tuple(r[k] for k in ('direction','level','noise','budget','order','rule')):r for r in results}
    ranking={(r['direction'],r['budget']):r for r in read(HERE/'rankings.csv')
        if r['phase']=='near' and not int(r['flag'])}
    sid=ranking['deep_to_shallow','1']['survey']
    geo=[r for r in read(Q/'decision/field/geometry.csv') if r['variant']=='primary' and r['survey']==sid]
    n=8192;example=[];count=0
    for direction in probe.DIRS:
        pool=np.array([int(r['key'])-1 for r in geo if r['direction']==direction])
        F=profile(p,pool)
        for strength in ('weak','strong'):
            b=(Y[labels.index('I_'+strength),pool]-Y[labels.index('P_'+strength),pool])/2.
            for noise in ('iid1','iid3','coupled'):
                sd=3. if noise=='iid3' else 1.
                eps=sd*rng.standard_normal(size=(n,len(pool)))
                if noise=='coupled':eps+=rng.standard_normal(size=(n,F.shape[1]))@F.T
                z=b+eps
                for budget in ('1','4','12','32','all'):
                    prev={}
                    for order in ('pre','new'):
                        label='conditional_keys' if noise=='coupled' and order=='new' else 'pre_keys'
                        idx=np.flatnonzero(np.isin(pool,keys(ranking[direction,budget][label],pool)))
                        x=b[idx];M=F[idx];y=z[:,idx]
                        for rule,w in (('mae',None),('unit',x),('coupled',matched(x,M))):
                            row=matrix[direction,strength,noise,budget,order,rule]
                            if w is None:
                                score=np.mean(abs(y+x)-abs(y-x),axis=1);tol=EPS
                            else:
                                score=y@w;tol=0.
                                delta=M.T@w
                                variance=sd*sd*(w@w)+(delta@delta if noise=='coupled' else 0.)
                                same(row['error_exact'],ndtr(-(w@x)/np.sqrt(variance)),1.e-10)
                            test=(score< -tol).astype(float)+.5*(abs(score)<=tol)
                            if order=='pre':prev[rule]=test
                            diff=test-prev[rule]
                            same(row['mc_error'],test.mean())
                            same(row['mc_ties'],np.sum(test==.5))
                            same(row['mc_wrong'],np.sum(test==1.))
                            same(row['paired_change'],diff.mean())
                            same(row['paired_change_se'],np.sqrt((np.sum(diff**2)-n*diff.mean()**2)/(n*(n-1))))
                            if direction in probe.DIRS[-2:] and strength=='weak' and noise=='coupled' and budget=='32' and rule=='mae':
                                assert not np.any(test==.5)
                                example.append(int(test.sum()))
                            count+=1
    assert example==[128,218,131,182] and count==len(results)==720
    return dict(checked=count,w32_e32_clipped_errors=example,draws_per_panel=n)

def tex():
    wrapper=r"""\documentclass[12pt,a4paper]{article}
\usepackage[margin=3cm]{geometry}
\usepackage{fontspec}\setmainfont{Times New Roman}
\usepackage{amsmath,amssymb,booktabs}
\begin{document}
\input{extra}
\end{document}
"""
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        t=Path(tmp)
        (t/'proof.tex').write_text(wrapper,encoding='utf8')
        (t/'extra.tex').write_bytes((HERE/'extra.tex').read_bytes())
        p=subprocess.run(['tectonic','-C','--keep-logs','proof.tex'],cwd=t,text=True,capture_output=True,encoding='utf8')
        assert p.returncode==0,p.stderr[-2000:]
        log=(t/'proof.log').read_text(encoding='utf8',errors='replace')
        assert not any(k in log for k in ('Overfull','undefined','Missing character','multiply defined'))
        return dict(exit_code=0,clean=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--tex',action='store_true')
    args=parser.parse_args()
    p=load()
    result=json.loads((HERE/'rule_checks.json').read_text())
    for name,digest in result['sha256'].items():assert sha(Q/name)==digest
    audit=dict(field=inspect_field(p),synthetic=inspect_synthetic(p))
    if args.tex:audit['tex']=tex()
    print(audit)
    audit['sha256']={k:sha(HERE/k) for k in ('rule_field.csv','rule_phases.csv','rule_synthetic.csv',
        'rule_checks.json','selectors_extra.py','audit_extra.py','extra.tex')}
    report(HERE/'rule_audit.json',audit)
