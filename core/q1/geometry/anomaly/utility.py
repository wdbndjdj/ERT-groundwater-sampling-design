"""Audit frozen absolute-loss actions; no new probe splits, model fits or training choices."""
import csv,hashlib,json,os,sys
from pathlib import Path
for k in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[k]='1'
sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
Q=HERE.parents[1]
sys.path.insert(0,str(Q/'cape'))
import numpy as np
from scipy.optimize import brentq
from cape_data import load
from common import table,read,report,digest

SOURCE=Q/'decision/field/scores.csv'
RUN=Q/'cape/runs/fixed_primary_1.25_nested'
DIRS=('west_to_east','east_to_west')
EPS=1.e-10

def sha(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def check_lock():
    assert sha(HERE/'DESIGN.md')==(HERE/'DESIGN.sha256').read_text().split()[0]

def checkmat(m,y,d,bg):
    """A continuous scale is a retrospective geometric diagnostic, never a fitted action."""
    mean=np.mean
    r=y-m
    a=abs(d)
    t=np.sign(d)*np.clip(r,-a,a)
    D=mean(a);H=mean(t)
    E=mean(np.maximum(abs(r)-a,0.))
    G=mean(np.maximum(a-abs(r),0.))
    fn=lambda s: float(mean(abs(r-s*d)))
    L0=fn(0);B=mean(abs(y-bg))
    threshold=min(L0,B)
    target=max(0.,L0-B)
    assert abs(L0-(E+D-G))<1.e-10
    for s in (-1,1):
        assert abs(fn(s)-(E+D-s*H))<1.e-10
        assert abs((threshold-fn(s))-(s*H-G-target))<1.e-10
    weighted_abs=np.maximum(t,0.).mean(),np.maximum(-t,0.).mean()
    assert abs(max(weighted_abs)*2.-D-(abs(H)-G))<1.e-10
    # Restrict to convex combinations. Zero-gap rows add constants to the profile.
    idx=a>0
    if np.any(idx):
        knots=np.clip(r[idx]/d[idx],-1.,1.)
        sort=np.argsort(knots)
        weights=a[idx][sort]
        med=float(knots[sort[np.searchsorted(np.cumsum(weights),.5*weights.sum())]])
        values=[fn(s) for s in np.unique(np.r_[-1.,knots,0.,1.])]
        assert abs(min(values)-fn(med))<1.e-9
    else:med=0.
    feasible=threshold-fn(med)>EPS
    lo=hi=''
    if feasible:
        def f(s):return fn(s)-threshold
        lo=-1. if f(-1.)<0. else brentq(f,-1.,med)
        hi=1. if f(1.)<0. else brentq(f,med,1.)
        assert lo<hi and f((lo+hi)*.5)<1.e-10
        for t0 in (-1.,-.75,-.5,-.25,0.,.25,.5,.75,1.):
            if abs(f(t0))>1.e-10:assert (lo<=t0<=hi)==(f(t0)<0.)
    return dict(D=D,E=E,H=H,G=G,L_mid=L0,L_B=B,outside_fraction=mean(abs(r)>a),
        endpoint_mid_opportunity=abs(H)-G,endpoint_both_opportunity=abs(H)-G-target,
        scale_feasible=int(feasible),scale_left=lo,scale_right=hi,
        I_strict=int(fn(1.)<threshold-EPS),P_strict=int(fn(-1.)<threshold-EPS))

def audit_panel(p):
    rows=[];sources=[]
    for t in p.targets:
        path=RUN/(t.meta['survey']+'_f1.npz')
        sources.append(path)
        with np.load(path) as a:
            tr,te,I,P,B=(a[key] for key in ('tr','te','K','pump','B'))
        assert not set(p.q[tr].ravel())&set(p.q[te].ravel())
        assert np.array_equal(np.flatnonzero(t.fixed&(p.fold==1)),te)
        stats=checkmat(.5*(I+P),t.y[te],.5*(I-P),B)
        rows.append(dict(**t.meta,n=len(te),**stats))
    table(HERE/'whole_panel.csv',rows)
    return rows,sources

def pool_variance(p,idx):
    """Lipschitz upper bound, not a stochastic calibration. Record 06 marginal covariance."""
    n=len(idx)
    diagonal=1./n
    incidence=np.bincount(p.q[idx].ravel(),minlength=len(p.xyz))/n
    drift=2.*np.mean(abs(p.order[idx,0]))
    return np.sqrt(diagonal+incidence@incidence+drift**2)

def field(p):
    base=[r for r in read(SOURCE) if r['variant']=='primary' and r['design']=='single']
    assert len(base)==33*2*5*2
    meta={t.meta['survey']:t for t in p.targets}
    splits={(r['survey'],r['direction']):r for r in read(SOURCE.with_name('splits.csv'))
        if r['variant']=='primary' and r['design']=='single'}
    other={(r['survey'],r['direction']):r for r in base if r['budget']=='all' and r['rule']=='separation'}
    rows=[];total_err=0.;ties=0
    for row in base:
        name=row['survey'];direction=row['direction'];st=meta[name].meta
        B,I,P,M,L,D,E,u,t,v=map(float,[row[k] for k in
           ('MAE_B','MAE_I','MAE_P','MAE_mid','MAE_rule','D','E','select_I','select_mid','select_P')])
        assert abs(u+v+t-1)<1.e-12 and min(u,v,t)>=0.
        H=.5*(P-I);G=.5*(P+I)-M
        assert min(E,D,G,D-G-abs(H))>=-1.e-10
        oracle_M=abs(H)-G;oracle_both=oracle_M-max(0.,M-B)
        gain=(u-v)*H-(u+v)*G
        err=max(abs(gain-(M-L)),abs(B-M+gain-(B-L)),abs(oracle_M-float(row['mid_minus_best'])),
           abs(min(B,M)-L-gain+max(0.,M-B)),abs(E+D-G-M),abs(L-min(I,P)-(abs(H)-(u-v)*H-t*G)))
        assert err<1.e-10
        total_err=max(total_err,err)
        if row['rule']=='separation' and t:ties+=1
        V=Lip=rad=''
        if row['budget']=='all':
            # The same full pool serves as target of the opposite direction.
            vrow=other[name,DIRS[1-DIRS.index(direction)]]
            V=.5*float(vrow['adv_I'])
            sign=int(V>EPS/2)-int(V< -EPS/2)
            assert sign==int(u-v) and (sign!=0 or t==1.)
            idx=np.flatnonzero(meta[name].fixed&(p.wq==DIRS.index(direction)).all(1))
            assert digest(idx)==splits[name,direction]['probe_hash']
            Lip=pool_variance(p,idx)
            rad=max(0.,abs(V)-EPS/2.)/Lip
        rows.append(dict(**st,direction=direction,budget=row['budget'],rule=row['rule'],H=H,G=G,E=E,D=D,
            M=M,B=B,critical=G+max(0.,M-B),oracle_M=oracle_M,oracle_both=oracle_both,
            gain_mid=gain,gain_B=B-M+gain,gain_both=gain-max(0.,M-B),
            tiebreak_mid=t,full_probe_H=V,Lipschitz_bound=Lip,radius_sufficient=rad))
    table(HERE/'single_utility.csv',rows)
    return rows,total_err,ties

def summary(rows):
    groups=[]
    for phase in ('pre','near','passage','late','flagged'):
        def use(row):return row['flag']==1 if phase=='flagged' else row['phase']==phase and not row['flag']
        for budget in ('1','4','12','32','all'):
            group=[r for r in rows if use(r) and r['budget']==budget and r['rule']=='separation']
            days=sorted({r['day'] for r in group})
            assert len(group)%2==0 and len(days)
            def avg(k):return np.mean([np.mean([r[k] for r in group if r['day']==d]) for d in days])
            entry=dict(phase=phase,budget=budget,n_dates=len(days),files=len(group)//2,
                **{k:avg(k) for k in ('D','E','G','critical','oracle_M','oracle_both','gain_mid','gain_B','gain_both')})
            for k in ('oracle_M','oracle_both','gain_mid','gain_B','gain_both'):
                entry['positive_'+k]=sum(r[k]>EPS for r in group)
            entry['min_radius']=min(r['radius_sufficient'] for r in group) if budget=='all' else ''
            entry['median_radius']=np.median([r['radius_sufficient'] for r in group]) if budget=='all' else ''
            if phase!='flagged':
                ref=next(r for r in read(SOURCE.with_name('phases.csv')) if r['variant']=='primary'
                    and r['design']=='single' and r['phase']==phase and r['budget']==budget and r['rule']=='separation')
                for a,b in (('gain_mid','mid_minus_rule'),('gain_B','B_minus_rule'),('oracle_M','mid_minus_best'),('E','E')):
                    assert abs(entry[a]-float(ref[b]))<1.e-10
            groups.append(entry)
    table(HERE/'single_summary.csv',groups)
    for r in groups:
        if r['budget'] in ('1','all'):print(r['phase'],r['budget'],*[round(r[k],5)
            for k in ('D','E','G','oracle_M','oracle_both','gain_mid','gain_B','gain_both')],
            r['positive_oracle_both'],r['positive_gain_both'])

def main():
    check_lock();p=load()
    panel,source=audit_panel(p)
    rows,maxerr,ties=field(p)
    summary(rows)
    clean=lambda r:not r['flag'] and r['phase']!='pre'
    a=[r for r in panel if clean(r)]
    b=[r for r in rows if clean(r) and r['rule']=='separation' and r['budget']=='all']
    one=[r for r in rows if clean(r) and r['rule']=='separation' and r['budget']=='1']
    assert len(a)==30 and len(b)==len(one)==60
    info=dict(single_checks=len(rows),max_identity_error=maxerr,separation_ties_in_330=ties,
        unflagged_panel=dict(n=len(a),outside_fraction_median=np.median([x['outside_fraction'] for x in a]),
           endpoint_wins_mid=sum(r['endpoint_mid_opportunity']>EPS for r in a),
           endpoint_wins_both=sum(r['endpoint_both_opportunity']>EPS for r in a),
           any_interior_wins_both=sum(r['scale_feasible'] for r in a)),
        unflagged_single=dict(n=len(b),oracle_mid=sum(r['oracle_M']>EPS for r in b),
            oracle_both=sum(r['oracle_both']>EPS for r in b),one_both=sum(r['gain_both']>EPS for r in one),
            all_both=sum(r['gain_both']>EPS for r in b),all_mid=sum(r['gain_mid']>EPS for r in b),
            all_mid_tie=sum(abs(r['gain_mid'])<=EPS for r in b),
            r_min=min(r['radius_sufficient'] for r in b),r_med=np.median([r['radius_sufficient'] for r in b]),
            r_max=max(r['radius_sufficient'] for r in b)))
    print(info)
    source.extend([HERE/'DESIGN.md',HERE/'utility.py',SOURCE,SOURCE.with_name('splits.csv'),SOURCE.with_name('phases.csv'),
        Q/'protocols/05_probe.md',Q/'protocols/06_nonlinear.md',Q/'cape/cape_data.py',Q/'external_na/derived/resistance.csv'])
    info['sha256']={p.relative_to(Q).as_posix():sha(p) for p in source}
    report(HERE/'utility_checks.json',info)

if __name__=='__main__':main()
