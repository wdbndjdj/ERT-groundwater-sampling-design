"""Symmetry-aware action for the Cape Cod holdout, and two-model absolute-loss radius."""
from __future__ import annotations
from transfer import *
from common import read,table,report,check
import hashlib
def permutation(k):
    x=ALT.copy()
    if k==1:x[:,0]=14.-x[:,0]
    if k==6:x[:,1]=10.-x[:,1]
    by={tuple(a):j for j,a in enumerate(ALT)}
    v=np.array([by[tuple(t)] for t in x])
    check(np.array_equal(v[v],np.arange(len(v))),'reflection is not an involution')
    return v
def orbit_selection(k,err,grid):
    ref=permutation(k);check(np.isfinite(err).all(),'nonfinite selection')
    mm=float(np.max(abs(err-err[ref])));check(mm<=1.e-9*max(1.,max(abs(err))),'mirror not numerically tied')
    val=(err+err[ref])*.5
    # One orbit has one selection score. Deterministic orientation only for diagnostic bounds.
    members=[tuple(sorted(set([i,int(j)]))) for i,j in enumerate(ref) if i<=j]
    members.sort(key=lambda a:(float(val[a[0]]),a[0]))
    first=members[0];w=np.zeros(len(val));top=np.zeros(len(val))
    w[list(first)]=1./len(first)
    left=10
    for g in members:
        take=min(len(g),left)
        top[list(g)]=take/(10.*len(g));left-=take
        if left==0:break
    check(np.allclose(w.sum(),1.) and np.allclose(top.sum(),1.),'mass')
    check(np.array_equal(w,w[ref]) and np.array_equal(top,top[ref]),'breaking physical symmetry')
    i=int(np.argmin(err))
    check(i in first or abs(err[i]-err[first[0]])<=1.e-9,'non-equivalent grid choice')
    return dict(F=grid@w,M=grid@top,F_low=grid[:,first[0]],F_high=grid[:,first[-1]]),dict(
        first=first[0],last=first[-1],size=len(first),different_min=int(i!=first[0]),raw_min=i,
        err_drift=mm,runner_gap=float(val[members[1][0]]-val[first[0]]),
        E_x=float(w@ALT[:,0]),E_y=float(w@ALT[:,1]),n_top=int(np.sum(top>0)))
def metric(y,a,b):
    # Model a: injection, b: pumping. Same training trace required separately.
    mid=(a+b)*.5;d=np.mean(abs(a-b))*.5
    LA=np.mean(abs(y-a));LB=np.mean(abs(y-b));LC=np.mean(abs(y-mid))
    check(abs(LB-LA)<=2*d+1.e-10,'triangle inequality')
    check(max(np.mean(abs(a-mid)),np.mean(abs(b-mid)))<=d+1.e-10,'centre radius')
    check(np.isclose(LC,(LA+LB)/2-np.mean(np.maximum(0.,abs(a-b)/2-abs(y-mid))),rtol=1.e-12),'orbit midpoint identity')
    h=abs(a-b)>1.e-12
    return dict(n=len(y),D=d,MAE_I=LA,MAE_P=LB,MAE_mid=LC,advantage=LB-LA,
        agreement=(LB-LA)/(2*d) if d>0 else '',mid_advantage=LC-LA,
        MdAE_I=float(np.median(abs(y-a))),MdAE_P=float(np.median(abs(y-b))),
        MdAE_mid=float(np.median(abs(y-mid))),prop_I=float(np.mean(abs(y[h]-a[h])<abs(y[h]-b[h]))) if h.any() else '',
        mean_fork=float(np.mean(abs(a-b))),max_fork=float(np.max(abs(a-b))))
def phase_metrics(records):
    out=[]
    for m in dict.fromkeys(r['predictor'] for r in records):
        for phase in ('pre','near','passage','late'):
            g=[r for r in records if r['phase']==phase and r['predictor']==m and not r['flag']]
            if len(g)==0:continue
            days=sorted(set(r['day'] for r in g))
            def mu(x):
                return float(np.mean([np.mean([v[x] for v in g if v['day']==day]) for day in days]))
            v={a:mu(a) for a in ('D','MAE_I','MAE_P','MAE_mid','advantage','mid_advantage','MdAE_I','MdAE_P','MdAE_mid')}
            out.append(dict(predictor=m,phase=phase,ndates=len(days),n_surveys=len(g),**v,agreement=v['advantage']/(2*v['D']) if v['D'] else '',
                  n_I_better=sum(int(t['advantage']>0) for t in g)))
    return out
def run(population,variant,sd):
    p=load();d,S,H,U,G,geom=design(p,variant,sd)
    nm=f'{population}_{variant}_{sd:g}_nested'
    source=HERE/'runs'/nm;out=HERE/'orbits'/nm
    info=read(source/'fits.csv')
    check(len(info)==198,'need complete score set')
    lookup={r.meta['survey']:r for r in p.targets}
    scores_all=[];physical=[];selections=[];errs=[];drift=0.;prior=0.;known_mismatch=0.
    grid_norm=np.maximum(1.,np.max(abs(d.z[:,:len(ALT)]),axis=0))
    for k in (1,6):
        pair=PAIRS[k-1];training=~np.isin(p.wq,pair).any(1)
        ref=permutation(k);a=d.z[training,:-1]
        drift=max(drift,float(np.max(abs(a-a[:,ref])/grid_norm)))
        prior=max(prior,float(np.max(abs(d.cross[:,:-1]-d.cross[:,ref]))),float(np.max(abs(d.diag[:-1]-d.diag[ref]))))
    check(drift<1.e-10 and prior<1.e-10,'training geometry not symmetric')
    # Locations [I, P] are independent of observations. Remove order and gains, then
    # scale all physical regularizers while retaining the order/gain terms.
    for r in info:
        name=r['survey'];k=int(r['fold']);t=lookup[name]
        meta=dict(**t.meta,fold=k)
        with np.load(source/f'{name}_f{k}.npz') as z:
            tr,te=z['tr'],z['te'];y=t.y[te];grid=z['grid_pred'];loss=z['inner']
            pred,s=orbit_selection(k,loss,grid)
            check(np.max(abs(z['F']-grid[:,s['raw_min']]))<1.e-10,'raw argmin prediction')
            selections.append(dict(**meta,**s,outer_max_tie_delta=float(np.max(abs(pred['F_high']-pred['F_low']))),
                    M_max_delta=float(np.max(abs(pred['M']-z['M'])))))
            pairs={'B':z['B'],'K':z['K'],'pump':z['pump'],'centre':z['centre'],'flow':z['flow'],'raw_B':z['raw_B'],'raw_K':z['raw_K'],
                   'F_roundoff':z['F'],'M_roundoff':z['M'],**pred}
            eq,_=orbit_selection(k,z['inner_equal'],grid)
            pairs['F_equal_groups']=eq['F']
            pair_interval=[]
            for n,v in pairs.items():
                res=scores(y,v)
                scores_all.append(dict(**meta,model=n,n_train=len(tr),**res))
                if n in ('F_low','F_high'):pair_interval.append(res['mdae'])
            # This is an ex-post range of risk. It never produces a fitted/selected model.
            errs.append(dict(**meta,lower=min(pair_interval),upper=max(pair_interval),K_mdae=scores(y,z['K'])['mdae'],
                 F_mdae=scores(y,pred['F'])['mdae'],weight=float(1./6.)))
            if k==1:
                ii=[13,103]
                check(np.all(ALT[ii]==np.array([I,P])),'I/P index')
                check(np.max(abs(z['K']-grid[:,ii[0]]))<1.e-8 and np.max(abs(z['pump']-grid[:,ii[1]]))<1.e-8,'I/P inconsistent')
                known_mismatch=max(known_mismatch,float(np.max(abs(z['grid_coef'][:,ii[0]]-z['grid_coef'][:,ii[1]]))))
                physical.append(dict(**meta,predictor='primary',**metric(y,z['K'],z['pump'])))
                none=fixed_only(d,tr,te,t.y[tr],dict(I=ii[0],P=ii[1]))
                physical.append(dict(**meta,predictor='no_OE',**metric(y,none['I'],none['P'])))
                for value in (.25,4.):
                    dx=Design(d.q,d.order,d.x,d.z,d.p*value,d.cross*value,d.diag*value,d.alt,d.known,d.same)
                    v,c,_,_=fit_many(dx,tr,te,t.y[tr],ii)
                    known_mismatch=max(known_mismatch,float(np.max(abs(c[:,0]-c[:,1]))))
                    physical.append(dict(**meta,predictor='prior_'+str(value),**metric(y,v[:,0],v[:,1])))
    check(known_mismatch<1.e-6,'mirror coefficients diverged')
    by_s,by_d,by_p=summarise(scores_all)
    bound=[]
    for phase in ('pre','near','passage','late'):
        g=[v for v in errs if v['phase']==phase and not v['flag']]
        days=sorted(set(v['day'] for v in g))
        def m(col):
            return float(np.mean([np.mean([r[col] for r in g if r['day']==date]) for date in days]))
        bound.append(dict(phase=phase,tie_lower=m('lower'),tie_upper=m('upper'),orbit_mdae=m('F_mdae'),known=m('K_mdae')))
    phys=phase_metrics(physical)
    for fn,rows in [('choices',selections),('folds',scores_all),('surveys',by_s),('dates',by_d),('phases',by_p),('envelope',errs),
                    ('phase_envelope',bound),('mirror',physical),('mirror_by_phase',phys)]:
        table(out/(fn+'.csv'),rows)
    cfg=dict(raw_assessment=nm,n_outer=len(info),n_double=sum(t['size']==2 for t in selections),
        max_inner_difference=max(t['err_drift'] for t in selections),max_design_difference=drift,max_precision_difference=prior,
        max_fitted_physical_difference=known_mismatch,max_tie_delta=max(t['outer_max_tie_delta'] for t in selections),
        boundary_orbits=sum(t['n_top']>10 for t in selections),n_nonlexical=sum(t['different_min'] for t in selections))
    report(out/'checks.json',cfg)
    print(nm,cfg)
    for r in by_p:
        if r['model'] in ('K','F','M') and r['series']=='main':
            print(r['phase'],r['model'],round(r['mdae'],5),round(r['gain_B_pct'],2),round(r['gain_F_pct'],2))
    for r in phys:
        if r['predictor']=='primary':print('I-P',r['phase'],*[round(r[k],5) for k in ('D','MAE_I','MAE_P','MAE_mid','agreement')])
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--population',choices=['fixed','endpoint'],default='fixed')
    ap.add_argument('--variant',choices=['primary','refined','water'],default='primary')
    ap.add_argument('--sd',type=float,default=1.25)
    run(**vars(ap.parse_args()))
