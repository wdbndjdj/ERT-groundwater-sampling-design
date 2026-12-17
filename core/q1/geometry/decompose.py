"""Auditable additive loss accounting for the frozen forecasts in predictions/.

All outputs are descriptive for one finite, reused field data set. No population
test, exchangeable permutations, hidden-label calibration or position search.
"""
import os,sys
for _k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[_k]='1'
sys.dont_write_bytecode=True
import json
from math import comb
import numpy as np
from contrast import mae_account,shapley,frozen_bounds
from geometry_only import HERE,SCENARIOS,support,metric,vectors,write,masks

P=HERE/'predictions'
OUT=HERE/'attribution'
PARTS=('nuisance','cross','well_unique','minus_rival_unique')
BASE_PARTS=('nuisance','remaining')
EPOCHS=('t03','t09')
CHECKS={}


def check(tag,a,b,tol=1.e-8):
    e=float(np.max(abs(np.asarray(a)-np.asarray(b))))
    if not e<tol:raise AssertionError((tag,e))
    CHECKS[tag]=max(CHECKS.get(tag,0.),e)


def load(name):
    with np.load(P/f'{name}.npz',allow_pickle=False) as f:return dict(f)


def account(y,f,g,terms,names):
    """One source f versus one or more rival columns g; all original units."""
    d=f[:,None]-g
    check('telescope',sum(terms),d)
    m=y[:,None]-.5*(f[:,None]+g)
    w=np.divide(2*m,abs(d),out=np.sign(m),where=d!=0)
    np.clip(w,-1.,1.,out=w)
    gain=abs(y[:,None]-g)-abs(y-f)[:,None]
    check('mae_per_row',w*d,gain)
    n=len(terms)
    losses=np.empty((1<<n,g.shape[1]))
    for mask in range(1<<n):
        est=g.copy()
        for j in range(n):
            if (mask>>j)&1:est+=terms[j]
        losses[mask]=np.median(abs(y[:,None]-est),axis=0)
    check('mdae_endpoints',losses[-1],np.median(abs(y-f)))
    out=dict(mdae=losses[0]-losses[-1],mae=gain.mean(axis=0))
    for j,name in enumerate(names):
        out['mae_'+name]=(w*terms[j]).mean(axis=0)
        out['mdae_'+name]=sum((losses[m]-losses[m|(1<<j)])/(n*comb(n-1,m.bit_count()))
                              for m in range(1<<n) if not (m>>j)&1)
        out['rms_'+name]=np.mean(terms[j]**2,axis=0)**.5+np.zeros(g.shape[1])
    for stat in ('mae','mdae'):
        check(stat+'_sum',sum(out[stat+'_'+name] for name in names),out[stat])
    return out


def cross(s,M,r,F):
    f=F['well'];g=F['alt']
    u,v=r['u'][:,None],r['v']
    p=M.profile(f)[:,None];q=M.profile(g)
    check('span_screen',p,F['well_coef']*r['norm']*u)
    check('span_alt',q,F['alt_coef']*r['other']*v)
    cp=v*(v.T@p).T
    cq=u*(u.T@q)
    check('well_unique_energy',np.sum((p-cp)**2,axis=0),F['well_coef']**2*r['energy'])
    check('rival_unique_energy',np.sum((q-cq)**2,axis=0),(F['alt_coef']*r['other']*r['frac'])**2)
    terms=(f[:,None]-g-M.unwhite(p-q),M.unwhite(cp-cq),M.unwhite(p-cp),M.unwhite(cq-q))
    check('shared_nuisance',M.profile(terms[0]),0.)
    out=account(F['y'],f,g,terms,PARTS)
    for j in (0,int(np.argmin(r['angle'])),int(np.argmax(r['angle'])),g.shape[1]-1):
        a=s['d'];b=s['A'][:,j]
        ref=M.cross_split(a,b,f,g[:,j])
        check('scalar_split',ref,np.column_stack([t[:,j] for t in terms]))
        check('units_and_polarity',ref,M.cross_split(-.25*a,1.25*b,f,g[:,j]))
        rev=M.cross_split(b,a,g[:,j],f)
        perm=[0,1,3,2]
        check('swap_prediction',ref,-rev[:,perm])
        y=F['y']
        ma=mae_account(y,f,g[:,j],ref).mean(axis=0)
        md=shapley(y,g[:,j],ref)[0]
        check('scalar_mae',ma,[out['mae_'+w][j] for w in PARTS])
        check('scalar_mdae',md,[out['mdae_'+w][j] for w in PARTS])
        check('swap_mae',ma,-mae_account(y,g[:,j],f,rev).mean(axis=0)[perm])
        check('swap_mdae',md,-shapley(y,f,rev)[0][perm])
    return out


def base(M,F):
    f=F['well'];g=F['base'];d=f-g
    check('base_in_nuisance',M.profile(g),0.)
    remain=M.unwhite(M.profile(d))
    parts=((d-remain)[:,None],remain[:,None])
    return {k:v[0] for k,v in account(F['y'],f,g[:,None],parts,BASE_PARTS).items()}


def bounds(F,nelec):
    """Same physical electrode across folds; no change to forecasts/support.

    Index 0 means no attack. Columns: old base, then all 728 alternatives.
    MdAE = median absolute prediction error, not residual MAD.
    """
    f=F['well'];g=np.column_stack((F['base'],F['alt']));y=F['y']
    b=abs(y-f);a=abs(y[:,None]-g);change=abs(f[:,None]-g)
    ma=(a-b[:,None]).mean(axis=0)
    md=np.median(a,axis=0)-np.median(b)
    table=np.tile(np.stack((ma,md,md))[:,None,:],(1,nelec+1,1))
    affected=np.zeros(nelec+1,int)
    for no in np.unique(F['abmn']):
        bad=(F['abmn']==no).any(axis=1)
        affected[no]=bad.sum()
        # Exact MAE optimum is attained by replacing every bad y by g.
        table[0,no]=ma-(a[bad]-b[bad,None]+change[bad]).sum(axis=0)/len(y)
        # MdAE lower bound need not be sharp. The second row is a witness
        # under the *same* replacement y=g, not the exact optimum.
        bad_a=np.median(np.where(bad[:,None],0.,a),axis=0)
        table[1,no]=bad_a-np.median(np.where(bad,np.inf,b))
        table[2,no]=bad_a-np.median(np.where(bad[:,None],change,b[:,None]),axis=0)
        for j in (0,1,728):
            check('scalar_bounds',table[:2,no,j],frozen_bounds(y,f,g[:,j],bad))
    assert (table[1]<=table[2]+1.e-10).all()
    return table,affected


def bounds_epoch(tables,affected):
    a=np.mean(tables,axis=0);n=np.sum(affected,axis=0)
    worst=a.argmin(axis=1)
    out={}
    for j,stat in enumerate(('mae_lower','mdae_lower','mdae_witness')):
        out[stat]=a[j].min(axis=0)
        out[stat+'_id']=worst[j]
        out[stat+'_n']=n[worst[j]]
    return out,a,n


def tails(ep,k,F):
    z=[]
    for tag in ('y','well','base'):
        r=F[tag] if tag=='y' else F['y']-F[tag]
        u=r-r.mean();a=abs(r)
        n=int(np.ceil(.01*len(r)))
        z.append(dict(epoch=ep,fold=k,quantity='response' if tag=='y' else 'residual_'+tag,
            n=len(r),mean=r.mean(),median=np.median(r),p01=np.quantile(r,.01),p99=np.quantile(r,.99),
            moment_kurtosis=np.mean(u**4)/np.mean(u**2)**2,max_abs=max(a),top1_n=n,
            top1_share_abs=np.sort(a)[-n:].sum()/a.sum(),top1_share_sq=(np.sort(a)[-n:]**2).sum()/(a**2).sum()))
    return z


def average(items):
    return {key:np.mean([z[key] for z in items],axis=0) for key in items[0]}


def take(d,j):
    return {key:x[j] for key,x in d.items()}


def main():
    OUT.mkdir(exist_ok=True)
    obj=load('design')
    xyz=obj['xyz'];groups=masks(xyz,obj['centre'])
    xrows=[dict(index=j,x=x,y=y,z=z,d_horizontal=np.linalg.norm(xyz[j,:2]-obj['centre'][:2]))
           for j,(x,y,z) in enumerate(xyz)]
    rowwise=[];positions=[];summary=[];nested=[];nested_summary=[];moments=[];choices=[];attack=[]
    for ep in EPOCHS:
        results={case:[] for case in SCENARIOS}
        simple={case:[] for case in SCENARIOS}
        tables=[];affected=[]
        for k in range(1,6):
            F=load(f'{ep}_f{k}')
            idx=F['indices'];s=support(obj,idx)
            assert np.array_equal(obj['keys'][idx],F['keys'])
            assert np.array_equal(s['abmn'],F['abmn']) and np.array_equal(xyz,F['xyz'])
            moments+=tails(ep,k,F)
            a,b=bounds(F,len(obj['xy']));tables.append(a);affected.append(b)
            for case in SCENARIOS:
                M=metric(s,case);r=vectors(s,M)
                score=cross(s,M,r,F)
                ns=base(M,F)
                info=dict(epoch=ep,fold=k,n=len(idx),case=case,nuisance_rank=M.rank)
                nested.append(dict(**info,**ns))
                simple[case].append(ns)
                arr=dict(signed_cos=r['corr'],angle_deg=r['angle'],relative_energy=r['frac']**2,
                    unit_separation_rms=np.sqrt(r['energy']/len(idx)),**score)
                results[case].append(arr)
                for j,loc in enumerate(xrows):
                    rowwise.append(dict(**info,**loc,**take(arr,j)))
            print(ep,k,'ok',flush=True)
        bound,atable,counts=bounds_epoch(tables,affected)
        for j in range(atable.shape[1]):
            attack.append(dict(epoch=ep,id=j,n=counts[j],base_mae=atable[0,j,0],
                               base_mdae_lower=atable[1,j,0],base_mdae_witness=atable[2,j,0]))
        np.savez_compressed(OUT/f'{ep}_attacks.npz',folds=np.array(tables),affected=affected,xyz=xyz,
             statistics=np.array(['mae_lower','mdae_lower','mdae_witness']))
        for case in SCENARIOS:
            pr=dict(epoch=ep,case=case)
            means=average(results[case]);simple_mean=average(simple[case])
            nested_summary.append(dict(**pr,**simple_mean,**take(bound,0)))
            for j,loc in enumerate(xrows):
                positions.append(dict(**pr,**loc,**take(means,j),**take(bound,j+1)))
            for name,mask in groups.items():
                text=dict(**pr,group=name,count=mask.sum())
                ids=np.flatnonzero(mask)
                for stat in ('mdae','mae'):
                    tot=means[stat][mask]
                    text[stat+'_losses']=np.sum(tot<0.)
                    text[stat+'_median']=np.median(tot)
                    text[stat+'_p05']=np.quantile(tot,.05)
                    text[stat+'_p95']=np.quantile(tot,.95)
                    text[stat+'_mean']=tot.mean()
                    for part in PARTS:
                        a=means[stat+'_'+part][mask]
                        text[stat+'_'+part+'_mean']=a.mean()
                        text[stat+'_'+part+'_negative']=sum(a<0.)
                    text[stat+'_certified_frozen_1id']=sum(bound[stat+'_lower'][ids+1]>0.)
                    if stat=='mdae':
                        text[stat+'_defeated_frozen_1id']=sum(bound[stat+'_witness'][ids+1]<0.)
                    else:
                        text[stat+'_defeated_frozen_1id']=sum(bound[stat+'_lower'][ids+1]<0.)
                for rank in ('mdae','mae','angle_deg'):
                    j=ids[means[rank][mask].argmin()]
                    choices.append(dict(**pr,group=name,minimized=rank,**xrows[j],**take(means,j),**take(bound,j+1)))
                summary.append(text)
                if case=='electrode':
                    print(ep,name,'losses',text['mdae_losses'],text['mae_losses'])
                    for stat in ('mdae','mae'):
                        print(stat, *[round(text[stat+w+'_mean'],5) for w in ('',*['_'+v for v in PARTS])],
                            'bounds',text[stat+'_certified_frozen_1id'],text[stat+'_defeated_frozen_1id'])
    for name,table in [('folds',rowwise),('positions',positions),('groups',summary),('base_folds',nested),
                       ('base',nested_summary),('tails',moments),('selected',choices),('base_bounds',attack)]:
        write(OUT/f'{name}.csv',table)
    audit=dict(max_abs_error=CHECKS,n_fold_rows=len(rowwise),n_epoch_positions=len(positions),
        means='first equal fold weights then equal grid weights, not a null distribution',
        sign='positive = smaller loss at fixed screen than at rival or nested base',
        worst_case='single fixed electrode ID, fixed test support and fixed predictions; no refit')
    (OUT/'checks.json').write_text(json.dumps(audit,indent=2)+'\n',encoding='utf8')
    print(json.dumps(audit,indent=2))

if __name__=='__main__':main()
