"""Independent nested score audit. Selection sees only a packed training vector,
never outer labels, known coordinates, candidate predictions or ranks from the run."""
import json,time
import numpy as np
import pandas as pd
from geometry_check import Design,ROOT,SAVED,identical
from irls import Refit,GRID,NONE,KNOWN

CASES=[('t0716_1',1),('t0719_2',3),('t0725_1',6)]

def symmetry(k):
    # partner lookup, valid for any candidate enumeration
    return np.array([GRID.index((14-x,y) if k==1 else (x,10-y) if k==6 else (x,y)) for x,y in GRID])
def orbit_rank(scores,k):
    partner=symmetry(k)
    pooled=.5*(scores+scores[partner])
    # concatenate orbits, ordered by mean score and then by lowest index
    eligible=sorted({tuple(sorted({i,j})) for i,j in enumerate(partner)},key=lambda t:(pooled[t[0]],t[0]))
    return eligible,pooled
def weights(orbits,count):
    w=np.zeros(len(GRID));left=count
    for group in orbits:
        take=min(left,len(group))
        w[list(group)]=take/(len(group)*count)
        left-=take
        if left==0:break
    assert abs(w.sum()-1)<1.e-13
    return w
def selection(fit,tr,inner,packed):
    assert len(tr)==len(packed) and np.isfinite(packed).all()
    inv={int(key):i for i,key in enumerate(tr)}
    val_error=np.full((len(tr),len(GRID)),np.nan)
    group_medians=[]; nit=0; residual=0.
    for train,valid in inner:
        ti=np.array([inv[key] for key in train])
        vi=np.array([inv[key] for key in valid])
        assert not np.isfinite(val_error[vi]).any()
        pred,beta,it,stat=fit.run(train,valid,np.arange(len(GRID)),packed[ti])
        val_error[vi]=abs(pred-packed[vi,None])
        group_medians.append(np.median(val_error[vi],axis=0))
        nit=max(nit,int(it.max())); residual=max(residual,float(stat.max()))
    assert np.isfinite(val_error).all()
    return np.median(val_error,axis=0),np.mean(group_medians,axis=0),nit,residual
def perform():
    d=Design(); fit=Refit(d)
    results=[]; raw=[]
    for s,k in CASES:
        start=time.perf_counter()
        tr,te,inner=d.split(s,k)
        no_test=d.y[s].copy(); no_test[te]=np.nan
        keep=np.full_like(no_test,np.nan); keep[tr]=no_test[tr]
        assert not np.isfinite(keep[te]).any()
        masked=selection(fit,tr,inner,keep[tr])
        poison=d.y[s].copy(); poison[te]=1.e8+np.arange(len(te))
        altered=selection(fit,tr,inner,poison[tr])
        identical(masked[0],altered[0]); identical(masked[1],altered[1])
        pooled,equal,nit,resid=masked
        orbits,smooth=orbit_rank(pooled,k)
        pred,_,_,_=fit.run(tr,te,np.arange(117),keep[tr])
        fw=weights(orbits,1); mw=weights(orbits,10)
        f_orbit=pred@fw; m_orbit=pred@mw
        with np.load(SAVED/f'{s}_f{k}.npz') as z:
            idx=int(z['ranking'][0]); saved_orbits,reference=orbit_rank(z['inner'],k)
            assert orbits==saved_orbits and idx in orbits[0]
            delta=float(np.max(abs(pooled-z['inner'])))
            delta_eq=float(np.max(abs(equal-z['inner_equal'])))
            delta_test=float(np.max(abs(pred-z['grid_pred'])))
            for j,(x,y) in enumerate(GRID):
                raw.append(dict(survey=s,fold=k,idx=j,x=x,y=y,pooled=pooled[j],saved=z['inner'][j],
                            signed_diff=pooled[j]-z['inner'][j],orbit_score=smooth[j],F_weight=fw[j],M_weight=mw[j]))
        assert max(delta,delta_eq,delta_test)<2e-6
        observed=d.y[s][te]
        results.append(dict(survey=s,fold=k,groups=len(inner),packed_labels=len(tr),outer_test_labels=len(te), 
                    unique_inner_fits=117*len(inner),canary_repeat_exact=True,
                    max_irls_iterations=nit,max_relative_gradient=resid,
                    max_pooled_discrepancy=delta,max_group_equal_discrepancy=delta_eq,max_test_prediction_diff=delta_test,
                    archived_zero_based=idx,raw_irls_zero_based=int(np.argmin(pooled)),
                    orbit_zero_based=list(map(int,orbits[0])),all_orbits_rank_match=True,
                    archived_winner_recomputed_MdAE=float(np.median(abs(pred[:,idx]-observed))),
                    orbit_F_MdAE=float(np.median(abs(f_orbit-observed))),
                    orbit_M_MdAE=float(np.median(abs(m_orbit-observed))),
                    seconds=time.perf_counter()-start))
        print(json.dumps(results[-1]),flush=True)
        pd.DataFrame(raw).to_csv(ROOT/'nested_scores.csv',index=False)
        (ROOT/'nested_report.json').write_text(json.dumps(results,indent=2),encoding='utf-8')
if __name__=='__main__': perform()
