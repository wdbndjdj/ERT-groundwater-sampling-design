"""Verify strict support, packed labels, orbit decisions and independently
re-estimate all reported R5 models by IRLS. Run separately from the fast code."""
from time import sleep,monotonic
import argparse,json
import numpy as np
import pandas as pd
from geometry_check import ROOT,identical
from r5_layout import OUT,restriction
from irls import Refit,GRID,NONE,KNOWN
from nested_check import selection,CASES,orbit_rank,weights

def check(wait):
    d,shared,_=restriction()
    fit=Refit(d);P=GRID.index((12,5))
    comparisons=[]; sample=[]
    for s in d.meta:
        for k in range(1,7):
            tr,te,inner=d.split(s,k,'R5')
            file=OUT/'fits'/f'{s}_f{k}.npz'
            deadline=monotonic()+wait
            while not file.exists() and monotonic()<deadline:sleep(2.)
            with np.load(file) as z:
                identical(z['tr'],tr);identical(z['te'],te)
                assert int(z['groups'])==len(inner) and float(z['maxrel'])<1e-8
                scores=z['scores'];orbits,_=orbit_rank(scores,k)
                fw=weights(orbits,1);mw=weights(orbits,10)
                np.testing.assert_allclose(fw,z['fw'],rtol=0,atol=1e-15)
                np.testing.assert_allclose(mw,z['mw'],rtol=0,atol=1e-15)
                use=sorted(set([KNOWN,NONE,P]+np.flatnonzero(mw>0).tolist()))
                packed=np.full(len(d.q),np.nan); packed[tr]=d.y[s][tr]
                assert np.isnan(packed[te]).all()
                pred,beta,it,stat=fit.run(tr,te,use,packed[tr])
                m=[j for j in use if j!=NONE]
                inds=[use.index(j) for j in m]
                recalc=np.column_stack([pred[:,use.index(NONE)],pred[:,use.index(KNOWN)],
                              pred[:,inds]@fw[m],pred[:,inds]@mw[m],pred[:,use.index(P)]])
                diff=np.max(abs(recalc-z['pred']),axis=0)
                assert diff.max()<2.e-6
                comparisons.append(dict(survey=s,fold=k,n_irls=len(use),max_irls_nit=int(it.max()),max_irls_grad=float(stat.max()),
                            max_fast_grad=float(z['maxrel']),max_fast_nit=int(z['maxnit']),mirror_score_gap=float(z['mirror_error']),
                            **dict(zip(['B','K','F','M','P'],diff))))
            if (s,k) in CASES:
                independent,_,nit,grad=selection(fit,tr,inner,packed[tr])
                ours,_=orbit_rank(independent,k)
                assert ours==orbits
                gap=float(abs(independent-scores).max())
                assert gap<2.e-6
                sample.append(dict(survey=s,fold=k,inner_groups=len(inner),fits=117*len(inner),
                            winner=list(map(int,orbits[0])),all_ranked_orbits_match=True,mask_test_erased=True,
                            max_grad=grad,max_iterations=nit,max_inner_score_error=gap))
                print('inner',sample[-1],flush=True)
        if len(comparisons)%30==0:print('Verified',len(comparisons),flush=True)
    rows=pd.DataFrame(comparisons)
    assert len(rows)==198 and len(sample)==3
    rows.to_csv(OUT/'verification_folds.csv',index=False)
    report=dict(splits=len(rows),independent_outer_refits=int(rows.n_irls.sum()),
                max_outer_irls_grad=float(rows.max_irls_grad.max()),max_outer_irls_iter=int(rows.max_irls_nit.max()),
                max_all_fast_grad=float(rows.max_fast_grad.max()),max_all_fast_iter=int(rows.max_fast_nit.max()),
                max_inner_mirror_gap=float(rows.mirror_score_gap.max()),
                max_abs_outer_diff={k:float(rows[k].max()) for k in ['B','K','F','M','P']},
                all_orbit_weights_match=True,independent_inner_samples=sample)
    print(json.dumps(report,indent=2))
    (OUT/'verification.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--wait',type=float,default=0.,help='upper bound in seconds to wait for each ongoing fit')
    check(p.parse_args().wait)
