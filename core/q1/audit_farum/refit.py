"""Independent Farum refit conditional on two supplied sensitivity arrays.

No production, challenge or shared optimisation modules are imported.  Block
integrals use numerical quadrature, gradients use redundant centred columns, and
unconstrained Huber fits use BFGS plus a single fixed-region linear certificate.
"""
from __future__ import annotations

import os
for variable in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[variable] = '1'

import argparse
from collections import defaultdict
from dataclasses import dataclass
import json
from pathlib import Path
import platform

import numpy as np
from numpy.polynomial.legendre import leggauss
import scipy
from scipy.linalg import block_diag, cho_factor, cho_solve, cholesky, solve_triangular
from scipy.optimize import minimize
from scipy.special import erf, huber

from readback import (HERE, OPER, DATA, digest, electrode_data, folds, map_layouts,
                      maxabs, panels, save, save_members, screen, verify)

NAMES = ('uniform','slab','L1D1','L1D2','L2D1','L2D2')
CUT = 1.5
D1 = (13.,17.)
D2 = (13.75,16.25)
SHAPE = (15,13,11)


@dataclass(frozen=True)
class Case:
    name: str
    support: str = 'main'
    mesh: str = 'primary'
    variant: str = 'nominal'
    width: float = 1.25
    depth2: tuple = D2
    gains: bool = True


CASES = [
    Case('primary'), Case('refined_fixed', mesh='refined'),
    Case('refined_native', support='refined_native', mesh='refined'),
    Case('three', support='three'), Case('omit_E7', support='omit_E7'),
    Case('positive', support='positive'), Case('no_gain', gains=False),
    Case('alt_F1', variant='alt_F1'), Case('affine', variant='affine'),
    Case('narrow', width=.625), Case('wide', width=2.5),
    Case('D2_14_16', depth2=(14.,16.)), Case('D2_13_17', depth2=D1)
]


def layout(maps, variant):
    reg = 'affine' if variant == 'affine' else 'similarity'
    f1 = '5' if variant == 'alt_F1' else '1d'
    return [maps[fig,reg,event].round(6) for fig,event in [(f1,'F1'),('5','F2')]]


def integrate(maps, case, order=20):
    """Independent tensor quadrature; unit-cell means; no analytical antiderivative."""
    t, w = leggauss(order)
    s = (1+t)/2
    w = w/2
    x, y, z = [np.arange(start,start+n)[:,None]+s
               for start,n in zip((-6,-8,10),SHAPE,strict=True)]
    vertical = []
    for a,b in (D1,case.depth2):
        shape = (erf((z-a)/(.45*np.sqrt(2))) - erf((z-b)/(.45*np.sqrt(2))))/2
        vertical.append(shape @ w)
    uniform = np.ones(np.prod(SHAPE)+1)
    slab = np.r_[np.broadcast_to(vertical[0], SHAPE).ravel(),0.]
    columns = [uniform, slab]
    for xy in layout(maps,case.variant):
        xy_average = np.zeros(SHAPE[:2])
        for x0,y0 in xy:
            xx = np.exp(-.5*((x-x0)/case.width)**2) @ w
            yy = np.exp(-.5*((y-y0)/case.width)**2) @ w
            xy_average += np.outer(xx,yy)/len(xy)
        for zz in vertical:
            columns.append(np.r_[np.multiply.outer(xy_average,zz).ravel(),0.])
    return np.stack(columns,axis=1)


def penalty(columns):
    """Direct quadratic form on the block field; keep all mixed products."""
    cube = columns[:-1].reshape(*SHAPE,-1)
    rows = [columns[:-1],2*columns[-1:]]
    for axis,weight in enumerate([1.,1.,1.5]):
        D = np.diff(cube,axis=axis).reshape(-1,columns.shape[1])
        rows.append(np.sqrt(2)*weight*D)
    transformed = np.vstack(rows)/8
    return transformed.T @ transformed


def electrode_features(ids, use_gain):
    if not use_gain:
        return np.empty((len(ids),0))
    active = np.unique(ids)
    # Map each raw electrode indicator to its zero-sum projection in R^n.
    gain = np.full((len(ids),len(active)), -1/len(active))
    gain[np.arange(len(ids))[:,None],np.searchsorted(active,ids)] += .25
    verify(maxabs(gain.sum(axis=1)) < 1e-12, 'Non-centred gains')
    return gain


def bfgs(X, y, P, physical):
    """Solve a strictly convex penalised Huber problem in scaled coordinates.

    Whiten a positive-definite fixed proxy Hessian, then let scipy's dense
    BFGS identify the quadratic region.  No iteration of active-set solves.
    """
    fraction = np.clip(CUT/max(np.median(np.abs(y)), CUT), .015, 1.)
    T = cholesky(P+fraction*X.T@X,lower=True)
    invT = solve_triangular(T,np.eye(len(T)),lower=True)
    Z = X @ invT.T
    A = invT @ P @ invT.T
    def fun(z):
        r = Z@z-y
        az = A@z
        return float(np.sum(huber(CUT,r)) + z@az/2), Z.T@np.clip(r,-CUT,CUT)+az
    coarse = minimize(fun,np.zeros(len(T)),method='BFGS',jac=True,
                      options={'gtol':1.e-4,'maxiter':500})
    # Re-centre once to avoid subtracting large, nearly identical objective
    # values at the line-search precision floor. If p = clip(r), the exact
    # Huber remainder h(r+d)-h(r)-p*d is (r-p+d-dp/2)*dp, dp=clip(r+d)-p.
    r = Z@coarse.x-y
    p = np.clip(r,-CUT,CUT)
    g = Z.T@p + A@coarse.x
    def increment(step):
        d = Z@step
        dp = np.clip(r+d,-CUT,CUT) - p
        t = A@step
        value = g@step + (r-p+d-dp/2)@dp + step@t/2
        return float(value), g + Z.T@dp + t
    fit = minimize(increment,np.zeros(len(T)),method='BFGS',jac=True,
                   options={'gtol':1.e-8,'maxiter':500})
    initial = invT.T@(coarse.x+fit.x)
    error0 = X@initial-y
    # Certification: the single linear solve must not change the quadratic
    # region found by BFGS. A wrong candidate fails, rather than being iterated.
    inlier = abs(error0) <= CUT
    part = X[inlier]
    rhs = part.T@y[inlier] - X[~inlier].T@(CUT*np.sign(error0[~inlier]))
    result = cho_solve(cho_factor(P+part.T@part),rhs)
    residual = X@result-y
    actual = np.clip(residual,-CUT,CUT)
    assumed = np.where(inlier,residual,CUT*np.sign(error0))
    verify(maxabs(actual-assumed) < 1.e-9, 'BFGS Huber region not certified')
    grad = X.T@actual + P@result
    scale = max(1.,maxabs(X.T@np.clip(y,-CUT,CUT)))
    relative = maxabs(grad)/scale
    gain_sum = abs(result[physical:].sum())
    verify(relative < 1.e-9 and gain_sum < 1.e-9, 'Stationarity or nonzero gain sum')
    return result, dict(coarse_status=coarse.status,bfgs_status=fit.status,
                        bfgs_iterations=coarse.nit+fit.nit,
                        bfgs_rel_gradient=maxabs(X.T@np.clip(error0,-CUT,CUT)+P@initial)/scale,
                        certified_rel_gradient=relative, gain_sum_abs=gain_sum,
                        certificate_max_train_shift=maxabs(error0-residual),
                        n_quadratic=int(inlier.sum()),
                        objective=float(np.sum(huber(CUT,residual))+result@P@result/2))


def estimates(test_y, pred):
    e = pred-test_y
    a = abs(e)
    return dict(mdae=np.median(a),mae=a.mean(),p90=np.quantile(a,.90),
                rmse=np.sqrt(np.mean(e**2)),bias_pred_minus_obs=e.mean())


def score_case(case, partitions, panel, Xfield, grams):
    fit_rows, checks, predictions = [], [], {}
    periods = ('pre','F1','F2') if case.support == 'three' else ('F1','F2')
    for pair, (tr,te) in partitions.items():
        nuisance = electrode_features(panel['q'][tr], case.gains)
        for event in periods:
            y = panel['y'][event]
            verify(np.isfinite(y[np.r_[tr,te]]).all(), 'Invalid log contrast')
            tags = dict(case=case.name,event=event,pair=pair)
            packed = []
            for model, chosen in [('B',[0,1]),*((NAMES[i],[0,1,i]) for i in range(2,6))]:
                basis = Xfield[:,chosen]
                X = np.column_stack((basis[tr],nuisance))
                P = block_diag(grams[np.ix_(chosen,chosen)],1.2*np.eye(nuisance.shape[1]))
                b,diag = bfgs(X,y[tr],P,len(chosen))
                local = 0. if model == 'B' else b[2]
                pred = basis[te]@b[:len(chosen)]
                packed.append(pred)
                verify(np.isfinite(pred).all(), 'Invalid predictions')
                if model == 'B':
                    b0, pred0 = b, pred
                    bound_gradient = ''
                else:
                    # At k=0 the reduced background optimum must satisfy the
                    # appropriate one-sided KKT sign whenever the bound binds.
                    candidate = np.insert(b0,2,0.)
                    r0 = X@candidate-y[tr]
                    bound_gradient = X[:,2]@np.clip(r0,-CUT,CUT) + P[2]@candidate
                    verify(bound_gradient*local <= 1e-8, 'Nonnegative KKT condition')
                    if local < 0:
                        verify(bound_gradient >= -1e-9, 'Negative derivative at binding bound')
                checks.append(dict(**tags,model=model,**diag,derivative_at_k0=bound_gradient))
                row = dict(**tags,model=model,train=len(tr),test=len(te),
                           n_training_gains=nuisance.shape[1],u=b[0],slab=b[1],amplitude=local,
                           **estimates(y[te],pred))
                fit_rows.append(row)
                if model != 'B':
                    p = pred if local >= 0 else pred0
                    coeff = b if local >= 0 else b0
                    fit_rows.append(dict(**tags,model=model+'+',train=len(tr),test=len(te),
                                         n_training_gains=nuisance.shape[1],
                                         u=coeff[0],slab=coeff[1],amplitude=max(local,0.),
                                         **estimates(y[te],p)))
            predictions[f'{case.name}__{event}__{pair}'] = np.column_stack(packed)
    return fit_rows, checks, predictions


def summarize(fits):
    grouped, pairs = defaultdict(list),defaultdict(dict)
    for r in fits:
        grouped[r['case'],r['event'],r['model']].append(r)
        pairs[r['case'],r['event'],r['pair']][r['model']] = r
    medians = []
    for (case,event,name), rows in grouped.items():
        averages = {f'pair_mean_{k}':np.mean([v[k] for v in rows])
                    for k in ('mdae','mae','p90','rmse','bias_pred_minus_obs')}
        medians.append(dict(case=case,event=event,model=name,pairs=len(rows),
                            cross_keys=sum(r['test'] for r in rows),
                            positive_amplitudes=sum(r['amplitude']>0 for r in rows),
                            negative_amplitudes=sum(r['amplitude']<0 for r in rows),
                            **averages))
    # For the pre-period retain layout-1 vs layout-2 at both depths; there is
    # no "correct" injection in that period. Positive differences favour L1.
    deltas = []
    for (case,event,pair), rows in pairs.items():
        for suffix in ('','+'):
            m = [rows[n+suffix] for n in NAMES[2:]]
            a,b,c,d = [r['mdae'] for r in m]
            deltas.append(dict(case=case,event=event,pair=pair,
                constraint='free' if not suffix else 'nonnegative',
                n_train=rows['B']['train'],n_test=rows['B']['test'],
                B=rows['B']['mdae'],L1D1=a,L1D2=b,L2D1=c,L2D2=d,
                delta_L2_minus_L1_D1=c-a,delta_L2_minus_L1_D2=d-b,
                delta_D2_minus_D1_L1=b-a,delta_D2_minus_D1_L2=d-c,
                delta_L2D2_minus_L1D1=d-a,
                amp_L1D1=m[0]['amplitude'],amp_L2D2=m[3]['amplitude']))
    return medians,deltas


def contrasts(deltas):
    groups = defaultdict(list)
    for d in deltas:
        groups[d['case'],d['event'],d['constraint']].append(d)
    out = []
    for (case,event,constraint), rows in groups.items():
        base = dict(case=case,event=event,constraint=constraint,pairs=len(rows),
                    cross_keys=sum(r['n_test'] for r in rows))
        score = {k:np.mean([r[k] for r in rows]) for k in ('B',*NAMES[2:])}
        if event=='pre':
            out.append(dict(**base,**score,
                        horizontal_advantage='',full_swap_advantage='',B_minus_recorded='',
                        wins_horizontal='',wins_full_swap='',wins_B='',positive_recorded=''))
        else:
            recorded, horizontal, swapped = (('L1D1','L2D1','L2D2') if event=='F1'
                                              else ('L2D2','L1D2','L1D1'))
            def wins(k):
                return sum(r[k]>r[recorded] for r in rows)
            out.append(dict(**base,**score,
                        horizontal_advantage=score[horizontal]-score[recorded],
                        full_swap_advantage=score[swapped]-score[recorded],
                        B_minus_recorded=score['B']-score[recorded],
                        wins_horizontal=wins(horizontal),wins_full_swap=wins(swapped),
                        wins_B=wins('B'),positive_recorded=sum(r['amp_'+recorded]>0 for r in rows)))
    return out


def execute(data,oper,out):
    out.mkdir(parents=True,exist_ok=True)
    coords, table, raw = electrode_data(data)
    panel = panels(coords,table)
    maps, registration, positions = map_layouts(data,coords)
    del table
    mesh = {}
    for name in ['primary','refined']:
        mesh[name] = screen(oper,name,coords,panel)
    base_ok, refined_ok = mesh['primary'][1],mesh['refined'][1]
    verify(not np.any(base_ok & ~refined_ok), 'Refinement excludes primary rows')
    masks = {k:base_ok & v for k,v in panel['masks'].items()}
    masks['refined_native'] = refined_ok & panel['masks']['main']
    partitions = {name:folds(panel,keep) for name,keep in masks.items()}
    save_members(out,panel,masks,partitions)
    save(out/'registration.csv',registration)
    save(out/'source_checks.csv',[
        dict(figure=fig,transform=kind,event=evt,index=i+1,x_m=x,y_m=y)
        for (fig,kind,evt),xy in maps.items() for i,(x,y) in enumerate(xy)])
    save(out/'numerics.csv',[v[2] for v in mesh.values()])
    fit_rows, checks, predictions = [],[],{}
    quad_error = {}
    projections = {}
    precision = []
    for case in CASES:
        columns = integrate(maps,case)
        quad_error[case.name] = maxabs(columns-integrate(maps,case,order=32))
        verify(quad_error[case.name]<1e-12, 'Quadrature convergence')
        gram = penalty(columns)
        X = mesh[case.mesh][0] @ columns
        if case.name in ('primary','refined_fixed'):
            projections[case.name] = X
        for i,component in enumerate(NAMES):
            precision.append(dict(case=case.name,component=component,
                **{key:val for key,val in zip(NAMES,gram[i],strict=True)}))
        rows,diag,preds = score_case(case,partitions[case.support],panel,X,gram)
        fit_rows.extend(rows)
        checks.extend(diag)
        predictions.update(preds)
        print(case.name, 'certificates',len(diag),'maximum scaled gradient',
              f"{max(d['certified_rel_gradient'] for d in diag):.3g}",flush=True)
    common = base_ok & refined_ok
    convergence = []
    for i,key in enumerate(NAMES):
        u,v = [projections[m][common,i] for m in ('primary','refined_fixed')]
        convergence.append(dict(component=key,n=len(u),rel_l2=np.linalg.norm(u-v)/np.linalg.norm(v),
                                cosine=np.dot(u,v)/(np.linalg.norm(u)*np.linalg.norm(v)),
                                max_abs=maxabs(u-v)))
    save(out/'projection_convergence.csv',convergence)
    save(out/'precision.csv',precision)
    save(out/'pair_scores.csv',fit_rows)
    save(out/'certificates.csv',checks)
    np.savez_compressed(out/'predictions.npz',**predictions)
    scores, differences = summarize(fit_rows)
    save(out/'scores.csv',scores)
    save(out/'pair_contrasts.csv',differences)
    short = contrasts(differences)
    save(out/'contrasts.csv',short)
    save(out/'main_table.csv',[r for r in short if r['case'] in ('primary','refined_fixed','three',
        'omit_E7','positive','no_gain') and (r['constraint']=='free' or r['case']=='primary')])
    paths = [data/f for f in ['selected_tx2.zip','inputs.csv','marker_pixels.csv']]
    paths.extend([oper/'primary.npz',oper/'refined.npz',HERE/'readback.py',HERE/'refit.py'])
    manifest = dict(inputs_sha256={p.name:digest(p) for p in paths},
        versions=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),
        tx2=raw,common=panel['metadata'],registration=positions,
        counts={name:dict(all=int(m.sum()),cross=int((panel['cross'] & m).sum()),
                          pairs=len(partitions[name])) for name,m in masks.items()},
        quadrature_20_vs_32_max=max(quad_error.values()),independent_fits=len(checks),
        coarse_warnings=sum(int(r['coarse_status']!=0) for r in checks),
        bfgs_status_histogram={str(s):sum(r['bfgs_status']==s for r in checks)
                               for s in set(r['bfgs_status'] for r in checks)},
        max_bfgs_rel_gradient=max(r['bfgs_rel_gradient'] for r in checks),
        max_certificate_train_shift=max(r['certificate_max_train_shift'] for r in checks),
        max_certified_rel_gradient=max(r['certified_rel_gradient'] for r in checks),
        max_abs_sum_of_gains=max(r['gain_sum_abs'] for r in checks))
    (out/'audit.json').write_text(json.dumps(manifest,indent=2,sort_keys=True,allow_nan=False)+'\n',
                                 encoding='utf-8')
    print(json.dumps(manifest['counts']),flush=True)
    for r in short:
        if r['case']=='primary':
            print(r,flush=True)


if __name__=='__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--data',type=Path,default=DATA)
    ap.add_argument('--operators',type=Path,default=OPER)
    ap.add_argument('--out',type=Path,default=HERE/'tables')
    args = ap.parse_args()
    execute(args.data,args.operators,args.out)
