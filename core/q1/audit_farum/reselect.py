"""Independent nested search of every half-metre translation on the Farum grid.

Uses the refit.py certificate. No production choices, bands, masks or scores are
read. Workers receive training-only labels; the parent scores after all 12 returns.
"""
from __future__ import annotations

from refit import (Case, NAMES, bfgs, electrode_features, estimates, integrate, penalty)
from readback import (DATA, HERE, OPER, digest, electrode_data, folds, indices_sha,
                      map_layouts, panels, save, screen, verify)

from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import argparse
import json
from pathlib import Path
import time

import numpy as np
from scipy.linalg import block_diag

AXIS = np.arange(-4,5)/2
OFFSETS = [(x,y) for x in AXIS for y in AXIS]
ORIGIN = OFFSETS.index((0.,0.))


def derive_groups(q, keep, partitions):
    """Group by occupied (hole, depth band) sets, before any measured screening."""
    active = sorted(set(((q.ravel()-1)//32+1).tolist()))
    bands = []
    boreholes = []
    contacts = []
    for quad in q:
        occupied = frozenset(((int(k)-1)//32+1, ((int(k)-1)%32)//8) for k in quad)
        bands.append(occupied)
        boreholes.append({hole for hole,_ in occupied})
        contacts.append(frozenset(map(int,quad)))
    splits, audit = {}, []
    for pair,(tr,te) in partitions.items():
        held = set.union(*(boreholes[i] for i in te))
        eligible = [i for i,h in enumerate(boreholes) if h.isdisjoint(held)]
        verify(np.array_equal(tr,[i for i in eligible if keep[i]]), 'Outer train mismatch')
        raw_groups = defaultdict(list)
        for i in eligible:
            raw_groups[bands[i]].append(i)
        inside = []
        covered = []
        for group, raw in raw_groups.items():
            # The code is an export label only. It is not used for splitting.
            code = sum(2**(4*active.index(h)+band) for h,band in group)
            forbidden = frozenset.union(*(contacts[i] for i in raw))
            validation = np.array([i for i in raw if keep[i]], dtype=int)
            candidates = [i for i in eligible if contacts[i].isdisjoint(forbidden)]
            training = np.array([i for i in candidates if keep[i]],dtype=int)
            audit.append(dict(pair=pair,code=code,raw_n=len(raw),train_n=len(training),
                              validation_n=len(validation),train_sha256=indices_sha(training),
                              validation_sha256=indices_sha(validation)))
            if len(validation)==0:
                continue
            verify(len(training)>0, 'No inner training data')
            verify(not np.intersect1d(q[training],q[validation]).size, 'Inner electrode leak')
            inside.append((training,validation))
            covered.extend(validation)
        verify(np.array_equal(sorted(covered), tr), 'Inner coverage not one-to-one')
        splits[pair] = inside
    return splits, sorted(audit,key=lambda r:(r['pair'],r['code']))


def candidates(maps, S):
    """Form the full candidates by block quadrature before fitting any responses."""
    field, constraints = {}, {}
    for event in ('F1','F2'):
        field[event],constraints[event] = [],[]
    for step in OFFSETS:
        moved = {k:xy + np.array(step) for k,xy in maps.items()}
        values = integrate(moved, Case('shifted'))
        projected = S @ values
        for event,col in [('F1',2), ('F2',5)]:
            columns = [0,1,col]
            field[event].append(projected[:,columns])
            constraints[event].append(penalty(values[:,columns]))
    return {e:(np.asarray(field[e]),np.asarray(constraints[e])) for e in field}


def search(task):
    event, pair, tr, te, inner, packed_y, q, designs, priors = task
    verify(packed_y.shape == tr.shape and np.isfinite(packed_y).all(), 'Training-label dimensions')
    lookup = {int(i):k for k,i in enumerate(tr)}
    verify(set(te).isdisjoint(lookup),'Outer test label')
    diagnostics = defaultdict(list)
    def fit_block(train,val,selection):
        gains = electrode_features(q[train],True)
        gain_prior = np.eye(gains.shape[1])*1.2
        y = packed_y[[lookup[i] for i in train]]
        result = np.empty((len(val),len(selection)))
        coefficients = np.empty((3,len(selection)))
        for k,j in enumerate(selection):
            X = np.column_stack([designs[j,train],gains])
            P = block_diag(priors[j],gain_prior)
            b,d = bfgs(X,y,P,3)
            result[:,k] = designs[j,val]@b[:3]
            coefficients[:,k] = b[:3]
            for key in ('coarse_status','bfgs_status','bfgs_rel_gradient','certified_rel_gradient',
                        'gain_sum_abs','certificate_max_train_shift'):
                diagnostics[key].append(d[key])
        return result, coefficients
    losses = []
    for train,val in inner:
        result,_ = fit_block(train,val,range(len(OFFSETS)))
        truth = packed_y[[lookup[i] for i in val]]
        losses.extend(abs(result-truth[:,None]))
    verify(len(losses) == len(tr), 'Pooled validation size')
    loss = np.median(np.array(losses),axis=0)
    # Stable ties: Python's tuple order makes the smaller grid index win.
    ranking = sorted(range(len(OFFSETS)), key=lambda j:(loss[j],j))
    first = ranking[0]
    shortlist = sorted(set([ORIGIN]+ranking[:10]))
    prediction,coef = fit_block(tr,te,shortlist)
    summary = dict(event=event,pair=pair,training_n=len(tr),test_n=len(te),inner=len(inner),
        fits=len(inner)*len(OFFSETS),outer_refits=len(shortlist),selected=first,
        dx=OFFSETS[first][0],dy=OFFSETS[first][1],gap=loss[ranking[1]]-loss[first],
        origin_mdae=loss[ORIGIN],selected_mdae=loss[first],
        origin_amplitude=coef[2,shortlist.index(ORIGIN)],
        selected_amplitude=coef[2,shortlist.index(first)],
        coarse_warnings=sum(int(v!=0) for v in diagnostics['coarse_status']),
        precision_warnings=sum(int(v!=0) for v in diagnostics['bfgs_status']),
        **{f'max_{k}':max(v) for k,v in diagnostics.items() if not k.endswith('_status')})
    rank_table = [dict(event=event,pair=pair,index=j,rank=i+1,
                       dx=OFFSETS[j][0],dy=OFFSETS[j][1],loss=loss[j]) for i,j in enumerate(ranking)]
    return (summary,rank_table,shortlist,prediction,coef)


def execute(data,oper,out,workers):
    verify(1 <= workers <= 2, 'Use one or two workers')
    out.mkdir(parents=True,exist_ok=True)
    start = time.perf_counter()
    coords,source,_ = electrode_data(data)
    panel = panels(coords,source)
    del source
    layouts,_,_ = map_layouts(data,coords)
    S,ok,_ = screen(oper,'primary',coords,panel)
    candidates_by_event = candidates(layouts,S)
    keep = panel['masks']['main'] & ok
    partitions = folds(panel,keep)
    inner, band_rows = derive_groups(panel['q'],keep,partitions)
    save(out/'bands.csv',band_rows)
    tasks = []
    for pair,(tr,te) in partitions.items():
        for event in ('F1','F2'):
            tasks.append((event,pair,tr,te,inner[pair],panel['y'][event][tr],
                         panel['q'],*candidates_by_event[event]))
    sealed = []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for result in pool.map(search,tasks):
            sealed.append(result)
            summary = result[0]
            print(summary['event'],summary['pair'],'shift',summary['selected'],
                  'fits',summary['fits'],'elapsed',round(time.perf_counter()-start,1),flush=True)
    save(out/'choices.csv',[s[0] for s in sealed])
    save(out/'all_shifts.csv',[r for result in sealed for r in result[1]])
    # No test outcomes have been used in fitting or selecting a translation.
    packed, pair_scores = {},[]
    for info,ranked,shortlist,prediction,coef in sealed:
        event,pair = info['event'],info['pair']
        key = event+'__'+pair
        packed[key+'__ix'] = np.array(shortlist)
        packed[key+'__coef'] = coef
        packed[key+'__pred'] = prediction
        y = panel['y'][event][partitions[pair][1]]
        top = [shortlist.index(r['index']) for r in ranked[:10]]
        outputs = {'K':prediction[:,shortlist.index(ORIGIN)],'F':prediction[:,top[0]],
                   'M':np.mean(prediction[:,top],axis=1)}
        for name,v in outputs.items():
            pair_scores.append(dict(event=event,pair=pair,model=name,n=len(y),**estimates(y,v)))
    np.savez_compressed(out/'shortlist.npz',**packed)
    save(out/'pair_scores.csv',pair_scores)
    means = []
    for event in ('F1','F2'):
        for name in ('K','F','M'):
            rows = [r for r in pair_scores if r['event']==event and r['model']==name]
            means.append(dict(event=event,model=name,pairs=len(rows),n=sum(r['n'] for r in rows),
                              **{key:np.mean([r[key] for r in rows]) for key in
                              ('mdae','mae','rmse','p90','bias_pred_minus_obs')}))
    save(out/'means.csv',means)
    metrics = dict(outer=len(tasks),inner_groups_one_event=sum(map(len,inner.values())),
                   empty_inner_groups_one_event=sum(r['validation_n']==0 for r in band_rows),
                   inner_fits=sum(s[0]['fits'] for s in sealed),
                   outer_refits=sum(s[0]['outer_refits'] for s in sealed),
                   coarse_warnings=sum(s[0]['coarse_warnings'] for s in sealed),
                   precision_warnings=sum(s[0]['precision_warnings'] for s in sealed),
                   min_first_second_gap=min(s[0]['gap'] for s in sealed),
                   max_certified_rel_gradient=max(s[0]['max_certified_rel_gradient'] for s in sealed),
                   max_abs_gain_sum=max(s[0]['max_gain_sum_abs'] for s in sealed),
                   max_certificate_train_shift=max(s[0]['max_certificate_max_train_shift'] for s in sealed),
                   at_boundary=int(sum(max(abs(s[0]['dx']),abs(s[0]['dy']))==2 for s in sealed)),
                   hashes={f.name:digest(f) for f in (HERE/'readback.py',HERE/'refit.py',
                            HERE/'reselect.py',data/'inputs.csv',data/'marker_pixels.csv',
                            data/'selected_tx2.zip',oper/'primary.npz')})
    (out/'audit.json').write_text(json.dumps(metrics,indent=2,sort_keys=True,allow_nan=False)+'\n',
                                  encoding='utf-8')
    print(json.dumps(metrics),flush=True)


if __name__=='__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--data',type=Path,default=DATA)
    ap.add_argument('--operators',type=Path,default=OPER)
    ap.add_argument('--out',type=Path,default=HERE/'nested')
    ap.add_argument('--workers',type=int,default=2)
    args = ap.parse_args()
    execute(args.data,args.operators,args.out,args.workers)
