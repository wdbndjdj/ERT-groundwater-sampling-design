"""Post-fit reconciliation with production exports; never called by a refitter."""
from __future__ import annotations

from refit import CASES, NAMES
from readback import (DATA, HERE, OPER, digest, electrode_data, folds, indices_sha,
                      map_layouts, maxabs, panels, records, save, screen, verify)
from reselect import derive_groups, OFFSETS, ORIGIN

import argparse
from collections import defaultdict
import json
from pathlib import Path
import numpy as np

MATCH = {
    'main':'primary','pre_shared':'three','no_E7':'omit_E7','positive':'positive',
    'no_gain':'no_gain','other_figure':'alt_F1','affine':'affine','D2_short':'D2_14_16',
    'D2_wide':'D2_13_17','width_small':'narrow','width_large':'wide','refined':'refined_fixed'}
SUPPORT = {c.name:c.support for c in CASES}
NOMINAL = ('B',*NAMES[2:])


class Comparison:
    def __init__(self):
        self.checks = {}

    def compare(self,name,a,b,atol=0.):
        x, y = np.asarray(a), np.asarray(b)
        verify(x.shape==y.shape, f'{name}: shape mismatch')
        if x.dtype.kind in 'fiu' and y.dtype.kind in 'fiu':
            delta = maxabs(x.astype(float)-y.astype(float))
        else:
            delta = float(not np.array_equal(x,y))
        verify(delta<=atol, f'{name}: delta {delta} (allowed {atol})')
        summary = self.checks.setdefault(name,dict(check=name,values=0,max_abs=0.,atol=atol))
        verify(summary['atol']==atol, f'{name}: inconsistent tolerance')
        summary['values'] += int(x.size)
        summary['max_abs'] = max(delta,summary['max_abs'])

    def table(self):
        return sorted(self.checks.values(),key=lambda s:s['check'])


def input_checks(check,data,oper,tables,coords,panel):
    published = records(data/'electrodes.csv')
    check('electrode_order',[int(r['electrode_id']) for r in published],np.arange(1,289))
    check('electrode_positions',coords,[[float(r[k]) for k in ('x_m','y_m','depth_m')]
                                       for r in published],1e-12)
    published = records(data/'layout_support_audit.csv')
    check('raw_keys',panel['q'],[[int(r[k]) for k in 'ABMN'] for r in published])
    check('line_identity',panel['line'],[r['line'] for r in published])
    check('raw_TX2_lines',panel['tx2'][:,1:],
          [[int(r[f'R{n}_tx2_line']) for n in [3,4,8,9]] for r in published])
    check('canonical_signed_resistance',panel['res'][:,1:],
          [[float(r[f'R{n}_ohm']) for n in [3,4,8,9]] for r in published])
    check('manual_before_geometry',panel['masks']['main'],[int(r['manual_window']) for r in published])
    check('positive_before_geometry',panel['masks']['positive'],
          [int(r['positive_no_window']) for r in published])
    check('three_before_geometry',panel['masks']['three'],
          [int(r['manual_window'])*int(r['same_line_control']) for r in published])
    pairs = {(r['line'],r['q_key']):r for r in records(data/'pairs.csv')
             if r['contrast']=='R1_R3'}
    for i in np.flatnonzero(panel['masks']['three']):
        identifier = '-'.join(map(str,panel['q'][i]))
        entry = pairs[panel['line'][i],identifier]
        check('pre_signed_resistance',panel['res'][i,:2],
              [float(entry['res_before_ohm']),float(entry['res_after_ohm'])])
        check('pre_TX2_lines',panel['tx2'][i,:2],
              [int(entry['tx2_before_line']),int(entry['tx2_after_line'])])
    maps,stats,_ = map_layouts(data,coords)
    for table in ('sources.csv','sources_F1_alternative.csv'):
        rows = records(data/table)
        for event in sorted(set(r['event'] for r in rows)):
            event_rows = [r for r in rows if r['event']==event]
            for kind,prefix in [('similarity',''),('affine','affine_')]:
                positions = maps[event_rows[0]['figure'],kind,event]
                check('digitised_map_6dp',positions.round(6),
                      [[float(r[prefix+c+'_m']) for c in 'xy'] for r in event_rows])
    reference = {(r['figure'],r['transform']):r for r in records(data/'registration.csv')}
    for r in stats:
        d = reference[r['figure'],r['transform']]
        # The separate Fig. 5 alternative F1 map enters our max_source_loo_shift_m;
        # compare only diagnostics defined on exactly the same control set.
        for k in ('rms_m','max_m','loo_rms_m','loo_max_m'):
            check('registration_controls',round(r[k],6),float(d[k]))
    for own,main in zip(records(tables/'projection_convergence.csv'),
                        records(oper/'convergence.csv'), strict=True):
        check('mesh_component',own['component'],main['component'])
        for k in ('rel_l2','cosine','max_abs'):
            check('mesh_projection_diagnostics',float(own[k]),float(main[k]),1e-12)


def split_checks(check,prod,panel,masks,partitions):
    for r in records(prod/'members.csv'):
        key = SUPPORT[MATCH[r['variant']]]
        used = np.flatnonzero(masks[key])
        check('support_sha256',indices_sha(used),r['used'])
        check('support_counts',[len(used),int(panel['cross'][used].sum())],
              [int(r['n']),int(r['cross'])])
    _,bands = derive_groups(panel['q'],masks['main'],partitions['main'])
    indexed = {(r['pair'],r['code']):r for r in bands if r['validation_n']}
    nonempty = records(prod/'bands.csv')
    verify(len(nonempty)==len(indexed), 'Band count')
    for r in nonempty:
        t = indexed[r['fold'],int(r['code'])]
        check('inner_sha256',[t['train_sha256'],t['validation_sha256']],
              [r['train_hash'],r['val_hash']])
        check('inner_counts',[t['train_n'],t['validation_n']],[int(r['ntrain']),int(r['nvalidate'])])
    for r in records(prod/'splits.csv'):
        support = SUPPORT[MATCH[r['variant']]]
        pair = r['fold']
        e,f = map(lambda s:int(s[1:]),pair.split('-'))
        eligible = ~np.isin(panel['holes'],[e,f]).any(axis=1)
        tr = np.flatnonzero(eligible & masks[support])
        te = partitions[support].get(pair,(None,np.empty(0,dtype=int)))[1]
        check('outer_sha256',[indices_sha(tr),indices_sha(te)],[r['tr_hash'],r['te_hash']])
        check('outer_counts',[len(tr),len(te)],[int(r['ntrain']),int(r['ntest'])])
        if support=='main':
            absent = [t['code'] for t in bands if t['pair']==pair and not t['validation_n']]
            check('empty_inner_codes',absent,list(map(int,r['empty_codes'].split(';'))) if r['empty_codes'] else [])


def nested_checks(check,prod,nested,partitions,written):
    values = records(nested/'all_shifts.csv')
    rankings = defaultdict(list)
    for v in values:
        rankings[v['event'],v['pair']].append(v)
    table = {(r['event'],r['fold']):r for r in records(prod/'choices.csv')}
    verify(len(rankings)==len(table)==12,'Number of outer selections')
    predictions = {}
    with np.load(nested/'shortlist.npz',allow_pickle=False) as archive:
        for (event,pair), entries in rankings.items():
            prefix = event+'__'+pair+'__'
            tr,te = partitions[pair]
            ordered = sorted(entries,key=lambda t:int(t['rank']))
            rank = [int(t['index']) for t in ordered]
            loss = np.array([float(t['loss']) for t in sorted(entries,key=lambda t:int(t['index']))])
            check('shift_grid',sorted(rank),np.arange(81))
            check('candidate_labels',[[float(v['dx']),float(v['dy'])] for v in ordered],
                  [OFFSETS[k] for k in rank])
            ix = archive[prefix+'ix']
            coeff = archive[prefix+'coef']
            pred = archive[prefix+'pred']
            saved = prod/(event+'_'+pair+'.npz')
            written[saved.name] = digest(saved)
            with np.load(saved,allow_pickle=False) as z:
                check('nested_train_indices',tr,z['tr'])
                check('nested_test_indices',te,z['te'])
                check('nested_pooled_losses',loss,z['inner'],2e-6)
                check('nested_complete_ranks',rank,z['rank'])
                check('nested_shortlist',ix,z['ix'])
                check('nested_refit_coefficients',coeff,z['coef'],2e-6)
                check('nested_refit_predictions',pred,z['pred'],2e-6)
            p = table[event,pair]
            check('nested_selected_index',rank[0],int(p['ix']))
            check('nested_selected_coordinates',OFFSETS[rank[0]],[float(p['dx']),float(p['dy'])])
            check('nested_reported_gap',loss[rank[1]]-loss[rank[0]],float(p['gap']),2e-6)
            check('nested_reported_inner_loss',[loss[ORIGIN],loss[rank[0]]],
                  [float(p['K_inner']),float(p['F_inner'])],2e-6)
            top = [list(ix).index(j) for j in rank[:10]]
            predictions[event,pair] = dict(F=(pred[:,top[0]],coeff[2,top[0]]),
                                            M=(pred[:,top].mean(axis=1),None))
    return predictions


def score_checks(check,prod,tables,panel,partitions,selected):
    names = {name:name for name in NOMINAL}
    names.update({'pos_'+name:name+'+' for name in NOMINAL[1:]})
    own = {(r['case'],r['event'],r['pair'],r['model']):r for r in records(tables/'pair_scores.csv')}
    predicted = {}
    base = records(prod/'folds.csv')
    derived = defaultdict(dict)
    with np.load(tables/'predictions.npz',allow_pickle=False) as packed:
        for main in base:
            variant,event,pair,name = [main[k] for k in ('variant','event','fold','model')]
            case = MATCH[variant]
            support = SUPPORT[case]
            tr,te = partitions[support][pair]
            truth = panel['y'][event][te]
            key = variant,event,pair
            if name in ('F','M'):
                if selected is None:
                    continue
                values,amp = selected[event,pair][name]
            else:
                r = own[case,event,pair,names[name]]
                amp = float(r['amplitude'])
                subkey = f'{case}__{event}__{pair}'
                if subkey not in predicted:
                    predicted[subkey] = packed[subkey]
                channel = name.removeprefix('pos_')
                if name.startswith('pos_') and amp==0.:
                    channel = 'B'
                values = predicted[subkey][:,NOMINAL.index(channel)]
            if amp is not None:
                check('amplitudes',amp,float(main['amplitude']),2e-6)
            check('fold_sizes',[len(tr),len(te)],[int(main['ntr']),int(main['n'])])
            e = values-truth
            a = abs(e)
            metric = dict(mdae=np.median(a),mae=np.mean(a),rmse=np.sqrt(np.mean(e*e)),
                          bias=np.median(e),p90=np.quantile(a,.90),
                          hit=np.mean(np.sign(truth)==np.sign(values)))
            for k,v in metric.items():
                check('pair_'+k,v,float(main[k]),2e-6)
            derived[variant,event,name][pair] = metric
            predicted[variant,event,pair,name] = values
    for r in records(prod/'means.csv'):
        variant,event,name = [r[k] for k in ('variant','event','model')]
        if selected is None and name in ('F','M'):
            continue
        entries = derived[variant,event,name]
        for k in ('mdae','mae','rmse','bias','p90'):
            check('aggregate_'+k,np.mean([t[k] for t in entries.values()]),float(r[k]),2e-6)
    for r in records(prod/'contrasts.csv'):
        var,event,left,right = [r[k] for k in ('variant','event','actual','alternative')]
        if selected is None and ({left,right} & {'F','M'}):
            continue
        a,b = derived[var,event,left],derived[var,event,right]
        diff = np.array([b[p]['mdae']-a[p]['mdae'] for p in a])
        ab = np.array([b[p]['mae']-a[p]['mae'] for p in a])
        omit = [np.delete(diff,j).mean() for j in range(len(diff))]
        check('signed_contrasts',[diff.mean(),ab.mean(),min(omit),max(omit)],
              [float(r[k]) for k in ('delta_mdae','delta_mae','omit_min','omit_max')],2e-6)
        check('pair_wins',int((diff>0).sum()),int(r['wins']))
    detail = defaultdict(list)
    for row in records(prod/'predictions.csv'):
        detail[row['variant'],row['event'],row['fold']].append(row)
    for (var,evt,pair), rows in detail.items():
        te = partitions[SUPPORT[MATCH[var]]][pair][1]
        check('detail_order',te,[int(r['row']) for r in rows])
        check('observed_100ln',panel['y'][evt][te],[float(r['obs']) for r in rows],1e-11)
        for name in (*NOMINAL,'F','M'):
            if rows[0][name] and (selected is not None or name not in ('F','M')):
                check('prediction_'+name,predicted[var,evt,pair,name],
                      [float(r[name]) for r in rows],2e-6)


def execute(data,oper,prod,tables,nested,out):
    out.mkdir(exist_ok=True,parents=True)
    compare = Comparison()
    check = compare.compare
    coords,raw,_ = electrode_data(data)
    panel = panels(coords,raw)
    del raw
    _,valid,_ = screen(oper,'primary',coords,panel)
    masks = {k:valid & m for k,m in panel['masks'].items()}
    partitions = {k:folds(panel,m) for k,m in masks.items()}
    used = [prod/name for name in ['members.csv','splits.csv','bands.csv','folds.csv',
            'means.csv','contrasts.csv','predictions.csv','choices.csv']]
    files = {p.name:digest(p) for p in used}
    input_checks(check,data,oper,tables,coords,panel)
    split_checks(check,prod,panel,masks,partitions)
    selected = None if nested is None else nested_checks(check,prod,nested,partitions['main'],files)
    score_checks(check,prod,tables,panel,partitions,selected)
    label = 'fixed_only' if nested is None else 'all'
    save(out/(label+'_differences.csv'),compare.table())
    meta = dict(scope=label,checks=len(compare.checks),production_sha256=files,
                fit_tables_sha256={f.name:digest(f) for f in tables.glob('*') if f.is_file()},
                nested_sha256={} if nested is None else {f.name:digest(f) for f in nested.glob('*')
                                                        if f.is_file()},
                reconcile_sha256=digest(Path(__file__)))
    (out/(label+'_manifest.json')).write_text(json.dumps(meta,indent=2,sort_keys=True)+'\n',
                                             encoding='utf-8')
    print('Reconciled',label,'checks',len(compare.checks))
    for item in compare.table():
        print(item['check'],item['values'],f"{item['max_abs']:.6g}")


if __name__=='__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--data',type=Path,default=DATA)
    ap.add_argument('--operators',type=Path,default=OPER)
    ap.add_argument('--production',type=Path,default=OPER.parent/'results')
    ap.add_argument('--tables',type=Path,default=HERE/'tables')
    ap.add_argument('--nested',type=Path,default=HERE/'nested')
    ap.add_argument('--fixed-only',action='store_true')
    ap.add_argument('--out',type=Path,default=HERE/'matching')
    args = ap.parse_args()
    execute(args.data,args.operators,args.production,args.tables,
            None if args.fixed_only else args.nested,args.out)
