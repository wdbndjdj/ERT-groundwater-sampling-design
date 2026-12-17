"""Collect manuscript checks without field observations, key-wise forecasts or row-level metadata."""
from pathlib import Path
import csv, json, math, statistics
HERE=Path(__file__).resolve().parent
G=HERE.parent
Q=G.parent

def jsonread(path):
    return json.loads(path.read_text(encoding='utf8'))

def rows(path):
    with path.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))

def number(s):
    if s=='':return None
    try:return int(s)
    except ValueError:
        try:return float(s)
        except ValueError:return s

def keep(table,fields):
    return [{k:number(r[k]) for k in fields.split()} for r in table]

def md():
    base=G/'challenge'
    C=jsonread(base/'checks.json')
    assert C['n_contrasts']==54 and C['n_folds']==45 and C['blocked_everywhere']==[5]
    assert C['nested_access']['matched_index_hashes']==720 and max(C['max_abs_error'].values())<1.e-8
    access=rows(base/'inner_access.csv')
    assert len(access)==180 and all(int(r[k])==0 for r in access for k in ('e05_fit','e05_val','e05_outer_fit'))
    exposure=rows(base/'exposure.csv')
    per=[(int(r['n05']),int(r['n_test'])) for r in exposure if r['population']=='intersection' and r['epoch']=='t03']
    assert sum(a for a,b in per)==456 and sum(b for a,b in per)==1810
    bounds=keep(rows(base/'bounds.csv'),'population epoch contrast stat n n05 observed without shift_min shift_max nearest_zero nearest_ratio_pct arbitrary_min_lower arbitrary_min_witness arbitrary_max_witness arbitrary_max_upper')
    for r in bounds:
        assert r['arbitrary_min_lower']<=r['shift_min']+1.e-9<=r['observed']+2.e-9
        assert r['arbitrary_max_upper']>=r['shift_max']-1.e-9>=r['observed']-2.e-9
        if r['stat']=='mae':
            for lab in ('min','max'):
                key='arbitrary_'+lab
                assert abs(r[key+'_witness']-r[key+('_lower' if lab=='min' else '_upper')])<1.e-10
    shallow=G/'shallow/field'
    counts=jsonread(shallow/'checks.json')
    assert counts['n_fits']==360 and counts['n_surrogate_fits']==270 and counts['references_max_abs_error']<1.e-8
    means=keep(rows(shallow/'means.csv'),'population epoch model n mdae mae mdae_wins_vs_K mae_wins_vs_K')
    folds=rows(shallow/'folds.csv')
    for r in means:
        items=[item for item in folds if all(r[k]==item[k] for k in ('population','epoch','model'))]
        assert len(items)==5
        for key in ('mdae','mae'):
            assert abs(statistics.mean(float(a[key]) for a in items)-r[key])<1.e-10
    return dict(nested_access=C['nested_access'],common_exposure=[list(v) for v in per],e05=bounds,shallow=means)

def cape():
    base=G/'cape_perturb'
    C=jsonread(base/'checks.json')
    assert C['cases']==264 and C['certificate_pairs_checked']==4752
    assert C['max_new_failures']==C['max_new_sign_reversals']==0
    assert max(C['max_interval_excess'],C['max_bound_excess'])<1.e-10
    assert max(C['max_independent_error'],C['max_jvp_vs_gram_relative_l2'])<1.e-9
    summary=keep(rows(base/'summary.csv'),'fold cm n new_fail positive_ridge positive_refined sig_rel_median D_median ridge_ratio_median ratio_median ratio_max refined_over_actual_median refined_over_actual_max')
    assert len(summary)==8 and sum(t['positive_refined'] for t in summary if t['cm'])==180
    study=jsonread(Q/'cape/orbits/fixed_primary_1.25_nested/checks.json')
    return dict(cases=C['cases'],fits=C['fits'],checked=C['certificate_pairs_checked'],
        mirror_ties=study['n_double'],outer=study['n_outer'],offsets=summary)

def anomaly():
    base=G/'anomaly'
    rec=jsonread(base/'replay_checks.json')
    assert rec['reference_max_error']<1.e-10 and rec['direct_innovation_error']<1.e-10
    use='n pools pre_ties new_ties new_set_changes_after_rounding changed exact_hindsight_loss both_endpoints_reachable'
    A=jsonread(base/'utility_checks.json')
    panel=A['unflagged_panel'];single=A['unflagged_single']
    replay=keep(rows(base/'replay_phases.csv'),'design phase budget directions_files dates pre_to_new pre_gain_mid new_gain_mid pre_gain_B new_gain_B pre_tie new_tie wins losses unchanged changed')
    design=[]
    for grid in ('coarse','fine'):
        design.extend(keep(rows(base/f'design_{grid}.csv'),'grid direction level noise k n pre_J proxy_J exact_opt best_feasible upper err_pre err_proxy err_opt_lower err_opt_upper'))
    assert len(design)==288 and len(replay)==50
    return dict(panel=panel,single=single,checks={k:rec[k] for k in use.split()},field=replay,benchmark=design)

def compare(a,b,stats,where=''):
    if isinstance(a,dict):
        assert a.keys()==b.keys(),where
        for k in a:compare(a[k],b[k],stats,where+'/'+k)
    elif isinstance(a,list):
        assert len(a)==len(b),where
        for index,(x,y) in enumerate(zip(a,b)):compare(x,y,stats,where+f'/{index}')
    elif isinstance(a,float):
        assert isinstance(b,(int,float)) and math.isfinite(b),where
        tolerance=1.e-5 if where.endswith('/upper') else 1.e-7
        difference=abs(a-b)/max(1.,abs(a))
        assert difference<=tolerance,(where,a,b)
        stats['max_scaled_error']=max(stats['max_scaled_error'],difference)
        stats['numeric']+=1
    else:
        assert a==b,(where,a,b)
        stats['exact']+=1

def dump(path,values):
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(values,ensure_ascii=False,separators=(',',':'),allow_nan=False)+'\n',encoding='utf8')

def check(stage):
    actual={'md':md,'cape':cape,'anomaly':anomaly}[stage]()
    filename=stage+'.json'
    out=HERE/'observed'/filename
    dump(out,actual)
    stats=dict(numeric=0,exact=0,max_scaled_error=0.)
    compare(jsonread(HERE/'expected'/filename),jsonread(out),stats)
    return stats
