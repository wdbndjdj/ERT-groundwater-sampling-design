"""Second pass over aggregate files, using nested dictionaries and Python means.
This validates score accounting, table entries, support equality and decomposition."""
from collections import defaultdict
from statistics import fmean
from pathlib import Path
import csv,json,math,hashlib

HERE=Path(__file__).resolve().parent;OUT=HERE/'r5'
def rows(filename):
    with (OUT/filename).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def asdate(values):
    return fmean(fmean(fmean(records) for records in files.values()) for files in values.values())
def select(data,support,series,phase,model,field):
    values=defaultdict(lambda:defaultdict(list))
    for r in data:
        if r['support']!=support or r['phase']!=phase or (series=='main' and int(r['flag'])):continue
        if model and model!=r['model']:continue
        values[r['day']][r['survey']].append(float(r[field]))
    assert all(len(obs)==(6 if model else 1) for day in values.values() for obs in day.values())
    return asdate(values)
def review():
    checks=json.loads((OUT/'verification.json').read_text())
    assert checks['splits']==198 and len(checks['independent_inner_samples'])==3
    folds=rows('folds.csv'); mirror=rows('mirror.csv'); cells=rows('comparison.csv')
    assert (len(folds),len(mirror),len(cells))==(2376,99,24)
    counts={};err=[]
    for r in folds:
        key=r['support'],r['survey'],r['fold']
        if key in counts:assert counts[key]==(r['n_train'],r['n'])
        counts[key]=(r['n_train'],r['n'])
    assert len(counts)==594
    for (s,n,k),(train,test) in counts.items():
        if s!='score_only':continue
        assert train==counts['primary',n,k][0] and test==counts['R5',n,k][1]
    for c in cells:
        args=(c['support'],c['series'],c['phase'])
        recomputed={m:select(folds,*args,m,'mdae') for m in ['B','K','F','M']}
        for field in ['D','MAE_I','MAE_P','MAE_mid']:
            recomputed[field]=select(mirror,*args,None,field)
        x=recomputed
        x['advantage']=x['MAE_P']-x['MAE_I']
        x['agreement']=x['advantage']/(2*x['D'])
        x['K_over_B_pct']=100*(x['B']-x['K'])/x['B']
        x['K_over_F_pct']=100*(x['F']-x['K'])/x['F']
        x['F_minus_K']=x['F']-x['K']
        assert abs(x['agreement'])<=1
        for label,val in recomputed.items():err.append(abs(val-float(c[label])))
    residual=max(abs(float(x['total'])-float(x['scoring_set'])-float(x['refit_and_reselection'])) for x in rows('decomposition.csv'))
    assert max(err)<1.e-11 and residual<1.e-12
    for fname in ('R5_BRIDGE','RECIPROCAL_PROTOCOL'):
        expected=(HERE/(fname+'.sha256')).read_text().split()[0]
        assert hashlib.sha256((HERE/(fname+'.md')).read_bytes()).hexdigest()==expected
    summary={'cells_verified':len(err),'max_abs_error':max(err),'max_decomposition_residual':residual,
             'matched_train_test_counts':True,'protocol_hashes_passed':True}
    (OUT/'table_verification.json').write_text(json.dumps(summary,indent=2),encoding='utf-8')
    print(json.dumps(summary,indent=2))
if __name__=='__main__':review()
