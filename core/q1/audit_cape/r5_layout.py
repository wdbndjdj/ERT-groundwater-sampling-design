"""Freeze membership and packed geometry for the 5% sensitivity; no measured
labels stored in the layout. Run before r5_run.py."""
from pathlib import Path
import json,hashlib
import numpy as np
import pandas as pd
from geometry_check import ROOT,A,Design,identical

OUT=ROOT/'r5'
def restriction():
    d=Design()
    rows=pd.read_csv(A/'geometry.csv').set_index('row_id').sort_index()
    obs=pd.read_csv(A/'resistance.csv',float_precision='round_trip').set_index('row_id').sort_index()
    pair=rows[rows.index<rows.reciprocal_row_id]
    assert len(pair)==3600
    identical(pair[list('ABMN')],rows.loc[pair.reciprocal_row_id,list('MNAB')])
    first=obs.loc[pair.index].to_numpy();second=obs.loc[pair.reciprocal_row_id].to_numpy()
    den=abs(first)+abs(second)
    good=np.isfinite(den)&(den>0)
    ratio=np.divide(2*abs(first-second),den,out=np.full_like(den,np.inf),where=good)
    qc=np.ones((d.size,obs.shape[1]),bool)
    np.logical_and.at(qc,pair.key_id.to_numpy()-1,ratio<=.05)
    primary=[i for i,name in enumerate(obs.columns) if i and name not in d.flagged]
    assert len(primary)==31
    shared=d.common&qc[:,primary].all(1)
    assert shared.sum()==2620 and shared[d.fold_id>0].sum()==2088
    for s in d.meta:
        c=0 if s=='pre' else obs.columns.get_loc(s)
        ok=shared&qc[:,c]&d.eligible[s,'fixed']
        assert np.all(ok==shared) if c in primary else True
        d.eligible[s,'R5']=ok
    return d,shared,ratio

def write():
    OUT.mkdir(exist_ok=True);(OUT/'fits').mkdir(exist_ok=True)
    d,shared,ratio=restriction()
    supports=[]; splits=[]
    base={'q':d.q,'order':d.order}
    for k,(_,_,groups) in d.groups.items():
        base[f'fit_{k}']=np.array([np.isin(np.arange(d.size),tr) for tr,_ in groups])
        base[f'val_{k}']=np.array([np.isin(np.arange(d.size),te) for _,te in groups])
    for s,(day,phase,flag) in d.meta.items():
        ok=d.eligible[s,'R5'];base[s]=ok
        supports.append(dict(survey=s,day=day,phase=phase,flag=flag,n=int(ok.sum()),
                       cross=int(ok[d.fold_id!=0].sum()),single=int(ok[d.fold_id==0].sum())))
        tested=[]
        for k in range(1,7):
            tr,te,inner=d.split(s,k,'R5'); tested.append(te)
            base[s+'_tr'+str(k)]=tr;base[s+'_te'+str(k)]=te
            splits.append(dict(survey=s,fold=k,n_train=len(tr),n_test=len(te),n_groups=len(inner),
                          minfit=min(len(f) for f,v in inner),minval=min(len(v) for f,v in inner),
                          tr_hash=hashlib.sha256(tr.astype('<i8').tobytes()).hexdigest(),
                          te_hash=hashlib.sha256(te.astype('<i8').tobytes()).hexdigest()))
        identical(np.sort(np.concatenate(tested)),np.where(ok&(d.fold_id!=0))[0])
    np.savez_compressed(OUT/'layout.npz',**base)
    pd.DataFrame(supports).to_csv(OUT/'supports.csv',index=False)
    df=pd.DataFrame(splits); df.to_csv(OUT/'splits.csv',index=False)
    report=dict(keys=int(shared.sum()),cross=int((shared&(d.fold_id!=0)).sum()),single=int((shared&(d.fold_id==0)).sum()),
                all_file_min_abs_distance_to_threshold=float(np.min(abs(ratio-.05))),exact_threshold_n=int((ratio==.05).sum()),
                folds=len(df),inner_groups=int(df.n_groups.sum()),total_inner_grid=int(117*df.n_groups.sum()),
                outer_grid=int(117*len(df)),all_validation_labels=int(df.n_train.sum()),all_test_labels=int(df.n_test.sum()),
                min_train=int(df.n_train.min()),min_test=int(df.n_test.min()),min_fit=int(df.minfit.min()),
                min_val=int(df.minval.min()),no_overlap_all_folds=True,complete_coverage=True,
                protocol_sha256=hashlib.sha256((ROOT/'RECIPROCAL_PROTOCOL.md').read_bytes()).hexdigest(),
                layout_sha256=hashlib.sha256((OUT/'layout.npz').read_bytes()).hexdigest())
    assert report['protocol_sha256']==(ROOT/'RECIPROCAL_PROTOCOL.sha256').read_text().split()[0]
    (OUT/'layout.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    print(json.dumps(report,indent=2))
if __name__=='__main__':write()
