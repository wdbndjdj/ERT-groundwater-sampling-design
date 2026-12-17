"""Outcome-free diagnostics on the Maryland acquisition template and fixed mesh.

This file never reads a response, response mask, inferred parameter or prediction.
Four nuisance/metric scenarios use the same fixed centre, widths and old grid.
"""
import os,sys
for _k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[_k]='1'
sys.dont_write_bytecode=True
import csv, json
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from contrast import Quotient

HERE=Path(__file__).resolve().parent
ROOT=Path(os.getenv('ERT_STUDY_ROOT',str(HERE.parents[1]/'ert_stage2'))).resolve()
sys.path.insert(0,str(ROOT))
from ertstudy import loadrows, linear, CFG, halfspace_resistance
from specificity import CENTRE, ALT, shapes

SCENARIOS=('broad','electrode','patchy','dipole_cov')
GROUPS=('all','same_depth','far_same_depth')


def write(path,recs):
    with path.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(recs[0]),lineterminator='\n')
        w.writeheader();w.writerows(recs)


def masks(xyz=ALT,centre=CENTRE):
    same=xyz[:,2]==centre[2]
    return dict(zip(GROUPS,(np.ones(len(xyz),bool),same,
                   same&(np.linalg.norm(xyz[:,:2]-centre[:2],axis=1)>=3.))))


def design():
    el=loadrows('data/derived/electrodes.csv')
    xy=np.array([[float(t['x_m']),float(t['y_m'])] for t in el])
    assert [int(t['electrode_id']) for t in el]==list(range(1,1+len(el)))
    raw=[t for t in loadrows('split_audit/pair_folds.csv') if t['pair_class']=='simple']
    keys=np.array([t['pair_key'] for t in raw])
    abmn=np.array([[int(x) for x in key.replace('|','-').split('-')] for key in keys])
    idx={k:[] for k in keys}
    for row in loadrows('split_audit/rows.csv'):
        if row['pair_key'] in idx:idx[row['pair_key']].append(int(row['row_id']))
    rid=np.array([sorted(idx[k]) for k in keys])
    assert rid.shape==(2347,2)
    p=SimpleNamespace(xy=xy,abmn=abmn-1)
    l=linear(p)
    g=halfspace_resistance(xy,p.abmn)
    a,b,m,n=xy[p.abmn.T]
    cancel=np.abs(g)*2*np.pi/sum(1/np.linalg.norm(x-y,axis=1) for x,y in ((a,m),(a,n),(b,m),(b,n)))
    valid=l.ok&(cancel>=CFG['masks']['min_geometric_cancellation_ratio'])
    return dict(keys=keys,abmn=abmn,row_number=rid,strict_fold=np.array([int(t['strict_fold']) for t in raw]),
                S=l.S,ok=valid,source=shapes(CENTRE)[:,0],alternatives=shapes(ALT),xyz=ALT,centre=CENTRE)


def support(obj,idx):
    S=obj['S'][idx]
    abmn=obj['abmn'][idx]
    n=len(idx)
    rows=obj['row_number'][idx]
    x,z=(rows[:,0]-1285.)/1285.,(rows[:,1]-3872.)/1302.
    shall=S[:,:256:4]
    base=np.column_stack((np.ones(n),shall.sum(axis=1),x,z,x*x,z*z,x*z))
    ids,cols=np.unique(abmn.ravel(),return_inverse=True)
    E=np.zeros((n,len(ids)))
    E[np.arange(n)[:,None],cols.reshape(n,4)]=.25
    _,di=np.unique(abmn.reshape(-1,2),axis=0,return_inverse=True)
    D=np.zeros((n,di.max()+1))
    D[np.arange(n)[:,None],di.reshape(n,2)]=1.
    return dict(base=base,E=E,D=D,ids=ids,shall=shall,abmn=abmn,
                d=S@obj['source'],A=S@obj['alternatives'])


def metric(s,case):
    N=s['base']
    if case!='broad':N=np.column_stack((N,s['E']))
    if case=='patchy':
        # Replace the single shallow sheet with 64 independent shallow cells.
        N=np.column_stack((np.delete(N,1,axis=1),s['shall']))
    C=None
    if case=='dipole_cov':C=np.eye(len(N))+.5*(s['D']@s['D'].T)
    if case=='electrode_cov':C=np.eye(len(N))+4.*(s['E']@s['E'].T)
    if case not in (*SCENARIOS,'electrode_cov'):raise ValueError(case)
    return Quotient(N,C)


def vectors(s,metric):
    a=metric.profile(s['d'])
    b=metric.profile(s['A'])
    norm=np.linalg.norm(a)
    other=np.linalg.norm(b,axis=0)
    if norm<1.e-10 or np.min(other)<1.e-10:raise ValueError('Vanishing projected direction')
    u=a/norm;v=b/other
    corr=np.clip(u@v,-1.,1.)
    frac=np.linalg.norm(u[:,None]-v*corr,axis=0)
    angle=np.degrees(np.arctan2(frac,abs(corr)))
    return dict(u=u,v=v,norm=norm,other=other,corr=corr,frac=frac,angle=angle,
                energy=(norm*frac)**2,raw_norm=np.linalg.norm(metric.white(s['d'])))


def main():
    obj=design()
    out=HERE/'template';out.mkdir(exist_ok=True)
    groups=masks()
    rows=[];summary=[];checks=[]
    # Ignore measured voltage, current, sign and acquisition times for every row.
    for k in range(1,6):
        idx=np.flatnonzero(obj['ok']&(obj['strict_fold']==k))
        s=support(obj,idx)
        for case in SCENARIOS:
            M=metric(s,case)
            r=vectors(s,M)
            if case=='electrode':
                check=vectors(s,metric(s,'electrode_cov'))
                err=np.max(abs(check['energy']-r['energy']))
                assert err<1.e-9
                checks.append(float(err))
            meta=dict(fold=k,case=case,n=len(idx),nuisance_rank=M.rank,
                raw_rms=r['raw_norm']/np.sqrt(len(idx)),retained_rms=r['norm']/np.sqrt(len(idx)),
                retained_fraction=r['norm']/r['raw_norm'])
            for j,(x,y,z) in enumerate(ALT):
                rows.append(dict(**meta,index=j,x=x,y=y,z=z,signed_cos=r['corr'][j],angle_deg=r['angle'][j],
                    energy=r['energy'][j],relative_energy=r['frac'][j]**2,
                    distinguishable_rms=np.sqrt(r['energy'][j]/len(idx)),other_rms=r['other'][j]/np.sqrt(len(idx))))
            for name,g in groups.items():
                j=np.flatnonzero(g)[np.argmin(r['angle'][g])]
                summary.append(dict(**meta,group=name,count=int(g.sum()),
                    min_deg=r['angle'][j],median_deg=np.median(r['angle'][g]),index=j,
                    x=ALT[j,0],y=ALT[j,1],z=ALT[j,2],signed_cos=r['corr'][j],
                    min_relative_energy=r['frac'][j]**2,min_rms=np.sqrt(r['energy'][j]/len(idx))))
    write(out/'contrasts.csv',rows)
    write(out/'groups.csv',summary)
    audit=dict(n_geometry=int(sum(obj['ok'])),n_folds=5,old_grid_size=len(ALT),n_rows=len(rows),
               max_abs_energy_change_profiled_covariance=max(checks))
    (out/'audit.json').write_text(json.dumps(audit,indent=2)+'\n',encoding='utf8')
    print(audit)
    for case in SCENARIOS:
        print(case)
        for name in GROUPS:
            g=[r for r in summary if r['case']==case and r['group']==name]
            print(name,'min angles',[round(t['min_deg'],3) for t in g],
                  'retained RMS',[round(t['retained_rms'],5) for t in g],
                  'min RMS',[round(t['min_rms'],5) for t in g])

if __name__=='__main__':main()
