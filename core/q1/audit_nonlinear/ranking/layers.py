"""Synthetic electrical layer-control experiment. See PLAN.md; no observed signals."""
import os
import sys
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[k]='1'
from pathlib import Path
import argparse
from collections import Counter
import csv
import hashlib
from itertools import combinations, product
import json
import math
import platform
from statistics import fmean

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
sys.path.insert(0,str(ROOT/'sampling'))
import rank
from buried import gauss_avg, screens
from smooth_transfer import solve_huber, SmoothComparison
from scipy.linalg import block_diag,solve
import numpy as np
import scipy

XS=(2.,4.5,7.,9.5,12.)
ZS=(8.,12.,16.,20.,24.,28.)
MODELS=('B','K','Z','ZK')
CHECKS=(('B','K'),('B','Z'),('K','ZK'),('Z','ZK'))
POLICIES=(*MODELS,'static_z1','static_z2','uniform')
BUDGET=list(combinations(range(13),2))
POWER=100*math.log(1.25)
TIE=1.e-10
ELECTRIC=('mdae','mae','p90')
PHYSICAL=('hit','peak','utility','gap','gap_ratio')
PLAN='cca22eab7a9a271ad473ac89a1c21ec9ee4cc851dadbe6252a024aa481bc7128'


def check(condition,*where):
    if not condition:
        raise ValueError(where)


def digest(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()


def write(file, rows):
    with file.open('x',encoding='utf8',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    with file.open(encoding='utf8',newline='') as f:
        check(len(list(csv.DictReader(f)))==len(rows),file,'rows')


def snapshot():
    files=['cape/operators/primary.npz','cape/operators/refined.npz',
           'external_na/derived/electrodes.csv','external_na/derived/geometry.csv',
           'external_na/derived/water_channels.csv','sampling/rank.py','baselines/smooth_transfer.py',
           'challenge/common.py','cape/cape_data.py','cape/operator_cape.py','physics/buried.py',
           'physics/spectral.py','../ert_stage2/configs/study.json','../ert_stage2/configs/inversion.json',
           *('../ert_stage2/'+s+'.py' for s in ('dc3d','ertstudy','run_field','wet_controls'))]
    return {s:digest(ROOT/s) for s in files}


def basis(p):
    lo,hi=rank.INTERVAL
    mid=(lo+hi)/2
    A,g=screens(rank.EDGES,np.array([rank.I]),(lo,mid),1.25,.45)
    B,h=screens(rank.EDGES,np.array([rank.I]),(mid,hi),1.25,.45)
    delta=max(abs(A[:,1]+B[:,1]-p.U[:,1]).max(),abs(g[:,0]+h[:,0]-p.G[:,-1]).max())
    check(delta<1e-12 and abs(mid-14.6)<1e-12,'nesting')
    Z=np.c_[A,B[:,1]]
    models={'B':p.U,'K':np.c_[p.U,p.G[:,-1]],'Z':Z,'ZK':np.c_[Z,g,h]}
    return models,{'static_z1':rank.to_mls(p,A[:,1]),'static_z2':rank.to_mls(p,B[:,1]),
                   'uniform':np.zeros(13)},float(delta)


def synthetic(p,refined):
    # Independent quadrature checks volume means including the edge blocks.
    points,weights=np.polynomial.legendre.leggauss(32)
    def avg(edges,c,w):
        midpoint=(edges[:-1]+edges[1:])/2
        nodes=midpoint[:,None]+.5*np.diff(edges)[:,None]*points
        return np.exp(-.5*((nodes-c)/w)**2)@weights/2
    result=[]
    maxdev=0.
    for x,z in product(XS,ZS):
        pars=list(zip(rank.EDGES,(x,5.,z),(2.2,1.1,2.),strict=True))
        terms=[gauss_avg(edge,[centre],width).ravel() for edge,centre,width in pars]
        direct=POWER*np.einsum('i,j,k->ijk',*terms)
        checked=POWER*np.einsum('i,j,k->ijk',*(avg(*q) for q in pars))
        maxdev=max(maxdev,float(np.max(abs(direct-checked))))
        u=np.r_[direct.ravel(),0.]
        truth=rank.to_mls(p,u)
        layers=direct[3:5,2:4].mean(axis=(0,1))
        check(np.array_equal(layers[p.layer],truth) and (np.diff(np.sort(layers))[-1]>1e-8)
              and int(layers.argmax())==ZS.index(z) and truth.max()>0,'peak layer')
        result.append((dict(x=x,z=z),refined@u,layers,truth))
    check(maxdev<1e-11,'quadrature',maxdev)
    return result,maxdev


def rank_pairs(scores):
    scores=np.round(scores,8)
    cutoff=sorted(scores,reverse=True)[1]
    forced=np.flatnonzero(scores>cutoff).tolist()
    tied=np.flatnonzero(scores==cutoff).tolist()
    pairs=sorted(tuple(sorted(forced+list(q))) for q in combinations(tied,2-len(forced)))
    # Independently enumerate every admissible pair: the best two form the
    # lexicographically greatest pair of individual scores, not a sum criterion.
    vals=[tuple(sorted((scores[a],scores[b]),reverse=True)) for a,b in BUDGET]
    top=max(vals)
    check(pairs==[pair for pair,value in zip(BUDGET,vals) if value==top],'pair check')
    return pairs


def utility(p,pairs,truth):
    peak=truth.max()
    got=np.array([max(truth[i],truth[j]) for i,j in pairs])
    hit=np.mean(got==peak)
    gap=np.mean(peak-got)
    check(0<=hit<=1 and 0<=gap<=peak and abs(gap-(peak-got.mean()))<1e-10,'true utility')
    return dict(hit=float(hit),peak=float(peak),utility=float(got.mean()),gap=float(gap),
                gap_ratio=float(gap/peak))


def irls(p,tr,U,y):
    # Full-data verification: centered redundant contact basis vs Helmert in the fit.
    q=p.q[tr]
    check(len(np.unique(q))==96,'full fit geometry')
    E=np.full((len(q),96),-1/96.)
    E[np.arange(len(q))[:,None],q]+=.25
    order=p.order[tr]-p.order[tr].mean(0)
    design=np.column_stack([p.S[tr]@U,order,E])
    prior=block_diag(U.T@p.H@U/64.,3*np.eye(5),1.2*np.eye(96))
    coeff=np.zeros(design.shape[1])
    for iteration in range(400):
        residual=y-design@coeff
        weighted=design.T*(1.5/np.maximum(1.5,np.abs(residual)))
        coeff=solve(weighted@design+prior,weighted@y,assume_a='pos')
        grad=design.T@np.clip(y-design@coeff,-1.5,1.5)-prior@coeff
        if abs(grad).max()<1e-9:
            return U@coeff[:U.shape[1]],iteration+1
    raise ArithmeticError('IRLS check')


def experiment():
    p=rank.setup()  # geometry, channel names and depths only, not make_cases()
    check(np.array_equal(p.layer,(p.z-6)//4) and set(p.layer)==set(range(6)),'port assignment')
    with np.load(ROOT/'cape/operators/refined.npz') as ref:
        check(np.array_equal(ref['xyz'],p.xyz) and np.array_equal(ref['q'],p.q),'operator key order')
        mask=ref['ok']&p.ok
        cases,quad=synthetic(p,ref['S'])
    check(mask.sum()==3138 and len(cases)==30,'support')
    models,controls,nest=basis(p)
    solver=SmoothComparison(p.S,p.H,models['K'],p.q,eligible=mask,order=p.order,n_electrodes=96)
    splits=list(rank.split(p,mask))+[(np.flatnonzero(mask),rank.EMPTY)]
    bank=[]
    for tr,te in splits:
        check(not np.intersect1d(p.q[tr],p.q[te]).size,'held contacts')
        N,M,R=solver._nuisance(tr,te)
        systems={m:(np.c_[p.S[tr]@U,N],block_diag(U.T@p.H@U/64.,R)) for m,U in models.items()}
        bank.append((tr,te,M,systems))
    truths,profiles,folds,scores,verify=[],[],[],[],[]
    maxgrad=0.
    hist=[]
    for meta,y,layer,truth in cases:
        truths.append({**meta,'peak':max(truth),'peak_layer_1based':int(layer.argmax())+1,
                       **{'L'+str(i+1):v for i,v in enumerate(layer)},**dict(zip(p.names,truth))})
        hist.append(truth)
        for name in POLICIES:
            electric={k:'' for k in ELECTRIC}
            if name in MODELS:
                U=models[name]
                records=[]
                for j,(tr,te,M,systems) in enumerate(bank,1):
                    X,R=systems[name]
                    b,diagnostics=solve_huber(X,y[tr],R,solver.p)
                    grad=diagnostics['relative_gradient']
                    maxgrad=max(maxgrad,float(grad))
                    field=U@b[:U.shape[1]]
                    if len(te):
                        pred=p.S[te]@field+M@b[U.shape[1]:]
                        err=np.abs(pred-y[te])
                        records.append(dict(**meta,model=name,fold=j,n_train=len(tr),n_test=len(te),
                            mdae=np.median(err),mae=err.mean(),p90=np.quantile(err,.9),gradient=grad))
                    else:
                        profile=rank.to_mls(p,field)
                        if meta['x']==7.:
                            alt,nit=irls(p,tr,U,y[tr])
                            delta=float(abs(alt-field).max())
                            check(delta<1e-6 and rank_pairs(profile)==rank_pairs(rank.to_mls(p,alt)),
                                  'IRLS',meta,name,delta)
                            verify.append(dict(**meta,model=name,irls_iterations=nit,max_field_delta=delta))
                        profiles.append(dict(**meta,model=name,gradient=grad,
                            physical_coefficients=json.dumps(b[:U.shape[1]].tolist(),separators=(',',':')),
                            **dict(zip(p.names,profile))))
                folds.extend(records)
                check(len(records)==6,'fold count')
                electric={k:fmean(r[k] for r in records) for k in ELECTRIC}
            else:
                profile=controls[name]
            check(np.isfinite(profile).all() and all(np.ptp(profile[p.layer==i])==0 for i in range(6)),
                  'port scores')
            pairs=rank_pairs(profile)
            result=utility(p,pairs,truth)
            scores.append(dict(**meta,policy=name,**electric,**result,n_pairs=len(pairs),
                port_pairs_zero_based=json.dumps(pairs,separators=(',',':'))))
    check(maxgrad<1e-8 and len(folds)==720 and len(profiles)==120 and len(scores)==210
          and len(verify)==24 and all(np.isfinite(r['mdae']) for r in folds),'fit checks')
    fixed=[]
    for a,b in BUDGET:
        stats=[utility(p,[(a,b)],truth) for truth in hist]
        fixed.append(dict(port1=p.names[a],port2=p.names[b],depth1=p.z[a],depth2=p.z[b],
                          **{f:fmean(r[f] for r in stats) for f in PHYSICAL}))
    for metric in ('gap','gap_ratio'):
        best=min(r[metric] for r in fixed)
        for r in fixed:
            r['hindsight_min_'+metric]=int(r[metric]<=best+TIE)
    info=dict(eligible=int(mask.sum()),quadrature_error=quad,nesting_error=nest,max_gradient=maxgrad,
              irls_max_field_delta=max(r['max_field_delta'] for r in verify),port_depths=p.z.tolist(),
              fold_test_counts=[len(te) for _,te in splits[:-1]])
    return dict(truth=truths,profiles=profiles,folds=folds,decisions=scores,fixed_pairs=fixed,irls=verify),info


def summarize(tables):
    rows=tables['decisions']
    summary=[]
    for key,values in [('all',('all',)),('x',XS),('z',ZS)]:
        for value,name in product(values,POLICIES):
            group=[r for r in rows if r['policy']==name and (key=='all' or r[key]==value)]
            summary.append(dict(group=key,value=value,policy=name,n=len(group),
               **{m:('' if group[0][m]=='' else fmean(r[m] for r in group)) for m in (*ELECTRIC,*PHYSICAL)}))
    def sign(v):
        return 'better' if v>TIE else ('worse' if v < -TIE else 'tie')
    minima=[]
    changes=[]
    for x,z in product(XS,ZS):
        sub={r['policy']:r for r in rows if (r['x'],r['z'])==(x,z) and r['policy'] in MODELS}
        def best(key):
            low=min(r[key] for r in sub.values())
            return [m for m in MODELS if sub[m][key]<=low+TIE]
        el,ph=best('mdae'),best('gap_ratio')
        minima.append(dict(x=x,z=z,electrical='|'.join(el),physical='|'.join(ph),
                           disjoint=int(not set(el)&set(ph))))
        for a,b in CHECKS:
            delta=sub[a]['mdae']-sub[b]['mdae']
            gain=sub[a]['gap_ratio']-sub[b]['gap_ratio']
            changes.append(dict(x=x,z=z,source=a,alternative=b,mdae_reduction=delta,gap_ratio_reduction=gain,
                                electrical=sign(delta),physical=sign(gain)))
    cross=[]
    for a,b in CHECKS:
        counts=Counter((r['electrical'],r['physical']) for r in changes if (r['source'],r['alternative'])==(a,b))
        check(sum(counts.values())==30,'case count')
        for u,v in product(('better','tie','worse'),repeat=2):
            cross.append(dict(source=a,alternative=b,electrical=u,physical=v,n=counts[u,v]))
    tables.update(summary=summary,minima=minima,changes=changes,cross=cross)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',default='reproduced',help='fresh child of this module')
    out=(HERE/parser.parse_args().out).resolve()
    check(out.parent==HERE and not out.exists(),'choose a fresh output directory')
    check(digest(HERE/'PLAN.md')==PLAN==(HERE/'PLAN.sha256').read_text().split()[0],'protocol')
    before=snapshot()
    tables,diagnostics=experiment()
    summarize(tables)
    check(before==snapshot(),'input drift')
    out.mkdir()
    for name,rows in tables.items():
        write(out/(name+'.csv'),rows)
    check(len(tables['summary'])==84 and len(tables['minima'])==30,'summary cells')
    results=dict(protocol=PLAN,script=digest(Path(__file__)),python=platform.python_version(),numpy=np.__version__,
           scipy=scipy.__version__,inputs=before,diagnostics=diagnostics,
           n_disjoint=sum(r['disjoint'] for r in tables['minima']),
           rows={k:len(v) for k,v in tables.items()},
           hashes={f.name:digest(f) for f in sorted(out.glob('*.csv'))})
    (out/'checks.json').write_text(json.dumps(results,indent=2,sort_keys=True,allow_nan=False)+'\n',encoding='utf8',newline='\n')
    check(json.loads((out/'checks.json').read_text())==results,'JSON readback')
    print('PASS',results['rows'],diagnostics)
    print('Disjoint model minima',results['n_disjoint'],'of 30')
    for r in tables['summary'][:7]:
        print(r)


if __name__=='__main__':
    main()
