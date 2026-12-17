"""Check the existing Cape uniform-four baseline only. No probe or budget tuning."""
from __future__ import annotations
import argparse
import collections
import csv
import functools
import hashlib
import json
import math
import os
from pathlib import Path
import sys
import time

for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key]='1'
sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
FIELD=ROOT/'decision'/'field'
sys.path.insert(0,str(ROOT/'decision'))
import numpy as np
import probe
from four import ensure, cpu_counts, GPU, lift, selftest, guard

NAMES=('I','mid','P')
DIRECTIONS=('shallow_to_deep','deep_to_shallow','west_to_east','east_to_west')
SOURCES=['protocols/05_probe.md','decision/probe.py','cape/cape_data.py','cape/operator_cape.py',
         'cape/transfer.py','challenge/common.py','physics/buried.py','physics/spectral.py',
         'cape/operators/primary.npz']
SOURCES += ['external_na/derived/'+f+'.csv' for f in ('resistance','surveys','geometry','electrodes')]
SOURCES += ['decision/field/'+f+'.csv' for f in ('splits','scores','dates','phases')]
SOURCES += ['decision_gpu/'+f for f in ('SCOPE.md','replay.py','four.py','enumerate4.cl')]
METRICS=[f'{a}_{b}' for a in ('exact','mc','error') for b in (*NAMES,'MAE')]+['MAE_I','MAE_mid','MAE_P']


def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()


def id_hash(v):
    return hashlib.sha256(np.ascontiguousarray(v,dtype='<i8').tobytes()).hexdigest()


def rows(name):
    with (FIELD/(name+'.csv')).open(newline='',encoding='utf8') as f:
        return [r for r in csv.DictReader(f) if r['variant']=='primary'
                and (name=='splits' or (r['budget']=='4' and r['rule']=='uniform'))]


def save(path,records):
    with path.open('w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,fieldnames=list(records[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(records)
    with path.open(encoding='utf8',newline='') as f:
        ensure(len(list(csv.DictReader(f)))==len(records),'readback',path)


def source_manifest():
    return {name:sha(ROOT/name) for name in SOURCES}


def make_draws(j,n):
    rng=np.random.Generator(np.random.PCG64(764918+j))
    idx=np.stack([rng.permutation(n)[:4] for _ in range(1024)])
    ensure((np.diff(np.sort(idx,axis=1),axis=1)>0).all(),'repeated probe')
    return idx


@functools.lru_cache(None)
def draws(j,n):
    idx=make_draws(j,n)
    ensure(np.array_equal(idx,make_draws(j,n)) and np.array_equal(idx,probe.random_order(j,n)[:,:4]),
           'draw replay mismatch',j,n)
    idx.setflags(write=False)
    return idx


def monte_carlo(j,d):
    idx=draws(j,len(d))
    means=d[idx].mean(axis=1)
    observed=np.where(means>1.e-10,1,np.where(means< -1.e-10,-1,0))
    q,bound,_=lift(d)
    totals=[sum(q[k] for k in a) for a in idx]
    exact=[1 if s>bound else -1 if s< -bound else 0 for s in totals]
    ensure(np.array_equal(observed,exact),'sampled signs differ from exact arithmetic')
    return tuple(int(np.sum(observed==v)) for v in (1,0,-1))


def subsets(p,t,good):
    # Independent reconstruction of the directional masks, checked against
    # saved index hashes before using any response on a held-out electrode.
    used=t.fixed & good
    h=p.wq
    z=p.xyz[p.q,2]
    train=np.flatnonzero(used & np.all(h>=2,axis=1))
    cross=(h.min(axis=1)==0)&(h.max(axis=1)==1)
    a=np.flatnonzero(used&cross&(z.max(axis=1)<=18))
    b=np.flatnonzero(used&cross&(z.min(axis=1)>=19))
    c=np.flatnonzero(used&(h.max(axis=1)==0))
    d=np.flatnonzero(used&(h.min(axis=1)==1)&(h.max(axis=1)==1))
    return train,(a,b,c,d)


def choices(gpu):
    p=probe.load()
    d,_,_,_,_,good=probe.design(p,'primary',1.25)
    ensure(len(p.targets)==33 and tuple(probe.DIRS)==DIRECTIONS,'task definition')
    splits={(r['survey'],r['direction']):r for r in rows('splits')}
    ensure(len(splits)==132,'split count')
    queue=[]
    draw_sets={}
    exact_near=0
    gpu_near=0
    for ix,t in enumerate(p.targets):
        tr,groups=subsets(p,t,good)
        combined=np.unique(np.concatenate(groups))
        ensure(not np.intersect1d(p.q[tr],p.q[combined]).size,'template overlap')
        # Deterministic replay of the three original training-only templates;
        # no probe/test labels are passed to the training fit.
        v=probe.templates(d,tr,combined,t.y[tr],without=False)
        ensure(v.shape==(3,len(combined)) and np.isfinite(v).all(),'prediction bank')
        for j,pr in enumerate(groups):
            ts=groups[j^1]
            ensure(not np.intersect1d(p.q[pr],p.q[ts]).size,'probe/test overlap')
            key=(t.meta['survey'],DIRECTIONS[j])
            split=splits[key]
            for col,index in (('tr',tr),('probe',pr),('test',ts)):
                ensure(id_hash(index)==split[col+'_hash'] and len(index)==int(split['n'+col]),key,col)
            prob=np.searchsorted(combined,pr)
            test=np.searchsorted(combined,ts)
            ensure(np.array_equal(combined[prob],pr) and np.array_equal(combined[test],ts),'key lookup')
            y=t.y[pr]
            diff=np.ascontiguousarray(abs(y-v[2,prob])-abs(y-v[1,prob]),dtype=np.float64)
            n=len(pr)
            exact,near=cpu_counts(diff)
            exact_near+=near
            ensure(not near,'exact four-sums in FP64 boundary envelope; investigate order',key,near)
            if gpu is not None:
                fast,unstable=gpu.counts(diff)
                gpu_near+=unstable
                ensure(fast==exact,'CPU/GPU mismatch',key,fast,exact)
            sampled=monte_carlo(j,diff)
            draw_sets[f'{DIRECTIONS[j]}:{n}']=id_hash(draws(j,n))
            ensure(sum(exact)==math.comb(n,4) and sum(sampled)==1024 and min(exact)>=0,'count invariant')
            record=dict(**t.meta,direction=DIRECTIONS[j],design='cross' if j<2 else 'single',
                        nprobe=n,ntest=len(ts),subsets=math.comb(n,4))
            for k,a,b in zip(NAMES,exact,sampled,strict=True):
                record['count_'+k]=a
                record['draws_'+k]=b
                record['exact_'+k]=a/record['subsets']
                record['mc_'+k]=b/1024
                record['error_'+k]=b/1024-a/record['subsets']
            queue.append((record,v[:,test],ts))
        if ix%8==0:
            print('Counted',ix+1,'of',len(p.targets),'contrasts',flush=True)
    digest=hashlib.sha256(json.dumps([a for a,_,_ in queue],sort_keys=True).encode('utf8')).hexdigest()
    audit=dict(decision_sha256=digest,draw_index_sha256=draw_sets,
               exact_boundary_band_subsets=exact_near,
               gpu_boundary_band_subsets=gpu_near if gpu is not None else None,
               all_draw_signs_integer_checked=1024*len(queue))
    return queue,{t.meta['survey']:t.y for t in p.targets},audit


def evaluate(queue,measurements):
    # Only now access the archived choices, test errors and held outcomes.
    source={(r['survey'],r['direction']):r for r in rows('scores')}
    ensure(len(source)==len(queue)==132,'reference scores')
    maxtest=0.
    maxrisk=0.
    items=[]
    for r,(background,inj,pump),test in queue:
        key=r['survey'],r['direction']
        ref=source[key]
        ensure(all(str(r[k])==ref[k] for k in ('survey','day','phase','flag','direction','design','nprobe','ntest')),
               key,'score labels')
        ensure(ref['samples']=='1024' and ref['quota']=='4','MC size')
        target=measurements[r['survey']][test]
        current={'I':inj,'mid':(inj+pump)*.5,'P':pump,'B':background}
        for k,x in current.items():
            value=float(np.mean(abs(target-x)))
            maxtest=max(maxtest,abs(value-float(ref['MAE_'+k])))
            if k in NAMES:
                r['MAE_'+k]=value
                ensure(r['mc_'+k]==float(ref['select_'+k]),'stored choices',key,k)
        for which in ('exact','mc'):
            r[which+'_MAE']=math.fsum(r[which+'_'+k]*r['MAE_'+k] for k in NAMES)
        r['error_MAE']=r['mc_MAE']-r['exact_MAE']
        maxrisk=max(maxrisk,abs(r['mc_MAE']-float(ref['MAE_rule'])))
        items.append(r)
    ensure(maxtest<1.e-10 and maxrisk<1.e-10,'MAE reproduction',maxtest,maxrisk)
    return items,dict(max_abs_endpoint_MAE_difference=maxtest,max_abs_uniform4_MAE_difference=maxrisk)


def aggregate(records,keys,source_name):
    groups=collections.defaultdict(list)
    for r in records:
        groups[tuple(r[k] for k in keys)].append(r)
    reference={tuple(r[k] for k in keys):r for r in rows(source_name)}
    ensure(len(groups)==len(reference),'aggregation support',source_name)
    output=[]
    peak=0.
    for key,rr in groups.items():
        ref=reference[tuple(map(str,key))]
        ensure(len(rr)==int(ref['n_units']),'units',key)
        result=dict(zip(keys,key))
        result.update(n_units=len(rr))
        for k in METRICS:
            result[k]=math.fsum(v[k] for v in rr)/len(rr)
        for k,name in [('mc_MAE','MAE_rule')]+[('mc_'+label,'select_'+label) for label in NAMES]:
            peak=max(peak,abs(result[k]-float(ref[name])))
        output.append(result)
    ensure(peak<1.e-10,'aggregation',source_name,peak)
    return output,peak


def errors(records):
    result={'rows':len(records)}
    for k in (*NAMES,'MAE'):
        vals=np.asarray([r['error_'+k] for r in records])
        i=int(np.argmax(abs(vals)))
        result[k]=dict(mean=float(vals.mean()),mean_abs=float(abs(vals).mean()),
            rms=float(np.sqrt(np.mean(vals**2))),max_abs=float(abs(vals[i])),signed_at_max=float(vals[i]),
            at={f:records[i][f] for f in ('survey','direction','design','phase','day','flag') if f in records[i]})
    return result


def main(backend,out):
    start=time.perf_counter()
    before=source_manifest()
    ensure(out.is_relative_to(HERE) and out!=HERE,'output must be a subdirectory of decision_gpu')
    gpu=None
    fallback=None
    if backend!='cpu':
        try:
            gpu=GPU()
        except Exception as exc:
            if backend=='gpu':
                raise
            fallback=f'{type(exc).__name__}: {exc}'
    tests=selftest(gpu)
    print('Synthetic reference cases:',tests,'backend:',gpu.meta if gpu else 'CPU',flush=True)
    queue,measurements,info=choices(gpu)
    result,check=evaluate(queue,measurements)
    core=[r for r in result if not r['flag']]
    ensure(len(core)==124,'flagged surveys')
    dates,date_err=aggregate(core,('design','phase','day'),'dates')
    phases,phase_err=aggregate(dates,('design','phase'),'phases')
    ensure(before==source_manifest(),'upstream input changed during execution')
    report=dict(scope='primary, uniform without replacement, four probes only',
        sources_sha256=before,backend='CPU + OpenCL' if gpu else 'CPU',fallback=fallback,
        numpy=np.__version__,python=sys.version.split()[0],synthetic_cases=tests,
        GPU=gpu.summary() if gpu else None,**info,**check,
        subsets=sum(r['subsets'] for r in result),unflagged_subsets=sum(r['subsets'] for r in core),
        midpoint_subsets=sum(r['count_mid'] for r in result),
        max_abs_archived_date_value_difference=date_err,max_abs_archived_phase_value_difference=phase_err,
        monte_carlo_minus_exact={'all':errors(result),'unflagged':errors(core),
                                 'dates':errors(dates),'phases':errors(phases)})
    out.mkdir(exist_ok=True,parents=True)
    files={'comparisons':result,'dates':dates,'phases':phases}
    for name,data in files.items():
        save(out/(name+'.csv'),data)
    report['outputs_sha256']={k+'.csv':sha(out/(k+'.csv')) for k in files}
    report['total_seconds']=time.perf_counter()-start
    (out/'checks.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n',encoding='utf8',newline='\n')
    ensure(json.loads((out/'checks.json').read_text(encoding='utf8'))==report,'report readback')
    print('PASS',len(result),'tasks,',report['subsets'],'distinct-within-task subsets')
    for r in phases:
        print(r['design'],r['phase'], 'MC/exact/error',*[f"{r[k]:.8f}" for k in ('mc_MAE','exact_MAE','error_MAE')])
    print('Max probability error',max(report['monte_carlo_minus_exact']['all'][k]['max_abs'] for k in NAMES))
    print('Max MAE errors overall/phase',*[report['monte_carlo_minus_exact'][k]['MAE']['max_abs'] for k in ('all','phases')])
    print('GPU:',report['GPU'],'seconds',report['total_seconds'])


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--backend',choices=('auto','cpu','gpu'),default='auto')
    parser.add_argument('--out',type=Path,default=Path('results'),help='subdirectory of decision_gpu/')
    args=parser.parse_args()
    main(args.backend,(HERE/args.out).resolve())

