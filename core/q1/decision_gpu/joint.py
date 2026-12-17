"""Supplementary paired wins; lottery and fractional-boundary policy kept separate."""
from __future__ import annotations
import argparse
from collections import defaultdict
import csv
import hashlib
from itertools import combinations,product
import json
import math
from pathlib import Path

import replay as base
from replay import HERE, FIELD, DIRECTIONS, NAMES, ensure, probe, np, sha, save
from four import lift

JOINT=['p_'+x+y for x,y in product('WTL',repeat=2)]
STATS=['p_win_both','p_tie_best','p_lose_any','p_undefined','p_I','p_mid','p_P',
       'expected_MAE','MAE_mid','MAE_B',*JOINT]
METHODS=('uniform_exact','uniform_recorded','separation_key','separation_lottery')


def read(path):
    with path.open(encoding='utf8',newline='') as f:
        return list(csv.DictReader(f))


def action(numerator,denominator,bound):
    """Exact signed difference of probe MAEs; bound is four times the tolerance."""
    value=4*numerator
    lim=denominator*bound
    return 0 if value>lim else 2 if value< -lim else 1


def histogram(actions):
    counts=[0,0,0]
    for k in actions:counts[k]+=1
    return tuple(counts)


def choose(j,rank,raw,pr,delta,b,four):
    q,bound,_=lift(delta)
    n=len(q)
    score=np.round(raw,12)
    order=np.lexsort((pr,-score))
    ensure(np.array_equal(order,rank),'canonical keys')
    kth=score[order[b-1]]
    above=np.flatnonzero(score>kth)
    tied=np.flatnonzero(score==kth)
    r=b-len(above)
    m=len(tied)
    ensure(0<r<=m,'rank group')
    all_choices=math.comb(m,r)
    a=sum(q[k] for k in above)
    lex=action(sum(q[k] for k in order[:b]),b,bound)
    lottery=histogram(action(a+sum(q[k] for k in selected),b,bound)
                      for selected in combinations(tied,r))
    ensure(sum(lottery)==all_choices and lottery[lex]>0,'lottery coverage')
    # Each tied observation has weight r/m. This is not a b-probe strategy.
    aux=action(m*a+r*sum(q[k] for k in tied),m*b,bound)
    if b==1:
        uniform=histogram(action(v,1,bound) for v in q)
        sampled=uniform
    else:
        ensure(b==4 and int(four['nprobe'])==n,'uniform-four support')
        uniform=tuple(int(four['count_'+k]) for k in NAMES)
        sampled=base.monte_carlo(j,delta)
    ensure(sum(uniform)==math.comb(n,b),'subset count')
    data=dict(uniform_exact=uniform,uniform_recorded=sampled,separation_key=histogram([lex]),
              separation_lottery=lottery)
    info=dict(n_strictly_above=len(above),cluster_size=m,slots=r,
              possible_completions=all_choices,cluster_spans_cutoff=int(m>r),
              auxiliary_probes=len(above)+m,
              canonical_action=NAMES[lex],lottery_distinct_actions=sum(u>0 for u in lottery),
              fractional_action=NAMES[aux])
    return data,histogram([aux]),info


def decisions(four_dir):
    # Read only the discrete count metadata from the previous uniform-four audit.
    projected=('survey','direction','nprobe','count_I','count_mid','count_P')
    columns=[{k:r[k] for k in projected} for r in read(four_dir/'comparisons.csv')]
    exact={(v['survey'],v['direction']):v for v in columns}
    ensure(len(exact)==132,'four-probe record count')
    p=probe.load()
    d,_,_,_,_,good=probe.design(p,'primary',1.25)
    jobs=[]
    ties=[]
    for t in p.targets:
        tr,groups=base.subsets(p,t,good)
        merged=np.unique(np.concatenate(groups))
        ensure(not np.intersect1d(p.q[tr],p.q[merged]).size,'training overlap')
        v=probe.templates(d,tr,merged,t.y[tr],without=False)
        for j,pr in enumerate(groups):
            ts=groups[j^1]
            ensure(not np.intersect1d(p.q[ts],p.q[pr]).size,'test overlap')
            ix=np.searchsorted(merged,pr)
            delta=abs(t.y[pr]-v[2,ix])-abs(t.y[pr]-v[1,ix])
            rank,raw=probe.rank_geometry(d,pr)
            meta=dict(**t.meta,direction=DIRECTIONS[j],design='cross' if j<2 else 'single',
                      nprobe=len(pr),ntest=len(ts))
            for b in (1,4):
                key=t.meta['survey'],DIRECTIONS[j]
                actions,fractional,info=choose(j,rank,raw,pr,delta,b,exact[key])
                ties.append(dict(**meta,cutoff=b,**info))
                jobs.append((meta,b,actions,fractional,info['auxiliary_probes'],v[:,np.searchsorted(merged,ts)],ts))
    return jobs,ties,{t.meta['survey']:t.y for t in p.targets}


def result(counts,losses):
    """Average indicators of paired outcomes, never the indicator of an averaged risk."""
    n=sum(counts)
    ensure(n>0 and min(counts)>=0,'unavailable selector')
    total={k:0 for k in JOINT}
    missing=0
    def symbol(value,reference):
        return 'W' if value<reference else 'L' if value>reference else 'T'
    for k,c in zip(NAMES,counts,strict=True):
        if not all(math.isfinite(losses[label]) for label in (k,'mid','B')):
            missing+=c
            continue
        total['p_'+symbol(losses[k],losses['mid'])+symbol(losses[k],losses['B'])]+=c
    ensure(sum(total.values())+missing==n,'paired partition')
    wins=total['p_WW']
    tie=total['p_WT']+total['p_TW']+total['p_TT']
    lost=sum(v for k,v in total.items() if 'L' in k)
    ensure(wins+tie+lost+missing==n,'strict outcomes')
    risk=math.fsum(losses[k]*(c/n) for k,c in zip(NAMES,counts,strict=True)) if not missing else None
    return dict(realisations=n,n_win_both=wins,n_tie_best=tie,n_lose_any=lost,n_undefined=missing,
        p_win_both=wins/n,p_tie_best=tie/n,p_lose_any=lost/n,p_undefined=missing/n,
        **{'p_'+k:c/n for k,c in zip(NAMES,counts,strict=True)},expected_MAE=risk,
        MAE_mid=losses['mid'],MAE_B=losses['B'],**{k:v/n for k,v in total.items()})


def score(jobs,lookup):
    ref={(r['survey'],r['direction'],int(r['budget']),r['rule']):r for r in read(FIELD/'scores.csv')
         if r['variant']=='primary' and r['budget'] in ('1','4')}
    ensure(len(ref)==528 and len(jobs)==264,'analysis grid')
    records=[]
    aux=[]
    gaps=[]
    error=0.
    for meta,b,strategies,frac,number,(B,I,P),ts in jobs:
        key=meta['survey'],meta['direction'],b
        y=lookup[key[0]][ts]
        losses={label:float(np.mean(abs(x-y))) for label,x in
                (('B',B),('I',I),('P',P),('mid',.5*(I+P)))}
        ensure(all(math.isfinite(v) for v in losses.values()),'undefined endpoint',key)
        gaps.extend(abs(losses[k]-losses[t]) for k in NAMES for t in ('mid','B') if losses[k]!=losses[t])
        for method in METHODS:
            counts=strategies[method]
            stats=result(counts,losses)
            if method in ('uniform_recorded','separation_key'):
                row=ref[(*key,'uniform' if method=='uniform_recorded' else 'separation')]
                ensure(sum(counts)==int(row['samples']),'recorded subset count')
                error=max(error,abs(stats['expected_MAE']-float(row['MAE_rule'])),
                          *[abs(stats['p_'+k]-float(row['select_'+k])) for k in NAMES],
                          *[abs(losses[k]-float(row['MAE_'+k])) for k in (*NAMES,'B')])
            records.append(dict(**meta,budget=b,policy=method,observed_probes=b,**stats))
        aux.append(dict(**meta,cutoff=b,policy='fractional_cluster_auxiliary',
                        observed_probes=number,**result(frac,losses)))
    ensure(error<1.e-10,'archived scores',error)
    return records,aux,dict(max_abs_archived_value_error=error,smallest_nonzero_comparison_gap=min(gaps),
                            nonzero_gaps_at_most_1e_10=sum(0<g<=1.e-10 for g in gaps))


def group(data,fields,first):
    pool=defaultdict(list)
    for r in data:
        pool[tuple(r[k] for k in fields)].append(r)
    result=[]
    for key,rr in pool.items():
        row=dict(zip(fields,key))
        row['n_units']=len(rr)
        for k in STATS:
            valid=[r[k] for r in rr if r[k] is not None]
            row[k]=math.fsum(valid)/len(rr) if len(valid)==len(rr) else None
        row['mean_observed_probes']=math.fsum(r['observed_probes' if first else 'mean_observed_probes'] for r in rr)/len(rr)
        row['min_observed_probes']=min(r['observed_probes' if first else 'min_observed_probes'] for r in rr)
        row['max_observed_probes']=max(r['observed_probes' if first else 'max_observed_probes'] for r in rr)
        result.append(row)
    return result


def summaries(records,auxiliary):
    index=['design','cutoff' if auxiliary else 'budget','policy','phase']
    retained=[r for r in records if not r['flag']]
    date=group(retained,[*index,'day'],True)
    phase=group(date,index,False)
    ensure(len(phase)==(16 if auxiliary else 64),'summary size')
    return date,phase


def main(four_dir,out):
    ensure(out.is_relative_to(HERE) and out!=HERE and out!=four_dir,'new local output folder required')
    before=base.source_manifest()
    local={'joint.py':sha(HERE/'joint.py'),'JOINT_SCOPE.md':sha(HERE/'JOINT_SCOPE.md'),
           'four_input.csv':sha(four_dir/'comparisons.csv')}
    jobs,ties,lookup=decisions(four_dir)
    tasks,aux,check=score(jobs,lookup)
    dates,phases=summaries(tasks,False)
    adates,aphases=summaries(aux,True)
    groups=[r for r in ties if r['cluster_spans_cutoff']]
    check.update(n_contrasts=33,n_tasks=132,task_budget_pairs=len(ties),
        spanning_clusters=len(groups),spanning_clusters_unflagged=sum(not r['flag'] for r in groups),
        different_lottery_actions=sum(r['lottery_distinct_actions']>1 for r in groups),
        fractional_differs_from_key=sum(r['canonical_action']!=r['fractional_action'] for r in groups),
        undefined_rows=sum(r['n_undefined']>0 for r in [*tasks,*aux]),
        undefined_conditional_note='Conditional win rates for never selected actions were not computed.',
        sample_minus_exact_max_abs_task=max(abs(x['p_win_both']-y['p_win_both'])
           for x,y in zip(tasks[0::4],tasks[1::4],strict=True) if x['budget']==4))
    for budget in (1,4):
        for data,tag in ((tasks,'comparisons'),(phases,'phases')):
            key=lambda r:(r.get('survey'),r.get('direction'),r['design'],r['phase'])
            pairs={(key(r),r['policy']):r for r in data if r['budget']==budget}
            check[f'uniform_{budget}_max_abs_{tag}_win_error']=max(abs(val['p_win_both']-pairs[k,'uniform_recorded']['p_win_both'])
                for (k,method),val in pairs.items() if method=='uniform_exact')
    ensure(before==base.source_manifest() and sha(four_dir/'comparisons.csv')==local['four_input.csv'],'source changed')
    out.mkdir(exist_ok=True,parents=True)
    files={'tasks':tasks,'dates':dates,'phases':phases,'rank_clusters':ties,
           'auxiliary_tasks':aux,'auxiliary_dates':adates,'auxiliary_phases':aphases}
    for name,data in files.items():
        save(out/(name+'.csv'),data)
    check['inputs_sha256']={**before,**local}
    check['outputs_sha256']={k+'.csv':sha(out/(k+'.csv')) for k in files}
    (out/'checks.json').write_text(json.dumps(check,indent=2,allow_nan=False)+'\n',encoding='utf8',newline='\n')
    ensure(json.loads((out/'checks.json').read_text(encoding='utf8'))==check,'follow-up readback')
    print('PASS joint outcomes:',len(tasks),'matched-budget rows;',len(aux),'auxiliary rows')
    for k,v in check.items():
        if not k.endswith('sha256'):print(k,v)
    for r in phases:
        if r['policy']=='uniform_exact':
            print(r['design'],r['phase'],r['budget'],round(r['p_win_both'],7),round(r['p_tie_best'],7))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--four-dir',type=Path,default=Path('results'))
    parser.add_argument('--out',type=Path,default=Path('joint'))
    args=parser.parse_args()
    main((HERE/args.four_dir).resolve(),(HERE/args.out).resolve())

