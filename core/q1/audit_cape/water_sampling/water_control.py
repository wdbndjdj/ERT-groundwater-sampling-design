"""Deferred water-only evaluation for retrospective protocol 07 and its 08 structural check.
Run only after a separate electrical ranking has been frozen. No electrical table is read.
"""
from pathlib import Path
from collections import defaultdict,Counter
from dataclasses import dataclass,asdict
from fractions import Fraction as F
from datetime import timedelta,date
from statistics import median,mean
from math import comb
from argparse import ArgumentParser
import csv,json
from source import P,BOOK,BASE,DECISIONS,START,extract,sha,describe
from orders import N,complete,static,distribution,expected_max,evals,z_integrals,universes,stringify,encode

@dataclass(frozen=True)
class Variant:
    label:str='main'
    lag:int=1
    op:str='median'
    clip:bool=True
    omit0:bool=False
    minimum:int=1
    k:int=2

SCHEMES=(Variant(),Variant('signed',clip=False),Variant('mean',op='mean'),Variant('same',lag=0),
         Variant('omit0',omit0=True),Variant('min3',minimum=3),Variant('one',k=1),Variant('four',k=4))
Z8=('z_plus','z_minus','uniform')
ZEX=('z_plus_exact','z_minus_exact','uniform')
def flat(v):
    if isinstance(v,F):return float(v)
    if isinstance(v,date):return v.isoformat()
    return v
def write(dest,records):
    assert records
    with dest.open('w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,fieldnames=records[0].keys(),lineterminator='\n')
        w.writeheader()
        for row in records:w.writerow({k:flat(v) for k,v in row.items()})
def summarize(v,bydate):
    means={key:mean(r[key] for r in bydate) for key in ('best','utility','regret','hit')}
    assert means['regret']==means['best']-means['utility']
    positive=[r for r in bydate if r['best']>0]
    return dict(variant=v.label,budget=v.k,n_dates=len(bydate),n_positive=len(positive),
              n_nonzero=sum(r['best']!=0 for r in bydate),n_zero=sum(r['best']==0 for r in bydate),
              n_negative=sum(r['best']<0 for r in bydate),n_tied_best=sum(r['n_top']>1 for r in bydate),
              n_multiple_completions=sum(r['n_actions']>1 for r in bydate),
              n_completion_effects=sum(r['n_distinct_utilities']>1 for r in bydate),
              **means,hit_sum=sum(r['hit'] for r in bydate),
              hit_positive=mean(r['hit'] for r in positive) if positive else None,
              positive_regret=mean(r['regret'] for r in positive) if positive else None)
def calendar(rows,v):
    stat=mean if v.op=='mean' else median
    reference=[sum((rows.get((d,j),[]) for d in BASE),[]) for j in range(N)]
    assert all(len(a)>=v.minimum for a in reference)
    r0=tuple(stat(a) for a in reference)
    def profile(d):
        values=tuple(rows.get((d,j),[]) for j in range(N))
        counts=tuple(map(len,values))
        signed=tuple(stat(vals)-a if len(vals)>=v.minimum else None for vals,a in zip(values,r0))
        return counts,signed
    days={};audit=[]
    for t in DECISIONS:
        if v.omit0 and t==START:continue
        target=t+timedelta(days=v.lag)
        before,current=profile(t)
        after,later=profile(target)
        assert (not v.lag)==(t==target)
        eligible=None not in later and None not in current
        audit.append(dict(variant=v.label,date=t,target=target,n_current_min=min(before),n_target_min=min(after),eligible=eligible,
                     n_missing_current=current.count(None),n_missing_target=later.count(None)))
        if not eligible:continue
        y=tuple(max(F(0),x) if v.clip else x for x in later)
        dist=distribution(y,v.k)
        days[t]=dict(target=target,before=before,after=after,current=current,later=later,y=y,
                     best=max(y),n_top=y.count(max(y)),distribution=dist)
    assert days
    return days,r0,audit
def best_fixed(days,k):
    objectives={q:mean(s['distribution'][q] for s in days.values()) for q in universes(k)}
    m=max(objectives.values());sets=tuple(q for q,a in objectives.items() if a==m)
    assert sum(objectives.values(),F(0))/len(objectives)==mean(expected_max(s['y'],k) for s in days.values())
    return sets,objectives
def score_variant(v,depths,labels,rows):
    days,ref,audit=calendar(rows,v)
    options=static(depths,v.k)
    fixed,values=best_fixed(days,v.k)
    options['fixed_oracle']=fixed
    scores=[];targets=[];orders=[];by=defaultdict(list);rankings=[];selected=[]
    for q,val in values.items():
        rankings.append(dict(variant=v.label,budget=v.k,ports=encode(q),depths_m='+'.join(str(float(depths[j])) for j in q),
                 utility=val,regret=mean(s['best'] for s in days.values())-val,optimal=q in fixed))
    for t,s in days.items():
        sets={**options,'persistence':complete(s['current'],v.k)}
        info=dict(variant=v.label,budget=v.k,date=t,day=(t-START).days,target=s['target'],best=s['best'],n_top=s['n_top'])
        for j in range(N):
            targets.append(dict(**info,port=j+1,name=labels[j],depth_m=depths[j],reference=ref[j],
                         n_current=s['before'][j],n_target=s['after'][j],signed_current=s['current'][j],
                         signed_target=s['later'][j],outcome=s['y'][j],is_best=s['y'][j]==s['best']))
        stats={key:evals(s['distribution'],subsets) for key,subsets in sets.items()}
        if v.lag==0:assert stats['persistence']['regret']==0
        for rule,scoreset in stats.items():
            row=dict(**info,rule=rule,**scoreset,port_sets=stringify(sets[rule]))
            by[rule].append(row);scores.append(row)
            if rule=='midpoint' and v.k==2:
                for q in sets[rule]:
                    u=s['distribution'][q];selected.append(dict(**info,ports=encode(q),utility=u,regret=s['best']-u))
        for basis,names in [('rounded',Z8),('exact',ZEX)]:
            ceiling=max(stats[k]['utility'] for k in names)
            winners=[k for k in names if stats[k]['utility']==ceiling]
            assert s['best']>=ceiling
            row=dict(**info,basis=basis,plus=stats[names[0]]['utility'],minus=stats[names[1]]['utility'],
                   uniform=stats['uniform']['utility'],ceiling=ceiling,irreducible=s['best']-ceiling,
                   n_tied_orders=len(winners),best_orders=';'.join(winners))
            for rule in names:
                assert stats[rule]['regret']==row['irreducible']+(ceiling-stats[rule]['utility'])
                assert ceiling-stats[rule]['utility']>=0
            orders.append(row)
    assert mean(r['utility'] for r in by['fixed_oracle'])==max(values.values())
    summary=[dict(rule=k,**summarize(v,group)) for k,group in by.items()]
    support=[]
    for typ in ['rounded','exact']:
        subset=[r for r in orders if r['basis']==typ]
        s=dict(variant=v.label,budget=v.k,basis=typ,n_dates=len(subset),
               n_order_ties=sum(r['n_tied_orders']>1 for r in subset),
               **{k:mean(r[k] for r in subset) for k in ('best','plus','minus','uniform','ceiling','irreducible')})
        assert s['best']==s['ceiling']+s['irreducible']
        support.append(s)
    return dict(coverage=audit,targets=targets,controls=scores,summary=summary,fixed_candidates=rankings,
                structural_dates=orders,structural_summary=support,midpoint_individual=selected)
def raw_coverage(rows,counts,depths,labels):
    out=[]
    for s in range((max(counts)-min(counts)).days+1):
        d=min(counts)+timedelta(days=s)
        for j in range(N):
            samples=rows.get((d,j),[])
            out.append(dict(date=d,port=j+1,name=labels[j],depth_m=depths[j],n_timestamps=counts.get(d,0),
                         n_valid=len(samples),n_missing=counts.get(d,0)-len(samples),
                         reference=d in BASE,decision=d in DECISIONS,following=(d-timedelta(days=1)) in DECISIONS))
    return out
def run(book,dest):
    depth,names,rows,counts=extract(book);info=describe(book);tables=defaultdict(list)
    tables['raw_coverage']=raw_coverage(rows,counts,depth,names)
    tables['vertical']=z_integrals()
    for v in SCHEMES:
        for k,values in score_variant(v,depth,names,rows).items():tables[k]+=values
    dest.mkdir(exist_ok=True,parents=True)
    for name,records in tables.items():write(dest/(name+'.csv'),records)
    summary={'source':info,'input_commits':(P/'BOUND.sha256').read_text().splitlines(),
             'settings':[asdict(x) for x in SCHEMES],
             'implementation':{n:sha(P/n) for n in ('source.py','orders.py','water_control.py')},
             'rows':{n:len(t) for n,t in tables.items()},
             'hashes':{n+'.csv':sha(dest/(n+'.csv')) for n in tables}}
    (dest/'checked.json').write_text(json.dumps(summary,indent=2)+'\n',encoding='utf8')
    print(json.dumps(summary['rows'],indent=2))
if __name__=='__main__':
    x=ArgumentParser(description=__doc__);x.add_argument('--workbook',type=Path,default=BOOK);x.add_argument('--output',type=Path,default=P/'results')
    a=x.parse_args();run(a.workbook,a.output)
