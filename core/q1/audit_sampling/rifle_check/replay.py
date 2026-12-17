"""Independent water-only Rifle replay, Python 3.10+ standard library.
Usage: python replay.py --input /path/to/rifle.tab --out /path/to/NEW_DIRECTORY
No non-bromide measurement, private contact, or visit-level value is exported.
"""
from __future__ import annotations

import argparse
import csv
from collections import Counter, defaultdict
from datetime import date, time
from decimal import Decimal, InvalidOperation
from fractions import Fraction as Q
import hashlib
from itertools import product
import json
from pathlib import Path
from statistics import median

HASH = 'ca845843cc2e30001eddfc3141aa9dc5ee330ca56ab4ff4fb2d8427f61537aa2'
BASE = date(2010,8,6)
START, END = date(2010,8,10), date(2010,11,19)
NAMED = ('CD-06','CD-15')
PORTS = ('4.04','4.95','5.87')
FIELDS = ('Sample label','Date/Time','Depth log [m]','Br- [mmol/l]')
# State j means port j was omitted. 0=shallow, 1=middle, 2=deep.
FIXED = {'upper':2,'outer':1,'lower':0}
UNIFORM = (Q(1,3),)*3
METHODS = (*FIXED,'uniform','full_previous','own_two','frozen_first')
CASES = ('primary','adjacent_recorded','both_times_eligible','one_calendar_day','signed_score')


def require(condition, context):
    if not condition:
        raise ValueError(context)


def classify(s):
    if not s.strip():
        return 'blank',None
    try:
        d = Decimal(s.strip())
    except InvalidOperation:
        return ('censored' if s.lstrip().startswith(('<','>','≤','≥')) else 'invalid'),None
    if not d.is_finite():
        return 'nonfinite',None
    return ('zero' if not d else 'numeric'),Q(d)


def clock(t):
    # Treat 00:00 as unspecified rather than asserting observed simultaneity.
    try:
        value=time.fromisoformat(t)
    except ValueError:
        return None
    return (value.hour*60+value.minute+Q(value.second,60)) or None


def load(path):
    raw=path.read_bytes()
    require(hashlib.sha256(raw).hexdigest()==HASH, 'unexpected source version')
    head,body=raw.decode('utf-8-sig').split('*/',1)
    citation=next(s for s in head.splitlines() if s.startswith('Citation:')).split('\t',1)[1].rstrip(', ')
    require('https://doi.org/10.1594/PANGAEA.830258' in citation and '@' not in citation,'citation mismatch')
    license_url='https://creativecommons.org/licenses/by/3.0/'
    require(license_url in head,'licence mismatch')
    rows=csv.reader(body.strip('\r\n').splitlines(),delimiter='\t')
    header=next(rows)
    idx=[header.index(field) for field in FIELDS]
    labels={f'{w}-{p}':(w,p-4) for w in (*NAMED,'CD-12','CD-13') for p in range(4,7)}
    registers={w:defaultdict(dict) for w in (*NAMED,'CD-12','CD-13')}
    for row in rows:
        if not row or row[idx[0]] not in labels:
            continue
        label,stamp,depth,value=(row[i] for i in idx)
        well,j=labels[label]
        day_s,_,t=stamp.partition('T')
        day=date.fromisoformat(day_s)
        if day!=BASE and (well not in NAMED or not START<=day<=END):
            continue
        if well in NAMED:
            require(Decimal(depth)==Decimal(PORTS[j]),'inconsistent depth')
        visit=registers[well][day]
        require(j not in visit,'duplicate label, day and depth')
        kind,x=classify(value)
        visit[j]=(kind,x,clock(t))
    baseline={}
    for w,days in registers.items():
        v=days.get(BASE,{})
        n=sum(x is not None for _,x,_ in v.values())
        baseline[w]=dict(recorded=len(v),finite=n,zeros=sum(x==0 for _,x,_ in v.values()),
                         unknown_times=sum(t is None for _,_,t in v.values()),eligible=n==3)
    require({w for w,r in baseline.items() if r['eligible']}==set(NAMED),'baseline support')
    return registers,baseline,dict(citation=citation,licence='CC BY 3.0',licence_url=license_url,
        sha256=HASH,units='mmol/L Br-',depths_m_below_ground=PORTS,
        transformation='Subtract 6 August baseline by port. Score maximum over three minus maximum over selected two; floor increments at zero except in signed_score. Average transitions within each well, then wells equally.')


def describe(numbers):
    return dict(n=len(numbers),minimum=float(min(numbers)) if numbers else None,
                median=float(median(numbers)) if numbers else None,maximum=float(max(numbers)) if numbers else None)


def visits(days):
    base=[days[BASE][i][1] for i in range(3)]
    complete=[]; incomplete={}; unknown=[]; long=[]; rejected=[]; types=Counter(); zeros=0
    spreads=[]; eligible_spreads=[]; recorded=sorted(d for d in days if START<=d<=END)
    for order,d in enumerate(recorded):
        a=days[d]
        types.update(k for k,x,t in a.values())
        types['absent']+=3-len(a)
        ts=[a.get(i,('absent',None,None))[2] for i in range(3)]
        span=None if None in ts else max(ts)-min(ts)
        if span is None:
            unknown.append(str(d))
        else:
            spreads.append(span)
            if span>60:
                long.append(str(d))
        if d==START and (None in ts or min(ts)<=16*60+3):
            rejected.append(str(d))
            continue
        valid=sum(x is not None for k,x,t in a.values())
        if valid!=3:
            incomplete[str(d)]=3-valid
            continue
        x=tuple(a[i][1]-base[i] for i in range(3))
        zeros+=sum(v[1]==0 for v in a.values())
        complete.append((d,order,span is not None and span<=60,x))
        if span is not None:
            eligible_spreads.append(span)
    gaps=[(b[0]-a[0]).days for a,b in zip(complete,complete[1:])]
    qa=dict(recorded_dates=len(recorded),eligible_dates=len(complete),complete_numeric_zeros=zeros,
            first_complete=str(complete[0][0]) if complete else None,last_complete=str(complete[-1][0]) if complete else None,
            cells={k:types[k] for k in ('numeric','zero','blank','absent','censored','invalid','nonfinite')},
            incomplete_dates_missing_ports=incomplete,unspecified_clock_dates=unknown,over_60min_dates=long,
            release_day_excluded=rejected,known_spreads_min_all=describe(spreads),
            known_spreads_min_complete=describe(eligible_spreads),calendar_gaps_days=describe(gaps),
            gap_histogram=dict(sorted(Counter(gaps).items())))
    return complete,qa


def persistence(x):
    low=min(x)
    return tuple(Q(v==low,x.count(low)) for v in x)


def conditional_pair(observed):
    """Only the two numeric values actually observed are visible in this function."""
    require(len(observed)==2,'partial feedback may observe exactly two ports')
    winners=[i for i in observed if observed[i]==max(observed.values())]
    # Enumerate all allowed draws: given retained i, either of the other two can be added.
    dist=[Q(0)]*3
    for i in winners:
        for k in range(3):
            if i!=k:
                dist[3-i-k]+=Q(1,2*len(winners))
    return tuple(dist)


def own_step(last,x):
    # Mix three hidden-state branches, never apply full-profile persistence to a partial state.
    mat=[conditional_pair({i:x[i] for i in range(3) if i!=missing}) for missing in range(3)]
    p=tuple(sum(last[j]*mat[j][k] for j in range(3)) for k in range(3))
    # Independent closed form: a port can be omitted with probability 1/2 unless retained.
    keep=[Q(0)]*3
    for missing,weight in enumerate(last):
        i,j=(k for k in range(3) if k!=missing)
        if x[i]==x[j]:
            keep[i]+=weight/2; keep[j]+=weight/2
        else:
            keep[i if x[i]>x[j] else j]+=weight
    require(tuple((1-w)/2 for w in keep)==p and sum(p)==1 and min(p)>=0,'state propagation')
    return p


def point(i):
    return tuple(Q(i==j) for j in range(3))


def check_policy():
    require(classify('0.00')==('zero',Q(0)) and classify('')[1] is None and classify('<0.1')[1] is None,'blank/censor distinction')
    require(clock('00:00') is None and clock('16:03')==963,'clock parsing')
    for x in product((-1,0,1),repeat=3):
        for j in range(3):
            p=own_step(point(j),x)
            hidden=list(x); hidden[j]=1000
            require(p==own_step(point(j),hidden),'hidden port affected decision')
    require(own_step(UNIFORM,(0,0,0))==UNIFORM,'uninformative tie')
    require(own_step(point(2),(1,1,9))==(Q(1,4),Q(1,4),Q(1,2)),'observed tie')
    require(own_step(point(2),(1,0,9))==(Q(0),Q(1,2),Q(1,2)),'dropped port can return')


def replay(vis):
    if len(vis)<2:
        return []
    frozen=persistence(vis[0][3]); last=UNIFORM
    records=[]; previous=None
    for (day,idx,good,x),(target,nxt,tgood,y) in zip(vis,vis[1:]):
        last=own_step(last,x)
        policies={m:point(i) for m,i in FIXED.items()}
        policies.update(uniform=UNIFORM,full_previous=persistence(x),own_two=last,frozen_first=frozen)
        # Only now use the next visit's bromide increments to score this frozen action.
        losses=[]
        for signed in (False,True):
            q=y if signed else tuple(max(Q(0),v) for v in y)
            loss=tuple(max(q)-max(q[i] for i in range(3) if i!=omit) for omit in range(3))
            require(sum(l>0 for l in loss)<=1,'at most one unique maximizer')
            losses.append({m:sum(a*b for a,b in zip(p,loss)) for m,p in policies.items()})
        gap=(target-day).days
        use=dict(primary=True,adjacent_recorded=nxt==idx+1,both_times_eligible=good and tgood,
                 one_calendar_day=gap==1,signed_score=True)
        records.append((use,policies,previous,losses))
        previous=policies
    return records


def mean(values):
    return sum(values,Q(0))/len(values) if values else None


def score(path,case):
    selected=[(policy,prev,loss[case=='signed_score']) for use,policy,prev,loss in path if use[case]]
    n=len(selected)
    out={}
    for m in METHODS:
        r=dict(n=n,loss=mean([v[m] for p,prev,v in selected]),
               distributions_different_from_frozen=sum(p[m]!=p['frozen_first'] for p,prev,v in selected),
               distributions_changed_from_prior=sum(prev is not None and prev[m]!=p[m] for p,prev,v in selected))
        for control,label in (('upper','upper'),('frozen_first','frozen')):
            delta=[v[control]-v[m] for p,prev,v in selected]
            r['gain_vs_'+label]=mean(delta)
            for sign,text in ((1,'win'),(0,'tie'),(-1,'loss')):
                r[text+'_dates_vs_'+label]=sum((d>0)-(d<0)==sign for d in delta)
        out[m]=r
    return out


def combine(left,right):
    out={}
    for m in METHODS:
        out[m]={k:(mean([x,right[m][k]]) if x is not None and right[m][k] is not None else None)
                if k in ('loss','gain_vs_upper','gain_vs_frozen') else x+right[m][k]
                for k,x in left[m].items()}
    return out


def best(rows):
    if rows['upper']['loss'] is None:
        return None
    smallest=min(rows[m]['loss'] for m in FIXED)
    return dict(pairs=[m for m in FIXED if rows[m]['loss']==smallest],loss=smallest)


def convert(x):
    if isinstance(x,Q):
        return dict(decimal=float(x),exact=str(x))
    raise TypeError(type(x).__name__)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input',required=True,type=Path)
    ap.add_argument('--out',required=True,type=Path)
    args=ap.parse_args()
    require(not args.out.exists(),'use a new output directory')
    check_policy()
    registers,base,source=load(args.input)
    records={}; qa={}
    for well in NAMED:
        visits_here,qa[well]=visits(registers[well])
        records[well]=replay(visits_here)
    result=dict(source=source,baseline=base,window_qa=qa,
                conventions=['00:00 is treated as unspecified; baseline times are exempt.',
                    'Both dates must pass the timing sensitivity. Every filter acts after propagating the original policy.',
                    'Positive gain = control shortfall minus policy shortfall. Win/tie/loss counts use exact expected losses.',
                    'Changes count action distributions, not random realizations; previous means previous unfiltered decision.',
                    'Counts are summed across wells, means are equally weighted by well. n<10 is marked for descriptive caution.'],
                cases={})
    export=[]
    for case in CASES:
        rows={w:score(records[w],case) for w in NAMED}
        rows['equal_wells']=combine(*(rows[w] for w in NAMED))
        winners={w:best(rows[w]) for w in rows}
        split=mean([winners[w]['loss'] for w in NAMED]) if all(winners[w] for w in NAMED) else None
        result['cases'][case]=dict(by_well_and_equal=rows,best_fixed=winners,separate_hindsight_mean=split)
        for w,g in rows.items():
            observed=min(rows[u]['upper']['n'] for u in NAMED) if w=='equal_wells' else g['upper']['n']
            for m,r in g.items():
                export.append(dict(case=case,well=w,method=m,small_support=int(observed<10),
                    **{k:float(x) if isinstance(x,Q) else x for k,x in r.items()}))
        print(case, [rows[w]['upper']['n'] for w in NAMED],', '.join(f'{m}={float(r["loss"]):.10f}' if r['loss'] is not None else m+'=NA' for m,r in rows['equal_wells'].items()))
    require(result['cases']['primary']==result['cases']['signed_score'],'signed sensitivity disagrees for zero baselines')
    args.out.mkdir(parents=True,exist_ok=False)
    (args.out/'audit.json').write_text(json.dumps(result,default=convert,indent=2,ensure_ascii=False)+'\n',encoding='utf8')
    with (args.out/'scores.csv').open('w',newline='',encoding='utf8') as f:
        wr=csv.DictWriter(f,fieldnames=list(export[0])); wr.writeheader(); wr.writerows(export)
    require(len(list(csv.DictReader((args.out/'scores.csv').read_text().splitlines())))==len(CASES)*3*len(METHODS),'table readback')
    require(json.loads((args.out/'audit.json').read_text('utf8'))['source']['sha256']==HASH,'JSON readback')


if __name__=='__main__':
    main()
