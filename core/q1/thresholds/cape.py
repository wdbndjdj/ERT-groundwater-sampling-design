"""Protocol 16: Cape Cod two-port panels from the completed sampling and feedback runs.

Run from study/q1 after rank_support and feedback: python -B thresholds/cape.py
The adapter exports no individual observations. panels() returns rational outcomes,
weights and pair probabilities in memory. Pair indices follow the 13 depths in
sampling/electrical/geometry.csv. Data: Singha (2019), HydroShare,
doi:10.4211/hs.d2481d34e4414494a24a0be0f14bd3a1 (CC BY-NC 4.0).
"""
from __future__ import annotations

from collections import defaultdict
import csv
from datetime import date, datetime, timedelta
from fractions import Fraction as Q
import importlib.util
from itertools import combinations, product
import json
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parents[1]
DAY = timedelta(days=1)
DAYS = [date(2002, 7, 16) + DAY*i for i in (*range(11), 12, 14, 16, 18)]
PORTS = tuple(range(13))
FOUR = (2, 3, 4, 5)
PAIRS = tuple(combinations(PORTS, 2))
SUPPORTS = tuple(product(('4','2','1'), ('block','point')))
MAIN = 'cape_4_block'
FEEDBACK = tuple((f'feedback{len(p)}_{c}', p, c) for p in (FOUR,PORTS) for c in ('strict','close'))
PRIMARY = ('B','K','F','Z','ZK','smooth','upper','uniform','persistence',*(m for m,_,_ in FEEDBACK))
OTHER = ('K','Z','upper')


def check(ok, reason):
    if not ok:
        raise ValueError('Cape panel: '+reason)


def rows(relative):
    with (ROOT/relative).open(encoding='utf-8-sig', newline='') as f:
        yield from csv.DictReader(f)


def controller():
    # Avoid importing a generic "controller" or changing sys.path in the joint runner.
    spec = importlib.util.spec_from_file_location('_cape_pair_controller',
                                                  ROOT/'audit_sampling/budget/controller.py')
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def equiprobable(pairs):
    pairs = list(pairs)
    check(pairs and len(set(pairs)) == len(pairs) and set(pairs).issubset(PAIRS),
          'invalid or repeated pair')
    return {pair:Q(1,len(pairs)) for pair in pairs}


def water(labels):
    """Return a signed change accessor; clipping is for evaluation only."""
    with (ROOT/'external_na/derived/water.csv').open(encoding='utf-8-sig', newline='') as f:
        stream = csv.reader(f)
        header = next(stream)
        time_col = header.index('nominal_datetime')
        cols = [header.index(n) for n in labels]
        samples = defaultdict(list)
        for row in stream:
            d = datetime.fromisoformat(row[time_col]).date()
            for j,col in enumerate(cols):
                if row[col].strip():
                    samples[d,j].append(Q(row[col]))
    baseline = []
    for j in PORTS:
        pre = [v for i in range(11,16) for v in samples[date(2002,7,i),j]]
        check(len(pre)==5, 'baseline coverage')
        baseline.append(median(pre))
    def change(d,j):
        obs = samples.get((d,j))
        check(obs and j in PORTS, 'missing port-day')
        return median(obs)-baseline[j]
    return change


def feedback(change, ctrl):
    """No outcome maximum, unobserved member or unavailable visit enters an update."""
    results = {}
    for name,ports,clock in FEEDBACK:
        permitted = set(combinations(ports,2))
        parents = []
        for i,d in enumerate(DAYS):
            available = [j for j in range(i) if DAYS[j]+DAY < d or
                         (clock=='close' and DAYS[j]+DAY == d)]
            parents.append(max(available,default=None))
        check(parents == list(ctrl.calendar(DAYS,clock)), 'feedback clock')
        def sampled_pair(i,j,pair):
            check(0 <= j < i < len(DAYS) and j == parents[i] and pair in permitted,
                  'premature visit or unauthorized pair')
            return tuple(change(DAYS[j]+DAY,k) for k in pair)
        laws,ledger = ctrl.propagate(DAYS,ports,clock,sampled_pair)
        ctrl.ancestor_check(DAYS,ports,clock,sampled_pair,laws)
        check(len(laws)==len(DAYS), 'feedback chronology')
        for i,(law,state) in enumerate(zip(laws,ledger,strict=True)):
            total = sum(law.values())
            check(total==state[1] and set(law).issubset(permitted), 'feedback mass')
            results[DAYS[i],name] = {p:Q(a,total) for p,a in law.items()}
            if parents[i] is None:
                check(results[DAYS[i],name]==equiprobable(permitted), 'initial law')
    return results


def archived_actions(labels):
    """Read existing k=2 distributions, never select a model by its water score."""
    by_label = {n:i for i,n in enumerate(labels)}
    original = {}
    needed = ('B','K','F','smooth','persistence')
    for row in rows('sampling/water_score/actions.csv'):
        if row['model'] not in needed:
            continue
        key = date.fromisoformat(row['decision']),row['model']
        pairs = [tuple(by_label[n] for n in pair.split('+')) for pair in row['ports'].split(';')]
        check(key not in original and len(pairs)==int(row['n_sets']), 'original action key')
        original[key] = equiprobable(pairs)
    check(set(original)==set(product(DAYS,needed)), 'primary actions do not cover 15 dates')
    grid = {}
    for row in rows('sampling/resolution/actions.csv'):
        if (row['k'],row['precision']) != ('2','8'):
            continue
        w,mode,m = row['width'],row['readout'],row['model']
        if m not in OTHER and not ((w,mode)==('4','block') and m in ('B','ZK')):
            continue
        key = w,mode,date.fromisoformat(row['date']),m
        check(key not in grid, 'duplicate support action')
        grid[key] = equiprobable(tuple(p) for p in json.loads(row['sets']))
    required = {(w,mode,d,m) for (w,mode),d,m in product(SUPPORTS,DAYS,OTHER)}
    required.update(('4','block',d,m) for d,m in product(DAYS,('B','ZK')))
    check(set(grid)==required, 'support actions do not match the common dates')
    for d in DAYS:
        for m in ('B','K'):
            check(original[d,m]==grid['4','block',d,m]==equiprobable(combinations(FOUR,2)),
                  'unsplit tie changed')
    return original,grid


def shortfalls(data):
    """Exact mean of per-pair shortfalls; the expectation is outside the maximum."""
    means = {}
    for panel,visits in data.items():
        names = PRIMARY if panel==MAIN else OTHER
        check(len(visits)==15 and sum(v[2] for v in visits)==1, 'panel weights')
        for well,t,wt,y,rules in visits:
            check(well=='MLS' and wt==Q(1,15) and len(y)==13 and min(y)>=0 and max(y)>0
                  and tuple(rules)==names, 'panel contract')
            for m,law in rules.items():
                check(set(law).issubset(PAIRS) and sum(law.values())==1
                      and all(isinstance(p,Q) and p>0 for p in law.values()), 'probability law')
                loss = sum(p*(max(y)-max(y[a],y[b])) for (a,b),p in law.items())
                means[panel,m] = means.get((panel,m),Q(0))+wt*loss
    return means


def validate(data):
    means = shortfalls(data)
    seen = set()
    for r in rows('sampling/resolution/scores.csv'):
        key = 'cape_'+r['width']+'_'+r['readout'],r['model']
        if (r['precision'],r['k'])==('8','2') and key in means:
            check(abs(means[key]-Q(r['regret'])) < Q(1,10**10), 'grid mean '+str(key))
            seen.add(key)
    for path in ('summary','frontier_summary'):
        for r in rows('sampling/water_score/'+path+'.csv'):
            key = MAIN,r['model']
            if r['variant']=='primary' and r['k']=='2' and key in means:
                check(abs(means[key]-Q(r['regret'])) < Q(1,10**10), 'primary mean '+str(key))
                seen.add(key)
    lookup = {('none','fixed4'):'K', ('none','fixed13'):'uniform', ('day_d','full_day13'):'persistence'}
    lookup.update({(clock,'feedback'+str(len(ports))):name for name,ports,clock in FEEDBACK})
    checked = set()
    for r in rows('audit_sampling/budget/results/exact_means.csv'):
        pair = r['clock'],r['policy']
        if pair not in lookup:
            continue
        key = MAIN,lookup[pair]
        check(pair not in checked and means[key]==Q(r['regret']), 'rational mean '+str(key))
        checked.add(pair)
        seen.add(key)
    check(checked==set(lookup) and seen==set(means) and len(means)==28, 'unchecked model mean')
    return means


def panels():
    """Return {panel: [(well, target ISO date, weight, positive changes, pair laws), ...]}."""
    geom = list(rows('sampling/electrical/geometry.csv'))
    labels = tuple(r['channel'] for r in geom)
    check(len(set(labels))==len(labels)==13 and
          [r['depth_m'] for r in geom]==['7.26','9.09','10.85','12.77','14.61','16.43','18.28',
                                        '20.12','21.94','23.78','25.61','27.46','29.23'], 'depth order')
    original,grid = archived_actions(labels)
    change = water(labels)
    partial = feedback(change,controller())
    # Full-profile persistence is a separate, information-rich decision-day control.
    for d in DAYS:
        x = tuple(change(d,j) for j in PORTS)
        best = sum(sorted(x)[-2:])
        law = equiprobable((a,b) for a,b in PAIRS if x[a]+x[b]==best)
        check(law==original[d,'persistence'], 'signed full-profile ranking')
        original[d,'uniform'] = equiprobable(PAIRS)
    # Only after the choices are complete, construct outcomes for the following dates.
    outcomes = {d:tuple(max(Q(0),change(d+DAY,j)) for j in PORTS) for d in DAYS}
    data = {}
    for w,mode in SUPPORTS:
        panel = 'cape_'+w+'_'+mode
        visits = []
        for d in DAYS:
            policies = {}
            for m in PRIMARY if panel==MAIN else OTHER:
                if (w,mode,d,m) in grid:
                    law = grid[w,mode,d,m]
                elif (d,m) in partial:
                    law = partial[d,m]
                else:
                    law = original[d,m]
                policies[m] = dict(law)
            visits.append(('MLS',(d+DAY).isoformat(),Q(1,15),outcomes[d],policies))
        data[panel] = visits
    validate(data)
    return data


if __name__=='__main__':
    ctrl = controller()
    tests = ctrl.checks(DAYS)
    data = panels()
    result = shortfalls(data)
    print(json.dumps(dict(panels=len(data),dates=len(DAYS),checked_means=len(result),
                          controllers=tests,shortfalls={p:{m:str(v) for (name,m),v in result.items() if p==name}
                                                       for p in data}),sort_keys=True))
    print('PASS: 13 primary policies, 5 additional representations, exact feedback and matched means.')
