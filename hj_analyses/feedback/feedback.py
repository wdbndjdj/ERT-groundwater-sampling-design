"""Cape Cod paired timing contrasts and information-limited feedback.

All comparisons were designed retrospectively. No results are read from prior runs.
"""
from __future__ import annotations
import argparse
import json
import sys
from datetime import date
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'chronology2'))
from latency import (ALL, BEND, BSTART, D, Y, DAY, PAIRS, check, mean, profile,
                     read_data, schedule, sha, write_csv)


def uniform(pairs):
    return dict.fromkeys(pairs, F(1, len(pairs)))


def midpoint_law(depths, top, bottom):
    """Give equal mass to all nearest pairs, including ties at the second port."""
    midpoint = (F(str(top)) + F(str(bottom))) / 2
    distance = [abs(F(str(z)) - midpoint) for z in depths]
    costs = {(i, j): distance[i] + distance[j] for i, j in combinations(range(len(depths)), 2)}
    minimum = min(costs.values())
    return uniform([pair for pair, cost in costs.items() if cost == minimum])


def two_port_transition(law, sampled, candidates):
    """The observer gets only the two signed values conditional on a parent pair."""
    updated = {}
    for pair, mass in law.items():
        values = sampled(pair)
        check(set(values) == set(pair), 'unexpected information')
        winners = [p for p in pair if values[p] == max(values.values())]
        weight = mass / len(winners) / (len(candidates) - 1)
        for retained in winners:
            for other in candidates:
                if other != retained:
                    action = tuple(sorted((retained, other)))
                    updated[action] = updated.get(action, F()) + weight
    check(sum(updated.values()) == 1, 'normalization')
    return updated


def parents(i, close):
    eligible = [j for j in range(i) if Y[j] < D[i] or (close and Y[j] == D[i])]
    return eligible[-1] if eligible else None


def samples(rows, baseline, t, pair):
    return {k: median(v[k] for stamp, v in rows if stamp.date() == t) - baseline[k]
            for k in pair}


def random_policy(rows, baseline, candidates, close):
    """Propagate the distribution of the action that actually generated the returned visit."""
    seq = []
    for i in ALL:
        j = parents(i, close)
        if j is None:
            seq.append(uniform(list(combinations(candidates, 2))))
        else:
            seq.append(two_port_transition(seq[j],
                lambda pair: samples(rows, baseline, Y[j], pair), candidates))
    return seq


def rotate(rows, baseline, pool, close):
    """Start at the outer ports in the candidate pool. Retain the larger signed
    increase, breaking ties toward the shallower port. Move the other slot one
    position deeper in the pool, wrapping and skipping the retained port."""
    seq, trace = [], []
    for i in ALL:
        j = parents(i, close)
        values = {}
        if j is None:
            pair = (pool[0], pool[-1])
        else:
            old = next(iter(seq[j]))
            values = samples(rows, baseline, Y[j], old)
            keep, retire = sorted(old, key=lambda p: (-values[p], p))
            k = (pool.index(retire) + 1) % len(pool)
            if pool[k] == keep:
                k = (k + 1) % len(pool)
            pair = tuple(sorted((keep, pool[k])))
        seq.append({pair:F(1)})
        trace.append((j, values, pair))
    return seq, trace


def main(a):
    z, rows, _ = read_data(a.workbook, a.wheel, a.surveys, a.roster)
    check(sha(a.experiment) == '2044eb94e527dd3ee06a84e593b53d44e9fccb709a5c172d90394134c716d029', 'geometry hash')
    top, bottom = json.loads(a.experiment.read_text(encoding='utf-8'))['injection_line_depth_m']
    # Select locations from geometry alone. No profile magnitudes are arguments.
    nearest = lambda x: min(range(len(z)), key=lambda p: (abs(z[p] - x), p))
    quarter = tuple(nearest(top + (bottom-top)*f) for f in (.25,.75))
    middle = midpoint_law(z, top, bottom)
    check(middle == {(3,4):F(1,2), (4,5):F(1,2)}, 'midpoint tie')
    fixed = {'fixed_quartiles':{quarter:F(1)}, 'fixed_midpoint':middle,
             'upper_retrospective':{(2,3):F(1)}, 'shallow':{(0,1):F(1)}}
    pool = (2,3,4,5)  # Four tied K ports in the reported main representation.
    baseline = profile([(t,v) for t,v in rows if BSTART <= t.date() <= BEND])
    policies = {k:[law for _ in D] for k,law in fixed.items()}
    traces = []
    for close in (False,True):
        suffix = 'close' if close else 'strict'
        for candidates in (pool,tuple(range(13))):
            policies[f'feedback{len(candidates)}_{suffix}'] = random_policy(rows,baseline,candidates,close)
        name = 'rotate4_' + suffix
        policies[name], log = rotate(rows, baseline, pool, close)
        selected = {Y[i]:set(p) for i,(_,_,p) in enumerate(log)}
        # Mutation test: unseen and unscheduled post-baseline ports cannot influence the schedule.
        mutant = [(t,tuple(x if t.date() <= BEND or k in selected.get(t.date(),set())
                           else F(1000000+k) for k,x in enumerate(vals))) for t,vals in rows]
        check(rotate(mutant,baseline,pool,close)[1] == log, 'unselected values leaked')
        for i,(j,values,pair) in enumerate(log):
            truncated = [(t,v) for t,v in rows if t.date() < D[i] or (close and t.date() == D[i])]
            if j is not None:
                check(j<i and Y[j] <= D[i] and (close or Y[j] < D[i]), 'future value')
                check(samples(truncated,baseline,Y[j],tuple(values)) == values, 'access cutoff')
                check(set(values) == selected[Y[j]], 'unvisited port')
            traces.append(dict(policy=name, decision=D[i], target=Y[i], source=Y[j] if j is not None else '',
                              source_depths_m='|'.join(str(z[k]) for k in values),
                              source_signed='|'.join(map(str,values.values())),
                              selected_depths_m='|'.join(str(z[k]) for k in pair)))
    for lag in (0,12,24,48):
        policies[f'lag{lag}'] = [uniform([PAIRS[i] for i in actions]) for actions,_,_ in schedule(rows,'latest_day',lag)]
    # Scoring alone sees the complete outcome. The hindsight optimizer runs last.
    truth = [samples(rows,baseline,t,tuple(range(13))) for t in Y]
    peaks = [max(F(0),max(v.values())) for v in truth]
    def capture(i,pair):
        return max(F(0), *(truth[i][p] for p in pair))
    def score(seq):
        return [peaks[i]-sum(m*capture(i,p) for p,m in law.items()) for i,law in enumerate(seq)]
    def hindsight(keep):
        return min((mean(peaks[i]-capture(i,pair) for i in keep),pair) for pair in PAIRS)
    fixed['hindsight15'] = {hindsight(ALL)[1]:F(1)}
    policies['hindsight15'] = [fixed['hindsight15'] for _ in D]
    losses = {k:score(v) for k,v in policies.items()}
    expected = {'feedback4_strict':'991199/14580', 'feedback4_close':'142864661/2361960',
                'feedback13_strict':'30369122350747/201231433728',
                'feedback13_close':'5580164628189781807/41727350097838080',
                'lag0':'479/15','lag24':'2066/15','upper_retrospective':'1367/30','hindsight15':'61/2',
                'fixed_midpoint':'95','fixed_quartiles':'529/5','rotate4_strict':'61','rotate4_close':'887/15'}
    for key, ratio in expected.items():
        check(mean(losses[key]) == F(ratio), 'replication ' + key)
    def describe(pair):
        return '/'.join(f'{z[k]:.2f}' for k in pair)
    def rec(i,key):
        return '|'.join(describe(p) for p in policies[key][i])
    def delta(i,key='lag24'):
        return losses[key][i] - losses['lag0'][i]
    top_day = max(ALL, key=lambda i: abs(delta(i)))
    check(delta(top_day)>0 and sum(delta(i) for i in ALL)==1587, 'timing difference')
    common = {'all15': ALL, 'after_first': ALL[1:],
              'omit_largest_lag24_gap': tuple(i for i in ALL if i != top_day),
              'after_first_and_omit_gap': tuple(i for i in ALL if i and i!=top_day)}
    results = []
    for key, vector in losses.items():
        own = max(ALL, key=lambda i:abs(delta(i,key)))
        row = dict(policy=key,pair_m=rec(0,key) if key in fixed else '',
                   largest_abs_gap_date=Y[own] if delta(own,key) else '',
                   signed_gap_here=str(delta(own,key)),
                   omit_own_abs_gap=str(mean(vector[i] for i in ALL if i!=own)) if delta(own,key) else '')
        for label, keep in common.items():
            result = mean(vector[i] for i in keep)
            row[label + '_exact'] = str(result)
            row[label] = round(float(result),5)
        results.append(row)
    daily = []
    for i in ALL:
        row = dict(decision=D[i],target=Y[i],peak=peaks[i],
                   peak_m='|'.join(str(z[k]) for k,x in truth[i].items() if x==peaks[i]),
                   lag0_pair_m=rec(i,'lag0'),lag24_pair_m=rec(i,'lag24'),
                   lag0_captured=peaks[i]-losses['lag0'][i],lag24_captured=peaks[i]-losses['lag24'][i],
                   lag24_minus_lag0=delta(i), hindsight15_minus_lag0=delta(i,'hindsight15'),
                   upper_minus_lag0=delta(i,'upper_retrospective'))
        row.update({k:v[i] for k,v in losses.items()})
        daily.append(row)
    contrasts = []
    for key in ('lag12','lag24','lag48','upper_retrospective','hindsight15','fixed_midpoint','fixed_quartiles'):
        rank = sorted(ALL,key=lambda i:abs(delta(i,key)), reverse=True)
        for i in rank:
            contrasts.append(dict(policy=key,target=Y[i],pair_m=rec(i,key) if len(policies[key][i])<78 else 'uniform',
                baseline_pair_m=rec(i,'lag0'),loss=losses[key][i],lag0_loss=losses['lag0'][i],
                difference=delta(i,key),peak=peaks[i],peak_m=daily[i]['peak_m']))
    refits = []
    for name, keep in common.items():
        value, pair = hindsight(keep)
        refits.append(dict(subset=name,n=len(keep),refitted_hindsight_pair_m=describe(pair),
                           minimum_loss=str(value),minimum_loss_decimal=float(value)))
    out=a.output
    out.mkdir(exist_ok=True,parents=True)
    for file,table in [('trace',traces),('daily',daily),('summary',results),('contrasts',contrasts),('refits',refits)]:
        write_csv(out/(file+'.csv'),table)
    audit=dict(workbook_sha256=sha(a.workbook),survey_sha256=sha(a.surveys),roster_sha256=sha(a.roster),
               geometry_sha256=sha(a.experiment),reader_sha256=sha(a.wheel),
               all_frozen_checks_passed=list(expected),selected_only_mutation_test='PASS',
               strict_and_close_timestamp_checks='PASS',n=len(Y),largest_delay_day=str(Y[top_day]),
               total_delay_gap=str(sum(delta(i) for i in ALL)),date_fraction=str(delta(top_day)/sum(delta(i) for i in ALL)),
               midpoint_weights={describe(p):str(m) for p,m in middle.items()},
               midpoint_component_losses={describe(p):str(mean(peaks[i]-capture(i,p) for i in ALL)) for p in middle},
               losses={k:str(mean(v)) for k,v in losses.items()})
    (out/'audit.json').write_text(json.dumps(audit,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(audit,indent=2))


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    for arg in ['workbook','surveys','roster','experiment','wheel','output']:
        cli.add_argument('--'+arg, type=Path, required=True)
    main(cli.parse_args())

