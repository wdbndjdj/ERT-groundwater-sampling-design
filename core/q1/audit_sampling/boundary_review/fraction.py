"""Cape Cod, descriptive sensitivity to the unit of missed increase (standard library).

From a completed study/q1 tree:
  python audit_sampling/boundary_review/fraction.py --out audit_sampling/boundary_review/reproduced

Use the existing two-port, eight-decimal rankings and their original expected losses.
No model choice, target date, tie, eligibility or fit is changed. Averages use the full
decimal strings in the generated daily files, not printed tables or rounded means.
The ratio is shortfall / that day's largest positive increment among 13 ports,
averaged equally over dates. It is not a ratio of means. Water persistence is a
single comparator independent of mesh/readout. This is a post hoc score check.

Water data: K. Singha (2019), HydroShare, doi:10.4211/hs.d2481d34e4414494a24a0be0f14bd3a1,
CC BY-NC 4.0 (https://creativecommons.org/licenses/by-nc/4.0/). No observations exported.
"""
from __future__ import annotations

import argparse
import csv
from datetime import date, timedelta
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
INPUTS = ('sampling/water_score/daily.csv', 'sampling/water_score/frontier_daily.csv',
          'sampling/resolution/daily.csv', 'sampling/resolution/actions.csv')
SUPPORTS = tuple(product(('4','2','1'), ('block','point')))
MODELS = ('K','Z','upper')
DATES = tuple(date(2002,7,16) + timedelta(days=d) for d in (*range(11),12,14,16,18))
KEYS = {(w,mode,m,d) for (w,mode),m,d in product(SUPPORTS,MODELS,DATES)}
# Only used when checking independently written floating point summaries.
EPS = Q(1,10**10)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def rows(path):
    with (ROOT/path).open('r', encoding='utf-8-sig', newline='') as f:
        yield from csv.DictReader(f)


def water(path, date_column, models):
    selected = {}
    for r in rows(path):
        m = r['model']
        if r['variant'] != 'primary' or r['k'] != '2' or m not in models:
            continue
        d = date.fromisoformat(r[date_column])
        target = date.fromisoformat(r['target'])
        require(target == d + timedelta(days=1), 'target must be the next calendar date')
        require((d,m) not in selected, 'duplicate day/model in '+path)
        peak,loss,payoff = (Q(r[k]) for k in ('oracle','regret','utility'))
        require(peak > 0, 'zero or negative daily maximum: fractional comparison undefined')
        require(0 <= loss <= peak and 0 <= payoff <= peak and abs(loss+payoff-peak) <= EPS,
                'invalid positive-increment score in '+path)
        selected[d,m] = (peak,loss)
    require(set(selected) == set(product(DATES,models)), 'incomplete or extra water dates in '+path)
    return selected


def resolution(path, actions):
    table = {}
    for r in rows(path):
        if r['model'] not in MODELS or r['k'] != '2' or r['precision'] != '8':
            continue
        key = (r['width'],r['readout'],r['model'],date.fromisoformat(r['date']))
        require(key not in table, 'duplicate support/model/decision in '+path)
        if actions:
            pairs = json.loads(r['sets'])
            require(bool(pairs) and all(len(p)==2 and all(type(i) is int for i in p)
                                       and 0 <= p[0] < p[1] < 13 for p in pairs),
                    'invalid labelled pair')
            table[key] = frozenset(map(tuple,pairs))
            require(len(table[key]) == len(pairs), 'duplicate tie completion')
        else:
            table[key] = (Q(r['regret']),Q(r['upper']))
    require(set(table) == KEYS, 'incomplete or extra support/model/decision in '+path)
    return table


def mean(seq):
    data = tuple(seq)
    require(len(data) == len(DATES), 'unexpected number of decisions')
    return sum(data,Q(0))/len(data)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--out', type=Path, required=True, help='new directory for summary.csv')
    args = parser.parse_args()
    require(not args.out.exists() and not args.out.is_symlink(), 'use a NEW output directory')
    base = water(INPUTS[0], 'decision', ('K','persistence'))
    split = water(INPUTS[1], 'date', ('K','Z'))
    score = resolution(INPUTS[2], False)
    choices = resolution(INPUTS[3], True)
    peak = {d:base[d,'K'][0] for d in DATES}
    for (d,m),(v,loss) in (*base.items(),*split.items()):
        require(peak[d] == v, 'inconsistent date-specific maxima')
        if m in ('K','Z'):
            require(abs(score['4','block',m,d][0]-loss) <= EPS, '4 m score mismatch')
    for (w,mode,m,d),(loss,upper) in score.items():
        require(0 <= loss <= peak[d] and upper == score[w,mode,'upper',d][0],
                'invalid daily shortfall or inconsistent upper comparator')
    output = []
    def summarize(width,readout,model,r):
        absolute = mean(r[d] for d in DATES)
        fraction = mean(r[d]/peak[d] for d in DATES)
        output.append(dict(width_m=width, readout=readout, model=model, n_dates=len(DATES),
                           mean_shortfall_uS_cm=float(absolute), mean_fraction_missed=float(fraction),
                           mean_fraction_captured=float(1-fraction)))
        return absolute,fraction

    same_action = same_loss = both_zero = 0
    changed_dates = set()
    reversals = 0
    for w,mode in SUPPORTS:
        require(len({choices[w,mode,'upper',d] for d in DATES}) == 1, 'nonconstant fixed rule')
        stats = {}
        for m in MODELS:
            values = {d:score[w,mode,m,d][0] for d in DATES}
            stats[m] = summarize(w,mode,m,values)
        reversals += stats['K'][0] > stats['Z'][0] and stats['K'][1] < stats['Z'][1]
        for d in DATES:
            z,u = (w,mode,'Z',d),(w,mode,'upper',d)
            identical = choices[z] == choices[u]
            same_action += identical
            same_loss += score[z][0] == score[u][0]
            if not identical:
                changed_dates.add(d+timedelta(days=1))
                both_zero += score[z][0] == score[u][0] == peak[d]
    summarize('NA','water','persistence',{d:base[d,'persistence'][1] for d in DATES})
    changes = [score['4','block','K',d][0] - score['4','block','Z',d][0] for d in DATES]
    require(len(output)==19 and len({(x['width_m'],x['readout'],x['model']) for x in output})==19,
            'summary coverage')
    args.out.mkdir(parents=True,exist_ok=False)
    dest = args.out/'summary.csv'
    with dest.open('x', encoding='utf8', newline='') as f:
        writer = csv.DictWriter(f,fieldnames=list(output[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(output)
    with dest.open(encoding='utf8',newline='') as f:
        require(list(csv.DictReader(f))==[{k:str(x) for k,x in row.items()} for row in output],
                'output readback mismatch')
    audit = dict(input_sha256={p:sha256((ROOT/p).read_bytes()).hexdigest() for p in INPUTS},
        dates_common=len(DATES), next_calendar_targets=len(DATES),
        strictly_positive_maxima=sum(x>0 for x in peak.values()),
        minimum_daily_maximum=float(min(peak.values())),maximum_daily_maximum=float(max(peak.values())),
        readouts=len(SUPPORTS), joined_action_loss_rows=len(score),
        Z_upper_comparisons=len(DATES)*len(SUPPORTS), Z_upper_same_action=same_action,
        Z_upper_same_expected_loss=same_loss, Z_upper_distinct_actions_both_capture_zero=both_zero,
        different_action_target_dates=sorted(map(str,changed_dates)),
        K_Z_order_reversals=reversals, Z_vs_K_4m_wins_ties_losses=[
            sum((x>0)-(x<0)==s for x in changes) for s in (1,0,-1)],
        absolute_gain_on_winning_dates_sum=float(sum(x for x in changes if x>0)),
        absolute_loss_on_losing_dates_sum=float(sum(-x for x in changes if x<0)),
        rows=len(output), summary_sha256=sha256(dest.read_bytes()).hexdigest())
    print(json.dumps(audit,sort_keys=True,allow_nan=False))
    print('PASS: read-back and complete matched-date checks; full-profile persistence counted once.')


if __name__ == '__main__':
    main()
