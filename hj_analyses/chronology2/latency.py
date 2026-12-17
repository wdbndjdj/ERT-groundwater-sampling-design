"""Chronology of the Cape Cod full-profile benchmark. Specify all external inputs.
No electrical fits or precomputed policy decisions are used. All times are naive
workbook times. The fixed reference period is 11–15 July, inclusive.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from datetime import date, datetime, time, timedelta
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from statistics import median
import sys

import numpy as np
import scipy
from scipy.optimize import linprog

WORKBOOK = '5eda3afd0fa636ae81dbb04bec9a469ebfc635b5beb573ad344b03c2edd9bb8f'
READER = 'ea762c3d29f4cca48d82df517b6d89fbce4db3107f9d78713e48cd321d5c9aa9'
SURVEYS = '01c05b09f41304edf5eb11016763b8387172ada84220d8189ee720cb89598345'
D = [date(2002, 7, i) for i in (*range(16, 27), 28, 30)] + [date(2002, 8, i) for i in (1, 3)]
DAY = timedelta(days=1)
HOUR = timedelta(hours=1)
Y = [d + DAY for d in D]
PAIRS = tuple(combinations(range(13), 2))
ACTIONS = tuple(range(78))
BSTART = date(2002, 7, 11)
BEND = date(2002, 7, 15)
ALL = tuple(range(15))


def check(ok, text):
    if not ok:
        raise ValueError(text)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_csv(path, rows):
    with path.open('w', encoding='utf-8', newline='') as handle:
        w = csv.DictWriter(handle, rows[0].keys(), lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def read_data(bookpath, wheel, survey_path, used_path=None):
    check(sha(bookpath) == WORKBOOK, 'unexpected workbook hash')
    check(sha(survey_path) == SURVEYS, 'unexpected survey ledger hash')
    if wheel:
        check(sha(wheel) == READER, 'unexpected xlrd wheel hash')
        sys.path.insert(0, str(wheel.resolve()))
    import xlrd
    check(xlrd.__version__ == '2.0.2', 'use xlrd 2.0.2')
    sh = xlrd.open_workbook(file_contents=bookpath.read_bytes()).sheet_by_name('data')
    check((sh.nrows, sh.ncols) == (233, 25), 'layout')
    z = sh.row_values(0)[7:20]
    check(z == [7.26, 9.09, 10.85, 12.77, 14.61, 16.43, 18.28, 20.12, 21.94, 23.78, 25.61, 27.46, 29.23], 'port order')
    rows = []
    origins = []
    for i in range(2, sh.nrows):
        r = sh.row_values(i)
        stamp = datetime(2002, *map(int, r[:4]))
        if r[4] != '':
            origins.append(stamp - timedelta(hours=r[4]))
        if BSTART <= stamp.date() <= Y[-1]:
            check(all(isinstance(x, float) and x.is_integer() for x in r[7:20]), 'incomplete 13-port profile')
            rows.append((stamp, tuple(F(int(x)) for x in r[7:20])))
    check(len(origins) == 222 and set(origins) == {datetime(2002, 7, 16, 8, 8)}, 'calendar origin')
    stamps = [r[0] for r in rows]
    check(stamps == sorted(set(stamps)), 'unordered or duplicate timestamps')
    with survey_path.open(encoding='utf-8-sig', newline='') as f:
        all_surveys = list(csv.DictReader(f))
    # Match the 30 monitor sessions in the fitted depth-profile roster. Two
    # source monitor sessions were excluded from those fits.
    used_path = used_path or (survey_path.parents[2] / 'sampling' / 'depth' / 'profiles.csv')
    with used_path.open(encoding='utf-8-sig', newline='') as f:
        used = {r['survey'] for r in csv.DictReader(f)}
    surveys = [r for r in all_surveys if r['survey_id'] in used]
    excluded = [r['survey_id'] for r in all_surveys if r['type']=='monitor' and r['survey_id'] not in used]
    check(excluded == ['t0721_1', 't0723_1'], 'unexpected exclusions')
    check(sum(bool(r['header_datetime']) for r in all_surveys if r['type']=='monitor') == 15, 'raw headers')
    check(len(surveys) == 30 and all(r['type'] == 'monitor' for r in surveys), 'survey roster')
    headers = [datetime.fromisoformat(r['header_datetime']) for r in surveys if r['header_datetime']]
    check(len(headers) == 14, 'survey clock coverage')
    return z, rows, headers


def profile(rows):
    return tuple(median(col) for col in zip(*(v for t, v in rows), strict=True))


def increase(values, reference):
    return tuple(v - b for v, b in zip(values, reference, strict=True))


def choose(signed):
    totals = [signed[a] + signed[b] for a, b in PAIRS]
    high = max(totals)
    return tuple(i for i, v in enumerate(totals) if v == high)


def mean(values):
    a = list(values)
    return sum(a, F(0)) / len(a)


def schedule(rows, mode, lag, missing=()):
    """Every decision uses a prefix only. Missing dates apply to predictor profiles."""
    out = []
    for i, day in enumerate(D):
        cutoff = datetime.combine(day + DAY, time.min) - lag * HOUR
        visible = [(t, v) for t, v in rows if t < cutoff and t.date() not in missing]
        ref = [r for r in visible if BSTART <= r[0].date() <= BEND]
        eligible = visible
        if mode == 'previous_decision':
            # First choice uses the last complete pre-test profile day (15 July).
            days = set(D[:i]) | {BEND}
            eligible = [r for r in visible if r[0].date() in days]
        if mode in ('previous_decision', 'latest_day'):
            selected = [r for r in eligible if r[0].date() == eligible[-1][0].date()]
        elif mode in ('rolling24', 'rolling48'):
            selected = [r for r in eligible if r[0] >= cutoff - int(mode[-2:]) * HOUR]
        elif mode == 'latest_sample':
            selected = eligible[-1:]
        else:
            raise ValueError(mode)
        # If the reference is unavailable, do not use future baseline measurements.
        if len(ref) < 5 or not selected:
            action = ACTIONS
            source = []
        else:
            source = [r[0] for r in selected]
            check(max(source) < cutoff and max(source).date() < Y[i], 'future water used')
            action = choose(increase(profile(selected), profile(ref)))
        out.append((action, cutoff, source))
    return out


def payoffs(rows):
    ref = [r for r in rows if BSTART <= r[0].date() <= BEND]
    check(len(ref) == 5, 'baseline size')
    baseline = profile(ref)
    water, counts = [], []
    for d in Y:
        obs = [r for r in rows if r[0].date() == d]
        counts.append(len(obs))
        inc = increase(profile(obs), baseline)
        water.append([max(F(0), inc[a], inc[b]) for a, b in PAIRS])
    check((min(counts), max(counts)) == (5, 13), 'outcome counts')
    return water


def loss(cap, choices):
    return max(cap) - mean(cap[i] for i in choices)


def cut_counts(cap, choices, threshold):
    return F(sum(cap[i] > threshold for i in choices), len(choices))


def threshold_game(water, levels, plans):
    """One common reward over all listed scenarios. Exact primal and dual audits.

    Compute the actual common denominator dynamically to allow ties and varying date counts.
    """
    from math import lcm
    scale = lcm(*(len(keep) * len(plan[j][0]) for plan, keep in plans for j in keep))
    # At these inputs all selected values and cutoffs are multiples of 0.5.
    C = np.asarray(water, dtype=float)[:, :, None] > np.asarray(levels, dtype=float)[None, None, :]
    blocks = []
    for plan, keep in plans:
        hits = sum((scale // (len(keep) * len(plan[j][0]))) * C[j, list(plan[j][0])].sum(axis=0) for j in keep)
        fixed = (scale // len(keep)) * C[list(keep)].sum(axis=0)
        blocks.append(hits - fixed)
    A = np.vstack(blocks).astype(np.int64)
    # The primal chooses threshold weights, the dual mixes scenario/fixed-pair rows.
    n, m = A.shape
    lp = linprog(np.r_[np.zeros(m), -1.0], A_ub=np.column_stack((-A, np.ones(n))),
                 b_ub=np.zeros(n), A_eq=[np.r_[np.ones(m), 0]], b_eq=[1.0],
                 bounds=[(0, None)]*m + [(None, None)], method='highs')
    check(lp.success, 'threshold LP')
    def recover(values):
        result = {i: F(float(v)).limit_denominator(10**7) for i, v in enumerate(values) if v > 1e-9}
        check(sum(result.values()) == 1, 'probability weights')
        common = lcm(*(v.denominator for v in result.values()))
        return result, common
    u, du = recover(lp.x[:-1])
    v, dv = recover(-lp.ineqlin.marginals)
    low = min(sum(int(row[j]) * int(w * du) for j, w in u.items()) for row in A)
    high = max(sum(int(A[i, j]) * int(w * dv) for i, w in v.items()) for j in range(m))
    value = F(low, scale * du)
    check(value == F(high, scale * dv), 'dual mismatch')
    return value, {'D': str(value),
                   'reward': [[str(levels[i]), str(w)] for i, w in u.items()],
                   'opponent': [[i // 78, i % 78, str(w)] for i, w in v.items()]}

def run(args):
    z, rows, headers = read_data(args.workbook, args.wheel, args.surveys, args.roster)
    water = payoffs(rows)
    levels = sorted({F(0)} | {v for row in water for v in row})
    check(len(levels) == 49 and all(x.denominator <= 2 for x in levels), 'threshold axis')
    default = schedule(rows, 'latest_day', 0)
    baseline_loss = [loss(cap, rec[0]) for cap, rec in zip(water, default)]
    check(mean(baseline_loss) == F(479, 15), 'published mean')
    best = min((mean(max(w) - w[p] for w in water), p) for p in ACTIONS)
    check(best == (F(61, 2), PAIRS.index((3, 5))), 'fixed best')
    check(mean(max(w) - w[PAIRS.index((2, 3))] for w in water) == F(1367, 30), 'upper pair')
    examples, result, cert, deleted = [], [], {}, []
    def assess(name, plan, keep=ALL):
        losses = [loss(water[j], plan[j][0]) for j in keep]
        value, cert[name] = threshold_game(water, levels, [(plan, keep)])
        fixed, k = min((mean(max(water[j]) - water[j][p] for j in keep), p) for p in ACTIONS)
        diff = [j for j in keep if plan[j][0] != default[j][0]]
        return dict(policy=name, scores=len(keep), changed_choices=len(diff),
                    changed_scoring_dates='|'.join(str(Y[j]) for j in diff),
                    fallback=sum(not plan[j][2] for j in keep),
                    mean_shortfall_exact=str(mean(losses)), mean_shortfall=float(mean(losses)),
                    delta_vs_default_exact=str(mean(losses)-mean(baseline_loss[j] for j in keep)),
                    fixed_best_exact=str(fixed), fixed_best_pair=k, D_exact=str(value), D=float(value))
    modes = [('latest_day', h) for h in (0, 6, 12, 18, 24, 36, 48)]
    modes += [('previous_decision', 0)]
    modes += [(m, h) for m in ('rolling24', 'rolling48', 'latest_sample') for h in (0, 6, 12, 24, 48)]
    for mode, lag in modes:
        key = f'{mode}_lag{lag}'
        plan = schedule(rows, mode, lag)
        result.append(assess(key, plan))
        for j, (choices, cutoff, times) in enumerate(plan):
            examples.append(dict(policy=key, decision=D[j], target=Y[j], cutoff_exclusive=cutoff.isoformat(),
                                 n=len(times), earliest=times[0].isoformat() if times else '',
                                 latest=times[-1].isoformat() if times else '',
                                 pairs_zero_based='|'.join(map(str, choices)),
                                 shortfall_exact=str(loss(water[j], choices))))
    check(result[0]['D_exact'] == '1/6', 'published persistence margin')
    # A daily observation mask removes a full predictor day independently of scoring.
    # For actual day losses, also drop that calendar day's target if scheduled.
    games = {}
    for kind, dates in [('predictor_only', D), ('both', Y), ('frozen', Y)]:
        scenarios = [(default, ALL)]
        identifiers = ['none']
        for missing in dates:
            plan = default if kind == 'frozen' else schedule(rows, 'latest_day', 0, (missing,))
            keep = ALL if kind == 'predictor_only' else tuple(j for j in ALL if Y[j] != missing)
            row = assess(f'{kind}_{missing}', plan, keep)
            row['case'] = kind
            row['missing'] = missing
            if missing in D and kind != 'frozen':
                idx = D.index(missing)
                check(max(plan[idx][2]).date() < missing, 'missing day entered policy')
                check(all(a == b for i, (a, b) in enumerate(zip(default, plan)) if i != idx),
                      'unexpected propagation to unrelated days')
                row['substituted_day'] = max(plan[idx][2]).date()
                row['old_pairs'] = '|'.join(map(str, default[idx][0]))
                row['new_pairs'] = '|'.join(map(str, plan[idx][0]))
            else:
                row.update(substituted_day='', old_pairs='', new_pairs='')
            deleted.append(row)
            scenarios.append((plan, keep))
            identifiers.append(str(missing))
        value, witness = threshold_game(water, levels, scenarios)
        witness['calendar_order'] = identifiers
        cert['common_' + kind] = witness
        games[kind] = str(value)
    check(games['frozen'] == '1/7', 'published score-only deletion margin')
    # A common reward across two-day losses and the unperturbed or one-day cases.
    for kind, dates in [('predictor_only', D), ('both', Y), ('frozen', Y)]:
        scenarios = [(default, ALL)]
        ids = ['none']
        for size in (1, 2):
            for missing in combinations(dates, size):
                plan = default if kind == 'frozen' else schedule(rows, 'latest_day', 0, missing)
                keep = ALL if kind == 'predictor_only' else tuple(j for j in ALL if Y[j] not in missing)
                scenarios.append((plan, keep))
                ids.append('|'.join(map(str, missing)))
        key = kind + '_up_to_two'
        value, witness = threshold_game(water, levels, scenarios)
        games[key] = str(value)
        witness['calendar_order'] = ids
        cert['common_' + key] = witness
    check(games['frozen_up_to_two'] == '5/52', 'published two-day omission margin')
    # Audit, never impute, differences between labelled survey headers and water samples.
    clock = []
    for t in headers:
        obs = [u for u, v in rows if u.date() == t.date()]
        past = [u for u in obs if u < t]
        record = dict(header=t.isoformat(), n_before=len(past), simultaneous=int(t in obs),
                      n_after=sum(u > t for u in obs), last_water=max(obs).isoformat())
        clock.append(record)
    report = dict(workbook_sha256=WORKBOOK, surveys_sha256=SURVEYS, python=sys.version.split()[0],
                  numpy=np.__version__, scipy=scipy.__version__, xlrd='2.0.2', threshold_count=len(levels),
                  full_profiles_including_reference=len(rows), reference_observations=5,
                  labelled_headers=len(headers), labels_with_later_water=sum(v['n_after'] > 0 for v in clock),
                  survey_days_with_labels=len(set(t.date() for t in headers)),
                  common_rewards=games,
                  pair_index='zero-based lexicographic pairs of ordered ports from 7.26 to 29.23 m')
    args.output.mkdir(exist_ok=True, parents=True)
    write_csv(args.output / 'delay.csv', result)
    write_csv(args.output / 'decisions.csv', examples)
    write_csv(args.output / 'outages.csv', deleted)
    write_csv(args.output / 'header_audit.csv', clock)
    write_csv(args.output / 'pairs.csv', [dict(pair=i, first_m=z[a], second_m=z[b]) for i, (a,b) in enumerate(PAIRS)])
    for file, obj in [('witness.json', cert), ('audit.json', report)]:
        (args.output / file).write_text(json.dumps(obj, indent=2) + '\n', encoding='utf-8')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workbook', required=True, type=Path)
    parser.add_argument('--surveys', required=True, type=Path)
    parser.add_argument('--roster', type=Path, help='CSV with survey IDs. Defaults to sampling/depth/profiles.csv in q1')
    parser.add_argument('--wheel', type=Path, help='Optional local, hash-checked xlrd distribution')
    parser.add_argument('--output', required=True, type=Path)
    run(parser.parse_args())
