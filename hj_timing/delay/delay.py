"""Compare current, preceding and first electrical profiles on common targets.

The choose stage reads electrical files only. The score stage joins sealed
pair distributions to existing primary shortfalls, not to water observations.
Run against the completed study/q1 core replay; supply a new --out directory.
"""
import argparse
import csv
import hashlib
import json
from collections import Counter
from datetime import date, timedelta
from itertools import combinations
from pathlib import Path
from statistics import fmean

import numpy as np

MODELS = ('K', 'Z', 'ZK', 'F', 'smooth')
ARMS = ('current', 'previous', 'first')
DAYS = [date(2002, 7, d) for d in (*range(16, 27), 28, 30)] + [date(2002, 8, d) for d in (1, 3)]
ONE = timedelta(days=1)
EPS = 1e-9
ELECTRICAL = {
    'external_na/derived/surveys.csv': '01c05b09f41304edf5eb11016763b8387172ada84220d8189ee720cb89598345',
    'sampling/electrical/lock.json': '0721d1f71b69218e301a73a96e169d6b42a7be3c835a77c36c4ce26b8ce9259f',
    'sampling/depth/lock.json': 'fbd636439ec96fc5ac755272318d292ae62c0cfa79930716aea83274b3a100bc',
}
SCORES = {'sampling/water_score/' + k + '.csv': h for k, h in {
    'frontier_opportunities': 'c1a3ff1b90281f9b569a41b82395568bd350f746dea0788d0877ea4b82de0463',
    'frontier_daily': '5022dfc322b6f408513b853755d3f4674e1c3643be9d5334dc21cbdc725570fb',
    'daily': 'a897aed882f5e794d00cc4ceefde4b82d755c803ec1d4b091076fa1562b29b48',
    'alignment': 'c04ad685cb6a4b1453d2af2c01c4f75c5cfedddd69c7b5d58e655f74e3a656ce',
}.items()}


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def validate(root, manifest):
    for name, h in manifest.items():
        check(sha(root/name) == h, 'Unexpected core input: ' + name)


def read(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, strict=True))


def csv_out(path, data):
    with path.open('x', encoding='utf8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(data[0]), lineterminator='\n')
        w.writeheader()
        w.writerows(data)


def json_out(path, obj):
    with path.open('x', encoding='utf8', newline='\n') as f:
        json.dump(obj, f, indent=2, sort_keys=True, allow_nan=False)
        f.write('\n')


def electrical_inputs(root):
    validate(root, ELECTRICAL)
    inputs = dict(ELECTRICAL)
    for section, files in [('electrical', ['geometry', 'profiles', 'dates']),
                           ('depth', ['profiles', 'dates', 'actions', 'catalogue'])]:
        prefix = 'sampling/' + section + '/'
        lock = json.loads((root/prefix/'lock.json').read_bytes())
        for name in files:
            fn = name + '.csv'
            inputs[prefix + fn] = lock['files'][fn]
    validate(root, inputs)
    return inputs


def sets(text):
    return tuple(sorted(tuple(sorted(pair)) for pair in json.loads(text)))


def top_two(profile):
    # A pair qualifies exactly when its ordered scores match the top two.
    z = np.round(profile, 8)
    check(len(z) == 13 and np.isfinite(z).all(), 'invalid profile')
    best = sorted(z)[-2:]
    return tuple((i, j) for i, j in combinations(range(13), 2) if sorted((z[i], z[j])) == best)


def choices(root):
    base = root/'sampling'
    ports = [r['channel'] for r in read(base/'electrical/geometry.csv')]
    check(len(set(ports)) == len(ports) == 13, 'ports')
    monitors = [r for r in read(root/'external_na/derived/surveys.csv') if r['type'] == 'monitor']
    included = [r for r in monitors if int(r['n_sign_mismatch']) <= 72 and not r['equal_blocks']]
    check(len(monitors) == 32 and len(included) == 30 and all(
        r['file_date_from'] == r['file_date_to'] for r in included), 'survey roster')
    roster = {t: [r['survey_id'] for r in included if r['file_date_from'] == str(t)] for t in DAYS}
    check(all(roster.values()) and len(set(sum(roster.values(), []))) == 30, 'monitor dates')
    catalogue = {sets(r['sets']): r['policy'] for r in read(base/'depth/catalogue.csv') if r['k'] == '2'}
    check(len(catalogue) == len(set(catalogue.values())) == 11, 'catalogue')
    archived = {(r['date'], r['model']): sets(r['sets']) for r in read(base/'depth/actions.csv') if r['k'] == '2'}
    ids = {}
    for section, models in [('electrical', ('K', 'F', 'smooth')), ('depth', ('Z', 'ZK'))]:
        profiles = read(base/section/'profiles.csv')
        daily = read(base/section/'dates.csv')
        for t in DAYS:
            for m in models:
                key = (str(t), m)
                sub = [r for r in profiles if (r['date'], r['model']) == key]
                row, = [r for r in daily if (r['date'], r['model']) == key]
                check(sorted(r['survey'] for r in sub) == sorted(roster[t]) and
                      int(row['n_surveys']) == len(sub), 'date roster')
                z = np.mean([[float(r[p]) for p in ports] for r in sub], axis=0)
                stored = np.asarray([float(row[p]) for p in ports])
                q = top_two(z)
                check(np.max(abs(z - stored)) < 1e-11 and q == top_two(stored), 'daily average')
                if m in ('K', 'Z', 'ZK'):
                    check(q == archived[key], 'archived depth action')
                # This equality is checked, not assumed for arbitrary Smooth fits.
                check(q in catalogue, 'no exact catalogue match for ' + str(key))
                ids[t, m] = (catalogue[q], q)
    rows = []
    for prev, t in zip(DAYS, DAYS[1:]):
        for m in MODELS:
            for arm, source in zip(ARMS, (t, prev, DAYS[0])):
                code, pairs = ids[source, m]
                rows.append(dict(model=m, arm=arm, decision=str(t), target=str(t+ONE),
                                 source=str(source), age_days=str((t-source).days),
                                 n_surveys=str(len(roster[source])), policy=code,
                                 n_pairs=str(len(pairs)), pairs=json.dumps(pairs, separators=(',', ':'))))
    check(len(rows) == 210 and len(ids) == 75, 'choice coverage')
    check(Counter((t-p).days for p, t in zip(DAYS, DAYS[1:])) == {1: 10, 2: 4}, 'gaps')
    return rows


def seal(inputs, path):
    return dict(electrical_inputs=inputs, script_sha256=sha(Path(__file__)), choices_sha256=sha(path),
                input_dates=15, eligible_surveys=30, model_dates=75, assignments=210,
                previous_gap_counts={'1': 10, '2': 4})


def choose(root, out):
    inputs = electrical_inputs(root)
    rows = choices(root)
    out.mkdir(exist_ok=False, parents=True)
    path = out/'choices.csv'
    csv_out(path, rows)
    check(read(path) == rows, 'choice readback')
    json_out(out/'choices.json', seal(inputs, path))
    print('PASS electrical-only: 75 profiles, 210 choices; SHA-256', sha(path), flush=True)


def summary(m, policies, values):
    current = values['current']
    row = dict(model='Smooth' if m == 'smooth' else m, n_dates=len(current))
    for arm in ARMS:
        row[arm] = fmean(values[arm])
    for arm in ARMS[1:]:
        diff = [b - a for a, b in zip(current, values[arm])]
        drop = [fmean(diff[:i] + diff[i+1:]) for i in range(len(diff))]
        row[arm + '_minus_current'] = fmean(diff)
        row[arm + '_changed'] = sum(x != y for x, y in zip(policies['current'], policies[arm]))
        row[arm + '_current_lower'] = sum(d > EPS for d in diff)
        row[arm + '_equal'] = sum(abs(d) <= EPS for d in diff)
        row[arm + '_current_higher'] = sum(d < -EPS for d in diff)
        row[arm + '_drop1_min'] = min(drop)
        row[arm + '_drop1_max'] = max(drop)
    return {k: f'{v:.9f}' if isinstance(v, float) else v for k, v in row.items()}


def score(root, out):
    inputs = electrical_inputs(root)
    path = out/'choices.csv'
    lock = json.loads((out/'choices.json').read_bytes())
    check(lock == seal(inputs, path), 'changed script, inputs or choices')
    rows = read(path)
    check(rows == choices(root), 'electrical replay mismatch')

    # First access to any outcome-derived file occurs below the choice checks.
    validate(root, SCORES)
    folder = root/'sampling/water_score'
    def primary(stem):
        return [r for r in read(folder/(stem+'.csv')) if r['variant'] == 'primary' and r['k'] == '2']
    table = primary('frontier_opportunities')
    scores = {(r['date'], r['target'], r['policy']): float(r['regret']) for r in table}
    check(len(scores) == len(table) == 165, 'score coverage')
    daily = primary('daily') + primary('frontier_daily')
    align = {r['model']: r for r in primary('alignment')}
    results = []
    for m in MODELS:
        values, policies = {}, {}
        for arm in ARMS:
            sub = [r for r in rows if r['model'] == m and r['arm'] == arm]
            check([r['decision'] for r in sub] == list(map(str, DAYS[1:])), 'decision coverage')
            policies[arm] = [r['policy'] for r in sub]
            values[arm] = [scores[r['decision'], r['target'], r['policy']] for r in sub]
            check(all(v >= -EPS and np.isfinite(v) for v in values[arm]), 'shortfall')
        for t, value in zip(DAYS[1:], values['current']):
            ref = [float(r['regret']) for r in daily if r['model'] == m and
                   r.get('decision', r.get('date')) == str(t) and r['target'] == str(t+ONE)]
            check(ref and all(abs(v - value) < EPS for v in ref), 'current daily score')
        for arm, name in [('current', 'actual_no_day0'), ('first', 'repeated_first_no_day0')]:
            check(abs(fmean(values[arm]) - float(align[m][name])) < EPS, 'alignment: ' + m)
        results.append(summary(m, policies, values))
    csv_out(out/'summary.csv', results)
    check(read(out/'summary.csv') == [{k: str(v) for k, v in r.items()} for r in results], 'summary readback')
    validate(root, {**inputs, **SCORES})
    json_out(out/'audit.json', dict(score_inputs=SCORES, electrical_seal_sha256=sha(out/'choices.json'),
             summary_sha256=sha(out/'summary.csv'), primary_score_entries=len(scores), daily_matches=70,
             alignment_matches=10, common_dates=14, models=5, choices=210, raw_water_read=False))
    print('PASS score: 70 current daily checks, 10 alignment checks, 5 aggregate rows', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--q1', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--stage', choices=('choose', 'score', 'both'), default='both')
    args = parser.parse_args()
    q1, destination = args.q1.resolve(), args.out.resolve()
    check(not destination.is_relative_to(q1), 'choose an output outside study/q1')
    if args.stage != 'score':
        choose(q1, destination)
    if args.stage != 'choose':
        score(q1, destination)
