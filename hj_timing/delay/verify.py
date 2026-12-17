"""Independent after-the-fact audit of delay.py using the private core replay.

Python standard library only. Compares the sealed assignments to archived
actions, then recomputes aggregate shortfalls from the derived water file
using exact rational medians. Does not save water records or daily scores.
"""
import argparse
import csv
import hashlib
import json
from datetime import date, datetime, timedelta
from fractions import Fraction as Q
from pathlib import Path
from statistics import mean, median

INPUTS = {
    'sampling/electrical/geometry.csv': '9f0037527265ac6da5ce470cbfd6f3c823b46cb27bca57ec1246d46aeaef56cc',
    'sampling/depth/actions.csv': '0405de47e0daf249f607604f7edc399a478ddd5e83d3ef4bda1c95f67b1608dd',
    'sampling/water_score/actions.csv': '12d0704984de7381d071e1cd0ba5c0137ec6c00738993222d028982443702306',
    'external_na/derived/water.csv': 'ef0b4095a509928d4e4a7a8515b5976e3bb737aa2d53690dfd3666c9fc87d266',
}


def require(ok, text):
    if not ok:
        raise ValueError(text)


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def csv_read(p):
    with p.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, strict=True))


def run(q1, out):
    seal = json.loads((out/'choices.json').read_bytes())
    receipt = json.loads((out/'audit.json').read_bytes())
    require(seal['choices_sha256'] == digest(out/'choices.csv') and
            receipt['electrical_seal_sha256'] == digest(out/'choices.json') and
            receipt['summary_sha256'] == digest(out/'summary.csv'), 'run integrity')
    for n, h in INPUTS.items():
        require(digest(q1/n) == h, 'input integrity: ' + n)
    ports = [r['channel'] for r in csv_read(q1/'sampling/electrical/geometry.csv')]
    require(len(set(ports)) == len(ports) == 13, 'ports')
    original = {}
    for r in csv_read(q1/'sampling/depth/actions.csv'):
        if r['k'] == '2' and r['model'] in ('Z', 'ZK'):
            original[r['model'], date.fromisoformat(r['date'])] = json.loads(r['sets'])
    for r in csv_read(q1/'sampling/water_score/actions.csv'):
        if r['model'] in ('K', 'F', 'smooth'):
            pairs = [[ports.index(p) for p in s.split('+')] for s in r['ports'].split(';')]
            original[r['model'], date.fromisoformat(r['decision'])] = sorted(map(sorted, pairs))
    days = sorted({d for m, d in original})
    require(len(days) == 15 and len(original) == 75, 'original actions')
    panel = {}
    for r in csv_read(out/'choices.csv'):
        t = date.fromisoformat(r['decision'])
        idx = days.index(t)
        require(idx > 0 and r['target'] == str(t+timedelta(days=1)), 'target')
        source = {'current': t, 'previous': days[idx-1], 'first': days[0]}[r['arm']]
        require(r['source'] == str(source) and (t-source).days == int(r['age_days']), 'source')
        pairset = original[r['model'], source]
        require(pairset == json.loads(r['pairs']) and len(pairset) == int(r['n_pairs']), 'action')
        key = (r['model'], r['arm'], t)
        require(key not in panel, 'duplicate assignment')
        panel[key] = pairset
    require(len(panel) == 210, 'assignment coverage')

    # No policy catalogue or primary shortfall file is used by this auditor.
    records = [(datetime.fromisoformat(r['nominal_datetime']).date(), r)
               for r in csv_read(q1/'external_na/derived/water.csv')]
    def values(p, start, stop):
        return [Q(r[p]) for d, r in records if start <= d <= stop and r[p]]
    pre = [values(p, date(2002, 7, 11), date(2002, 7, 15)) for p in ports]
    require(all(len(v) == 5 for v in pre), 'baseline')
    outcomes = {}
    for t in days[1:]:
        y = t + timedelta(days=1)
        obs = [values(p, y, y) for p in ports]
        require(all(5 <= len(v) <= 13 for v in obs), 'target size')
        outcomes[t] = [max(Q(0), median(a)-median(b)) for a, b in zip(obs, pre)]
    def risk(m, arm, t):
        v = outcomes[t]
        return mean(max(v)-max(v[i], v[j]) for i, j in panel[m, arm, t])
    data = csv_read(out/'summary.csv')
    require(len(data) == 5 and {r['model'] for r in data} == {'K','Z','ZK','F','Smooth'}, 'summary')
    checks = 0
    for row in data:
        m = 'smooth' if row['model'] == 'Smooth' else row['model']
        vals = {arm: [risk(m, arm, t) for t in days[1:]] for arm in ('current','first','previous')}
        expected = {'n_dates': 14, **{arm: mean(a) for arm, a in vals.items()}}
        for arm in ('previous', 'first'):
            ds = [x-y for x, y in zip(vals[arm], vals['current'])]
            deletions = [(sum(ds)-x)/13 for x in ds]
            expected[arm+'_minus_current'] = mean(ds)
            expected[arm+'_changed'] = sum(panel[m, arm, t] != panel[m, 'current', t] for t in days[1:])
            expected[arm+'_equal'] = ds.count(0)
            expected[arm+'_current_lower'] = sum(d > 0 for d in ds)
            expected[arm+'_current_higher'] = sum(d < 0 for d in ds)
            expected[arm+'_drop1_min'] = min(deletions)
            expected[arm+'_drop1_max'] = max(deletions)
            if arm == 'previous' and m == 'ZK':
                require([t for t, v in zip(days[1:], ds) if v] == [date(2002, 7, 19)], 'ZK timing')
        require(set(expected) == set(row)-{'model'}, 'columns')
        for k, v in expected.items():
            require(abs(Q(row[k])-v) <= Q(1,10**9), m + ': ' + k)
            checks += 1
    return dict(input_sha256=INPUTS, summary_sha256=digest(out/'summary.csv'), verified_assignments=len(panel),
                verified_numeric_fields=checks, verified_models=len(data), arithmetic='rational',
                score_source='core derived water.csv; no stored shortfalls', status='PASS')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--q1', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True, help='Completed run to check (read only)')
    args = p.parse_args()
    print(json.dumps(run(args.q1, args.out), indent=2, sort_keys=True))
