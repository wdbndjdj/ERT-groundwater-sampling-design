"""Score a sealed electrical design using only archived water aggregates. Python 3.11+."""
from datetime import date, timedelta
from statistics import median, mean
from fractions import Fraction as Q
from pathlib import Path
import argparse, json
from freeze_choices import MODELS, ARMS, read, freeze, digest, encode, require

EPS = Q(1, 10**9)

def evaluate(q1, seal):
    design = freeze(q1)
    require(encode(design) == seal.read_bytes(), 'Electrical seal or input mismatch')
    ports = design['ports']
    water = q1 / 'external_na/water_analysis/daily.csv'
    daily = {}
    for r in read(water):
        k = r['phase'], r['date'], r['channel']
        require(k not in daily, 'Duplicate water aggregate')
        daily[k] = r
    # There were at most two observations per reference date: the two extrema
    # recover both values exactly. Do not take a median of the daily medians.
    base = {}
    for c in ports:
        before = []
        for day, n in zip(range(11, 16), (2, 1, 0, 0, 2)):
            r = daily['pre', f'2002-07-{day}', c]
            require(int(r['n_valid']) == int(r['n_rows']) == n, 'Reference coverage')
            if n:
                vals = [Q(r['min_uScm']), Q(r['max_uScm'])][:n]
                require(median(vals) == Q(r['median_uScm']), 'Reference medians')
                before.extend(vals)
        base[c] = median(before)
    losses, laws = {}, {}
    for d, target, m, arm, source, pairs in design['assignments']:
        require(date.fromisoformat(target) == date.fromisoformat(d) + timedelta(days=1), 'Target date')
        require(all(int(daily['post', target, c]['n_valid']) >= 5 for c in ports), 'Target coverage')
        y = [max(Q(0), Q(daily['post', target, c]['median_uScm']) - base[c]) for c in ports]
        losses[d, m, arm] = mean(max(y) - max(y[i], y[j]) for i, j in pairs)
        laws[d, m, arm] = pairs
    dates = sorted({d for d, _, _ in losses})
    require(len(dates) == 14 and len(losses) == 210, 'Scoring panel')
    def contrast(m, a):
        delta = [losses[d, m, a] - losses[d, m, 'current'] for d in dates]
        omit = [(sum(delta) - v) / (len(delta) - 1) for v in delta]
        return dict(comparator_minus_current=str(mean(delta)),
                    changed_laws=sum(laws[d, m, a] != laws[d, m, 'current'] for d in dates),
                    current_lower_equal_higher=[sum(x > EPS for x in delta), sum(abs(x) <= EPS for x in delta), sum(x < -EPS for x in delta)],
                    leave_one_out_range=[str(min(omit)), str(max(omit))])
    results = {}
    for m in MODELS:
        results[m] = dict(mean_shortfall={a: str(mean(losses[d, m, a] for d in dates)) for a in ARMS},
                          previous=contrast(m, 'previous'), first=contrast(m, 'first'))

    # Cross-check only AFTER independent scoring. These archives never set the choices or losses.
    folder = q1 / 'sampling/water_score'
    checked = set()
    for name, key, models in [('daily.csv', 'decision', ('K','F','smooth')), ('frontier_daily.csv', 'date', ('Z','ZK'))]:
        for r in read(folder / name):
            d, m = r[key], r['model']
            if r['variant'] == 'primary' and r['k'] == '2' and m in models and d in dates:
                require(abs(Q(r['regret']) - losses[d, m, 'current']) < EPS, 'Core current score')
                checked.add((d, m))
    require(len(checked) == 70, 'Missing original daily comparison')
    alignment = set()
    for r in read(folder / 'alignment.csv'):
        m = r['model']
        if r['variant'] == 'primary' and r['k'] == '2' and m in MODELS:
            for a, k in [('current', 'actual_no_day0'), ('first', 'repeated_first_no_day0')]:
                require(abs(Q(r[k]) - Q(results[m]['mean_shortfall'][a])) < EPS, 'Core alignment')
                alignment.add((m, a))
    require(len(alignment) == 10, 'Missing original alignment check')
    return dict(units='microSiemens per centimetre', exact_values='Rational strings. Positive differences favour current.',
                models=results, eligible_surveys=30, common_dates=14, assignments=210,
                gap_counts_days={'1':10,'2':4}, checked_current_scores=len(checked), checked_alignment_means=len(alignment),
                choice_seal_sha256=digest(seal), water_aggregate_sha256=digest(water)), losses

if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--q1', type=Path, required=True)
    p.add_argument('--seal', type=Path, required=True)
    p.add_argument('--expect', type=Path, help='Compare with a saved aggregate JSON report')
    a = p.parse_args()
    report, _ = evaluate(a.q1, a.seal)
    if a.expect:
        require(report == json.loads(a.expect.read_bytes()), 'Aggregate report differs')
        print('PASS 210 assignments; 70 current shortfalls; 10 alignment means; all aggregate fields')
    else:
        print(json.dumps(report, indent=2, allow_nan=False))
