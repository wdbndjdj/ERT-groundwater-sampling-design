"""Audit the published tables with the Python standard library, or check a CPU rerun."""
from collections import Counter, defaultdict
import argparse
import csv
import hashlib
from itertools import product
import json
from math import comb, isclose
from pathlib import Path
from statistics import fmean

HERE = Path(__file__).resolve().parent
LABELS = ('I', 'mid', 'P')
CELLS = tuple(''.join(p) for p in product('WTL', repeat=2))
EVENTS = ('win_both', 'tie_best', 'lose_any', 'undefined')
POLS = ('uniform_exact', 'uniform_recorded', 'separation_key', 'separation_lottery')
AUX = 'fractional_cluster_auxiliary'
DATE_COUNT = {'pre': 1, 'near': 3, 'passage': 3, 'late': 9}


def require(ok, *detail):
    if not ok:
        raise ValueError(detail)


def same(a, b, *k):
    require(isclose(float(a), float(b), rel_tol=0.0, abs_tol=1e-10), *k, a, b)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    with path.open(encoding='utf8', newline='') as stream:
        return list(csv.DictReader(stream))


def key(row, fields):
    return tuple(row[f] for f in fields)


def index(rows, *fields):
    result = {key(row, fields): row for row in rows}
    require(len(result) == len(rows), 'duplicate', fields)
    return result


def verify_hashes(folder, ref, count):
    frozen = json.loads((ref / 'checks.json').read_text(encoding='utf8'))
    observed = json.loads((folder / 'checks.json').read_text(encoding='utf8'))
    hashes = frozen['outputs_sha256']
    require(len(hashes) == count and hashes == observed['outputs_sha256'], 'CSV manifest', folder)
    for file, value in hashes.items():
        require(digest(folder / file) == digest(ref / file) == value, 'CSV hash', file)
    if count == 3:
        for field in ('decision_sha256', 'draw_index_sha256', 'sources_sha256'):
            require(observed[field] == frozen[field], field)
        require(observed['exact_boundary_band_subsets'] == 0, 'threshold band')
        require(observed['synthetic_cases'] == 16, 'synthetic cases')
        require(observed['all_draw_signs_integer_checked'] == 132 * 1024, 'draw signs')
        require(frozen['gpu_boundary_band_subsets'] == 0, 'OpenCL threshold band')
        if folder != ref:
            require(observed['backend'] == 'CPU' and observed['GPU'] is None, 'not CPU-only')
    else:
        require(observed['inputs_sha256'] == frozen['inputs_sha256'], 'joint inputs')


def aggregate(rows, folder, name, group, fields, unit=None):
    pooled = defaultdict(list)
    for row in rows:
        pooled[key(row, group)].append(row)
    data = read(folder / (name + '.csv'))
    indexed = index(data, *group)
    require(indexed.keys() == pooled.keys(), 'summary support', name)
    for k, items in pooled.items():
        s = indexed[k]
        require(len(items) == int(s['n_units']), 'weight', k)
        if 'day' not in group:
            require(len(items) == DATE_COUNT[s['phase']], 'date count', k)
        for field in fields:
            same(s[field], fmean(float(t[field]) for t in items), k, field)
        if unit:
            same(s['mean_observed_probes'], fmean(float(t[unit]) for t in items), k)
            for f, fn in [('min_observed_probes', min), ('max_observed_probes', max)]:
                col = unit if unit == 'observed_probes' else f
                same(s[f], fn(int(t[col]) for t in items), k)
    return data


def four_check(folder):
    data = read(folder / 'comparisons.csv')
    grid = index(data, 'survey', 'direction')
    core = [t for t in data if t['flag'] == '0']
    require(len(data) == 132 and len(core) == 124, 'task count')
    require({t['survey'] for t in data if int(t['flag'])} == {'t0721_1', 't0723_1'}, 'flags')
    require(Counter(t['survey'] for t in data).most_common()[-1][1] == 4 and
            len(set(t['survey'] for t in data)) == 33, 'direction count')
    for k, row in grid.items():
        n = comb(int(row['nprobe']), 4)
        require(n == int(row['subsets']), 'subset size', k)
        for tag, prefix, total in [('exact', 'count', n), ('mc', 'draws', 1024)]:
            counts = [int(row[prefix + '_' + label]) for label in LABELS]
            require(sum(counts) == total and min(counts) >= 0, 'count partition', k)
            for label, num in zip(LABELS, counts):
                same(row[tag + '_' + label], num / total, k)
            same(row[tag + '_MAE'], sum(float(row['MAE_' + x]) * c
                 for x, c in zip(LABELS, counts)) / total, k)
        for x in (*LABELS, 'MAE'):
            same(row['error_' + x], float(row['mc_' + x]) - float(row['exact_' + x]), k)
    require(sum(int(r['subsets']) for r in data) == 3001629376, 'all subsets')
    require(sum(int(r['subsets']) for r in core) == 2855999502, 'retained subsets')
    require(sum(int(r['count_mid']) for r in data) == 22412, 'midpoints')
    fields = list(data[0])[9:]
    fields = [f for f in fields if not f.startswith(('count_', 'draws_'))]
    dates = aggregate(core, folder, 'dates', ['design', 'phase', 'day'], fields)
    phases = aggregate(dates, folder, 'phases', ['design', 'phase'], fields)
    require(len(dates) == 32 and len(phases) == 8, 'four summary count')
    print('PASS 132 tasks; 3001629376 four-subsets; 22412 midpoint decisions; 124 retained tasks')
    return grid


def outcome(row, endpoint, k):
    # Reassemble integer outcomes from action probabilities and fixed test MAEs.
    n = int(row['realisations'])
    counts = Counter()
    total = 0
    risk = 0.0
    for label in LABELS:
        p = float(row['p_' + label])
        c = round(n * p)
        same(p, c / n, k)
        require(c >= 0, 'negative count', k)
        value = endpoint[label]
        risk += value * c
        total += c
        symbol = ''.join('W' if value < limit else 'T' if value == limit else 'L'
                         for limit in (endpoint['mid'], endpoint['B']))
        counts[symbol] += c
    require(total == n and n > 0, 'action support', k)
    same(row['expected_MAE'], risk / n, k)
    for name in ('mid', 'B'):
        same(row['MAE_' + name], endpoint[name], k)
    for cell in CELLS:
        same(row['p_' + cell], counts[cell] / n, k, cell)
    losses = sum(v for s, v in counts.items() if 'L' in s)
    events = [counts['WW'], n - losses - counts['WW'], losses, 0]
    for name, number in zip(EVENTS, events):
        require(int(row['n_' + name]) == number, 'outcome count', name, k)
        same(row['p_' + name], number / n, k, name)


def joint_check(folder, grid, archived):
    clusters = index(read(folder / 'rank_clusters.csv'), 'survey', 'direction', 'cutoff')
    tasks = read(folder / 'tasks.csv')
    aux = read(folder / 'auxiliary_tasks.csv')
    primary = index(tasks, 'survey', 'direction', 'budget', 'policy')
    extra = index(aux, 'survey', 'direction', 'cutoff')
    require((len(clusters), len(primary), len(extra)) == (264, 1056, 264), 'joint row count')
    spans = changed = 0
    for pair, four in grid.items():
        for b in ('1', '4'):
            k = (*pair, b)
            rank = clusters[k]
            above, m, r = (int(rank[f]) for f in ('n_strictly_above', 'cluster_size', 'slots'))
            possible = comb(m, r)
            require(above + r == int(b) and 0 < r <= m and
                    possible == int(rank['possible_completions']), 'rank partition', k)
            require((m > r) == bool(int(rank['cluster_spans_cutoff'])), 'split flag', k)
            spans += int(m > r)
            changed += int(rank['fractional_action'] != rank['canonical_action'])
            rows = {pol: primary[(*k, pol)] for pol in POLS}
            rows[AUX] = extra[k]
            source = archived[(*k, 'uniform')] if archived else four
            endpoints = {label: float(source['MAE_' + label]) for label in LABELS}
            endpoints['B'] = float(source['MAE_B'] if archived else rows['uniform_exact']['MAE_B'])
            for pol, row in rows.items():
                for field in ('day', 'phase', 'flag', 'design', 'nprobe', 'ntest'):
                    require(row[field] == four[field] == rank[field], 'metadata', k, field)
                require(row['policy'] == pol, k, pol)
                nobs = above + m if pol == AUX else int(b)
                require(nobs == int(row['observed_probes']), 'observation count', k, pol)
                outcome(row, endpoints, k)
            require(int(rank['auxiliary_probes']) == above + m, 'auxiliary observations', k)
            exact, recorded, canonical, lottery = (rows[pol] for pol in POLS)
            require(int(exact['realisations']) == comb(int(four['nprobe']), int(b)), 'exact support')
            require(int(recorded['realisations']) == (1024 if b == '4' else int(four['nprobe'])),
                    'recorded support')
            require(int(lottery['realisations']) == possible, 'lottery support', k)
            require(int(canonical['realisations']) == int(extra[k]['realisations']) == 1, k)
            same(canonical['p_' + rank['canonical_action']], 1, k)
            same(extra[k]['p_' + rank['fractional_action']], 1, k)
            require(float(lottery['p_' + rank['canonical_action']]) > 0, 'key excluded', k)
            require(sum(float(lottery['p_' + x]) > 0 for x in LABELS) ==
                    int(rank['lottery_distinct_actions']), 'lottery actions', k)
            for x in LABELS:
                if b == '4':
                    same(exact['p_' + x], four['exact_' + x], k)
                    same(recorded['p_' + x], four['mc_' + x], k)
                else:
                    same(exact['p_' + x], recorded['p_' + x], k)
                if m == r:
                    same(extra[k]['p_' + x], canonical['p_' + x], k)
                    same(lottery['p_' + x], canonical['p_' + x], k)
            if archived:
                for name, policy in [('uniform', recorded), ('separation', canonical)]:
                    ref = archived[(*k, name)]
                    for x in LABELS:
                        same(ref['select_' + x], policy['p_' + x], k, name)
                    same(ref['MAE_rule'], policy['expected_MAE'], k, name)
    require((spans, changed) == (66, 20), 'spanning clusters or action changes')
    fields = [f for f in tasks[0] if f.startswith('p_') or f in ('expected_MAE', 'MAE_mid', 'MAE_B')]
    for data, group, prefix, size in [(tasks, 'budget', '', 64), (aux, 'cutoff', 'auxiliary_', 16)]:
        index_fields = ['design', group, 'policy', 'phase']
        core = [r for r in data if r['flag'] == '0']
        dates = aggregate(core, folder, prefix + 'dates', index_fields + ['day'], fields, 'observed_probes')
        phases = aggregate(dates, folder, prefix + 'phases', index_fields, fields, 'mean_observed_probes')
        require(len(phases) == size and len(dates) == size * 4, 'aggregation size')
    print('PASS 1056 matched-budget and 264 auxiliary rows; all nine paired outcomes; zero undefined')
    print('PASS 66 spanning clusters; 20 fractional/key action differences; all date and phase means')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rerun', type=Path, help='check a fresh CPU run and archived upstream scores')
    args = parser.parse_args()
    four = args.rerun / 'four' if args.rerun else HERE / 'results'
    joint = args.rerun / 'joint' if args.rerun else HERE / 'joint'
    verify_hashes(four, HERE / 'results', 3)
    verify_hashes(joint, HERE / 'joint', 7)
    archived = {}
    if args.rerun:
        records = read(HERE.parent / 'decision' / 'field' / 'scores.csv')
        archived = index([r for r in records if r['variant'] == 'primary' and r['budget'] in ('1', '4')],
                         'survey', 'direction', 'budget', 'rule')
        require(len(archived) == 528, 'archived rows')
        print('PASS 10 CPU CSVs byte-identical to the frozen tables; decision and draw digests match')
    else:
        print('PASS 10 frozen CSV hashes; tables-only check (no upstream observations)')
    joint_check(joint, four_check(four), archived)
    if archived:
        print('PASS 528 archived score rows checked')
