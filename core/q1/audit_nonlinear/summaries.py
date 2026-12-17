"""Independent summaries of every saved synthetic decision and loss array."""
from collections import Counter
from itertools import product
from statistics import fmean, stdev
from support import (SIM, DIRS, CASES, MODES, BUDGETS, TAGS, GRIDS,
                     np, math, json, read, save, report, check)


def quantile(values, p):
    a = sorted(values)
    pos = p * (len(a)-1)
    i = math.floor(pos)
    return a[i] + (pos-i) * (a[math.ceil(pos)]-a[i])


def signed(frac):
    return 'gain' if frac > 1.e-10 else 'loss' if frac < -1.e-10 else 'tie'


def audit(obj, out):
    groups = {'cross': (0, 1), 'single': (2, 3), **{name: (j,) for j, name in enumerate(DIRS)}}
    targets = ('exact', 'observed')
    metrics = ('mid_minus_choice', 'B_minus_choice', 'uniform_minus_choice')
    identifiers = ('case', 'noise', 'design', 'budget', 'target')
    all_paired = {}
    checks = {}
    for grid in GRIDS:
        root = SIM / grid
        config = json.loads((root / 'checks.json').read_text())
        check(config['seed'] == 845330 and config['n_realizations'] == 128 and
              config['eligibility'] == obj.use.sum() and config['ntrain'] == len(obj.fit) and
              config['selectors'] == [len(g) for g in obj.probes] and
              config['targets'] == [len(obj.probes[j ^ 1]) for j in range(4)] and
              config['risk_columns'] == list(TAGS) and config['order'] == list(DIRS) and
              config['targets_order'] == list(targets) and config['budgets'] == list(BUDGETS) and
              config['noise'] == list(MODES), 'array metadata', grid)
        rows, paired = read(root / 'scores.csv'), read(root / 'paired.csv')
        check(paired == [r for r in rows if r['design'] in ('cross', 'single')], 'paired extract', grid)
        key = lambda r: tuple(r[k] for k in identifiers)
        ref = {key(r): r for r in rows}
        check(len(ref) == len(rows) == 3120 and len(paired) == 1040, grid, 'table size')
        all_paired[grid] = {key(r): r for r in paired}
        maxdiff, compared, blanks, total, ties = 0., 0, 0, 0, 0
        for name, mode in product(CASES, MODES):
            with np.load(root / (name + '_' + mode + '.npz')) as f:
                loss, choice, distance = f['loss'], f['choice'], f['separation']
            n = 1 if mode == 'clean' else 128
            total += n
            check(loss.shape == (n, 4, 5, 2, 7) and choice.shape == (n, 4, 5, 4) and
                  distance.shape == (n, 4), 'shape', name, mode)
            check(np.isfinite(loss).all() and np.isfinite(distance).all() and loss.min() >= 0 and
                  distance.min() >= 0 and np.isin(choice[..., 0], (-1., 0., 1.)).all(), 'array range')
            check(np.all(loss[..., :4] == loss[:, :, :1, :, :4]), 'budget changed endpoint')
            if mode == 'clean':
                check(np.array_equal(loss[..., 0, :], loss[..., 1, :]), 'noise-free target')
            check(np.all(loss[..., 6] == np.minimum(loss[..., 1], loss[..., 3])), 'best endpoint')
            decision = choice[..., 0]
            ties += int((decision == 0).sum())
            for val in (-1, 0, 1):
                loc = decision == val
                check(np.array_equal(loss[..., 4][loc], loss[..., 2-val][loc]), 'selected MAE')
            freqs = choice[..., 1:]
            check(np.min(freqs) >= 0 and np.max(abs(freqs.sum(axis=-1) - 1)) < 1e-12,
                  'uniform probabilities')
            for j, pr in enumerate(obj.probes):
                counts = freqs[:, j] * np.array([len(pr), 1024, 1024, 1024, 1])[None, :, None]
                check(np.max(abs(counts-np.rint(counts))) < 1.e-10, 'draw counts')
            exp = np.einsum('ijka,ijkta->ijkt', freqs, loss[..., 1:4])
            check(np.max(abs(exp - loss[..., 5])) < 1e-12 and
                  np.array_equal(loss[:, :, -1, :, 4], loss[:, :, -1, :, 5]), 'uniform MAE')
            for (group, ix), (k, budget), (t, target) in product(groups.items(), enumerate(BUDGETS),
                                                                  enumerate(targets)):
                r = ref[name, mode, group, budget, target]
                y = loss[:, ix, k, t, :].sum(axis=1) / len(ix)
                signs = Counter(decision[:, ix, k].ravel())
                pos = signs[1] / (n * len(ix))
                neg = signs[-1] / (n * len(ix))
                undecided = signs[0] / (n * len(ix))
                truth = None
                if name in ('I_weak', 'I_strong', 'P_weak', 'P_strong', 'I_decrease'):
                    truth = pos if name.startswith('I') else neg
                diff = y[:, 2] - y[:, 4]
                values = dict(n=n, frac_I=pos, frac_P=neg, frac_tie=undecided, frac_true_side=truth,
                     mean_D=fmean(distance[:, ix].ravel()),
                     **{'mae_'+tag: fmean(y[:, i]) for i, tag in enumerate(TAGS)},
                     mid_minus_choice=fmean(diff), choice_minus_best=fmean(y[:, 4]-y[:, 6]),
                     sd_mid_minus_choice=stdev(diff) if n > 1 else None,
                     q05_mid_minus_choice=quantile(diff, .05), q95_mid_minus_choice=quantile(diff, .95),
                     uniform_minus_choice=fmean(y[:, 5]-y[:, 4]), B_minus_choice=fmean(y[:, 0]-y[:, 4]))
                check(set(r) == set(identifiers) | set(values), 'score columns')
                for field, value in values.items():
                    if value is None:
                        check(r[field] == '', 'invalid defined quantity', name, field)
                        blanks += 1
                    else:
                        maxdiff = max(maxdiff, abs(float(r[field])-value))
                        compared += 1
        check(maxdiff < 1e-10 and total * 3 == config['n_outer_fits'], grid, maxdiff, total)
        checks[grid] = dict(score_rows=len(rows), paired_rows=len(paired), numeric_cells=compared,
                            blank_cells=blanks, max_score_difference=maxdiff, realizations=total,
                            n_decision_rows=20*total, n_loss_entries=280*total, n_midpoint_decisions=ties)
    fine, coarse = [all_paired[g] for g in GRIDS]
    check(fine.keys() == coarse.keys(), 'cross-grid support')
    pairs, summary = [], []
    for k, r in fine.items():
        a = coarse[k]
        row = {x:r[x] for x in identifiers}
        for field in (*metrics, 'mae_choice', 'mae_B', 'mae_mid', 'mae_best_endpoint', 'frac_true_side'):
            row['fine_'+field] = r[field]
            row['coarse_'+field] = a[field]
            row['delta_'+field] = float(r[field])-float(a[field]) if r[field] else ''
        pairs.append(row)
    for grid, table in all_paired.items():
        for name, target in product(CASES, targets):
            group = [r for r in table.values() if r['case']==name and r['target']==target]
            row = dict(grid=grid, case=name, target=target, n_cells=len(group))
            for field in metrics:
                z = [float(r[field]) for r in group]
                for tag in ('gain','tie','loss'):
                    row[field + '_' + tag] = sum(signed(a) == tag for a in z)
                row[field + '_min'] = min(z)
                row[field + '_max'] = max(z)
            for role in ('choice', 'best_endpoint'):
                row[role + '_worse_than_both'] = sum(float(r['mae_' + role]) >
                                     max(float(r['mae_B']),float(r['mae_mid'])) + 1.e-10 for r in group)
            summary.append(row)
    for field in metrics:
        checks[field] = dict(max_abs_fine_minus_coarse=max(abs(r['delta_'+field]) for r in pairs),
              sign_changes=sum(signed(float(r['fine_'+field])) != signed(float(r['coarse_'+field]))
                               for r in pairs),
              opposite_nonzero_signs=sum({signed(float(r['fine_'+field])), signed(float(r['coarse_'+field]))}
                                       == {'gain','loss'} for r in pairs))
    save(out / 'paired_grid.csv', pairs)
    save(out / 'failure_counts.csv', summary)
    report(out / 'summaries.json', checks)
    return checks
