"""Separate likelihood, sensitivity mismatch, and grid effects."""
from support import (SIM, GRIDS, DIRS, BUDGETS, np, math, check, read, save, report)
from scipy.special import erfcx


def tail(d, sd):
    # With equal priors the sufficient statistic has unit noise and means
    # +/- d/(2 sd). Use erfc for probabilities and erfcx for extreme tails.
    t = d / (math.sqrt(8) * sd)
    return (.5 * math.erfc(t), math.log(float(erfcx(t)) / 2) - t*t)


def average(distances, sd):
    values, logs = zip(*(tail(d, sd) for d in distances))
    peak = max(logs)
    return (math.fsum(values) / len(values),
            peak + math.log(math.fsum(math.exp(x-peak) for x in logs) / len(logs)))


def audit(obj, draws, fields, out):
    rows, errors, discrepancy = [], [], []
    for grid in GRIDS:
        original = read(SIM / grid / 'ideal.csv')
        source = {(r['mode'], r['direction'], r['budget'], float(r['sd'])): r for r in original}
        check(len(source) == len(original) == 80, grid, 'ideal rows')
        for kind, amplitude in [('weak', 1.25), ('strong', 2.)]:
            actual = fields[grid]['I_' + kind] - fields[grid]['P_' + kind]
            linear = 100 * math.log(amplitude) * (obj.J[:, 0] - obj.J[:, 1])
            for j, (direction, probes, rank) in enumerate(zip(DIRS, obj.probes, obj.ranks)):
                a = actual[probes]
                b = linear[probes]
                # Denominator is the nonlinear signal. The projection is
                # descriptive, not used in fitting or choosing any probe.
                gain = float(a @ b / (b @ b))
                discrepancy.append(dict(grid=grid, mode=kind, direction=direction, n=len(a),
                    nonlinear_norm=math.hypot(*a), nominal_linear_norm=math.hypot(*b),
                    linear_vs_nonlinear_relative_l2=math.hypot(*(a-b))/math.hypot(*a),
                    cosine=float(a @ b) / (math.hypot(*a) * math.hypot(*b)),
                    diagnostic_projection_gain=gain,
                    residual_after_projection=math.hypot(*(a-gain*b))/math.hypot(*a)))
                ordered = sorted(range(len(a)), key=lambda k: -abs(a[k]))
                for budget in BUDGETS:
                    n = len(a) if budget == 'all' else int(budget)
                    d = math.hypot(*a[rank[:n]])
                    optimal = math.hypot(*a[ordered[:n]])
                    check(d <= optimal + 1e-10, grid, direction, 'optimal norm')
                    if n == 1:
                        sample = abs(a)
                    elif n == len(a):
                        sample = [math.hypot(*a)]
                    else:
                        sample = [math.hypot(*a[ix[:n]]) for ix in draws[j]]
                    for sd in (1., 3.):
                        r = source[kind, direction, budget, sd]
                        check(n == int(r['count']), 'budget count')
                        p, lp = tail(d, sd)
                        q, lq = tail(optimal, sd)
                        u, lu = average(sample, sd)
                        checks = dict(mean_difference_top=d, mean_difference_optimal=optimal,
                                      risk_coarse=p, risk_optimal=q, risk_uniform=u)
                        delta = {k: abs(float(r[k])-v) for k, v in checks.items()}
                        check(max(delta.values()) < 1.e-10, 'likelihood mismatch', grid, r, delta)
                        errors.append(delta)
                        rows.append(dict(grid=grid, mode=kind, direction=direction, budget=budget, sd=sd,
                               n_probes=n, n_uniform_sets=len(sample), norm_ratio=d/optimal,
                               overlapping_keys=len(set(ordered[:n]).intersection(rank[:n])),
                               **checks, excess_risk=p-q,
                               log10_ranked_risk=lp/math.log(10), log10_optimal_risk=lq/math.log(10),
                               log10_uniform_risk=lu/math.log(10),
                               archived_zero_tails=sum(float(r['risk_'+x]) == 0 for x in
                                                     ('coarse', 'optimal', 'uniform'))))
    save(out / 'known_means.csv', rows)
    save(out / 'sensitivity.csv', discrepancy)
    summary = dict(rows=len(rows), max_abs_archive_error={k:max(row[k] for row in errors) for k in errors[0]})
    for grid in GRIDS:
        sub = [r for r in rows if r['grid'] == grid]
        aux = [r for r in discrepancy if r['grid'] == grid]
        summary[grid] = dict(max_abs_excess=max(abs(r['excess_risk']) for r in sub),
                 one_probe_max_abs_excess=max(abs(r['excess_risk']) for r in sub if r['budget']=='1'),
                 min_ratio=min(r['norm_ratio'] for r in sub),
                 archived_zero_tails=sum(r['archived_zero_tails'] for r in sub),
                 minimum_log10_risk=min(r['log10_optimal_risk'] for r in sub),
                 relative_l2_range=[fn(r['linear_vs_nonlinear_relative_l2'] for r in aux) for fn in (min,max)],
                 cosine_range=[fn(r['cosine'] for r in aux) for fn in (min,max)])
    report(out / 'likelihood.json', summary)
    return summary
