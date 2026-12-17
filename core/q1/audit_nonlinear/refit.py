"""Independent robust fits for fixed synthetic realizations. No production imports."""
from support import (DIRS, CASES, MODES, SIM, BUDGETS, np, save, report, check)
from scipy.linalg import solve, block_diag

REPLICATES = (0, 63, 127)


def matrix(obj, model):
    # A redundant centered electrode basis with ridge is equivalent to the
    # orthonormal contrast parameterization. No fitted contact is used on test.
    basis = obj.U if model == 'B' else np.c_[obj.U, obj.G[:, int(model == 'P')]]
    X = obj.X if model == 'B' else np.c_[obj.X, obj.J[:, int(model == 'P')]]
    block = basis[:-1].reshape(8, 6, 6, -1)
    precision = basis[:-1].T @ basis[:-1] + 4 * np.outer(basis[-1], basis[-1])
    for j, weight in enumerate((2., 2., 4.5)):
        diff = np.diff(block, axis=j).reshape(-1, basis.shape[1])
        precision += weight * (diff.T @ diff)
    contacts = np.unique(obj.q[obj.fit])
    counts = (obj.q[:, :, None] == contacts[None, None, :]).mean(axis=1)
    counts -= counts.mean(axis=1, keepdims=True)
    check(np.all(counts[np.concatenate(obj.probes)] == 0), 'test contacts')
    order = obj.order - obj.order[obj.fit].mean(axis=0)
    A = np.column_stack((X, order, counts))
    reg = block_diag(precision / 64, 3 * np.eye(5), 1.2 * np.eye(len(contacts)))
    return A[obj.fit].copy(), reg, [A[pr] for pr in obj.probes]


def irls(X, P, y):
    # Solve the penalized Huber problem by iteratively reweighted least
    # squares, not the archived damped Newton algorithm.
    b = np.zeros(X.shape[1])
    for i in range(400):
        residual = y - X @ b
        weight = 1.5 / np.maximum(abs(residual), 1.5)
        XT = X.T * weight
        b = solve(XT @ X + P, XT @ y, assume_a='pos', check_finite=False)
        score = max(abs(X.T @ np.clip(y-X@b, -1.5, 1.5) - P @ b))
        if score < 1.e-10:
            return b, score, i+1
    raise ArithmeticError(('IRLS did not converge', score))


def noise(obj):
    # Preserve stream order while making the contact component explicit.
    g = np.random.Generator(np.random.PCG64(845330))
    z = g.standard_normal(128 * len(obj.q)).reshape(128, -1)
    contacts = g.standard_normal(128 * 96).reshape(128, 96)
    drift = np.outer(2 * g.standard_normal(128), obj.order[:, 0])
    correlated = z + sum(contacts[:, q] for q in obj.q.T) + drift
    return (np.zeros((1, len(obj.q))), z, 3 * z, correlated)


def compare(obj, fit, observed, clean, perm, saved, rep):
    """Replay selection on probes and read held-out target losses only afterwards."""
    decisions, losses, sep = [], [], []
    for j, probes in enumerate(obj.probes):
        B, I, P = (tests[j] @ b for b, tests in fit)
        eI = abs(observed[probes] - I)
        eP = abs(observed[probes] - P)
        def decide(delta):
            return (delta > 1e-10).astype(int) - (delta < -1e-10).astype(int)
        key, shuffled = [], []
        for budget in BUDGETS:
            size = len(probes) if budget == 'all' else int(budget)
            rank = obj.ranks[j][:size]
            key.append(int(decide(eP[rank].mean() - eI[rank].mean())))
            if size == 1:
                sampled = decide(eP - eI)
            elif size == len(probes):
                sampled = np.array([key[-1]])
            else:
                sample = perm[j][:, :size]
                sampled = decide(eP[sample].mean(axis=1) - eI[sample].mean(axis=1))
            shuffled.append([(sampled == tag).mean() for tag in (1, 0, -1)])
        decisions.append(np.c_[key, shuffled])
    check(np.array_equal(decisions, saved['choice'][rep]), 'decisions', rep)
    for j in range(4):
        B, I, P = (tests[j ^ 1] @ b for b, tests in fit)
        test = obj.probes[j ^ 1]
        sep.append(abs(I - P).mean()/2)
        direction = []
        for row in decisions[j]:
            act = int(row[0])
            target = []
            for t in (clean[test], observed[test]):
                baseline = abs(B-t).mean()
                choices = [abs(pred-t).mean() for pred in (I, .5*(I+P), P)]
                target.append([baseline, *choices, choices[1-act],
                               row[1:] @ choices, min(choices[0], choices[2])])
            direction.append(target)
        losses.append(direction)
    return (float(np.max(abs(saved['loss'][rep] - losses))),
            float(np.max(abs(saved['separation'][rep] - sep))))


def audit(obj, draws, fields, out):
    matrices = [matrix(obj, name) for name in ('B', 'I', 'P')]
    eps = noise(obj)
    rows = []
    for case in CASES:
        clean = fields['fine'][case]
        for mode, errors in zip(MODES, eps):
            with np.load(SIM / 'fine' / (case + '_' + mode + '.npz')) as f:
                archive = dict(f)
            for k in ((0,) if mode == 'clean' else REPLICATES):
                observed = clean + errors[k]
                rebuilt = [irls(A, P, observed[obj.fit]) for A, P, _ in matrices]
                fit = [(b, tests) for (b, _, _), (_, _, tests) in zip(rebuilt, matrices)]
                try:
                    loss, sep = compare(obj, fit, observed, clean, draws, archive, k)
                except Exception as e:
                    raise ValueError((case, mode, k)) from e
                check(max(loss, sep) < 1.e-6, 'seed losses', case, mode, k, loss, sep)
                rows.append(dict(case=case, noise=mode, realization=k, n_fits=len(fit),
                            max_abs_gradient=max(t[1] for t in rebuilt), max_iterations=max(t[2] for t in rebuilt),
                            n_decision_rows=20, max_abs_loss_error=loss, max_abs_separation_error=sep))
    check(len(rows) == 130, 'seed counts')
    save(out / 'seed_sample.csv', rows)
    result = dict(seed=845330, noisy_indices_zero_based=list(REPLICATES), n_cases=len(CASES),
                  n_realizations=len(rows), n_fits=3*len(rows), n_decisions=20*len(rows),
                  n_losses=20*2*7*len(rows), decision_disagreements=0,
                  max_abs_loss_error=max(r['max_abs_loss_error'] for r in rows),
                  max_abs_separation_error=max(r['max_abs_separation_error'] for r in rows),
                  max_gradient=max(r['max_abs_gradient'] for r in rows))
    report(out / 'seed.json', result)
    return result
