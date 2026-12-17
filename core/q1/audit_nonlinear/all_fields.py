"""Complete matrix-free check of both grids. Run independently or after forward.py."""
import argparse
from support import SOURCE, HERE, GRIDS, geometry, check, report, save, snapshot, np, CASES
from forward import models, Tensor


def all_fields(obj, out):
    # Use a different reference contact to the archived sparse solve.
    ground = 47
    logs, values = [], {}
    a, b, m, n = obj.q.T
    for grid in GRIDS:
        solver = Tensor(grid, obj.xyz)
        for state, base, model in models(grid):
            current, counts = [], []
            if state == 'unit':
                R = solver.homogeneous(obj.q)
                reciprocal = None
            else:
                stiffness = solver.stiffness(np.exp(model))
                Z = np.zeros((96, 96))
                for source in range(96):
                    if source != ground:
                        v, steps, residual = solver.solve(stiffness, source, ground)
                        Z[:, source] = v - v[ground]
                        current.append(residual)
                        counts.append(steps)
                R = (Z[m, a] - Z[n, a]) - (Z[m, b] - Z[n, b])
                other = (Z[a, m] - Z[b, m]) - (Z[a, n] - Z[b, n])
                reciprocal = float(np.max(abs(R - other)))
                check(reciprocal < 1e-9, 'reciprocity', grid, state, reciprocal)
            with np.load(SOURCE / grid / (state + '.npz')) as archive:
                ref = archive['R']
            abs_max = float(np.max(abs(R - ref)))
            rel_max = float(np.max(abs((R - ref) / ref)))
            check(np.all(R * ref > 0) and abs_max < 1.e-10 and rel_max < 2.e-8,
                  grid, state, abs_max, rel_max)
            values[grid, state] = R
            dY = ''
            if state in CASES:
                change = 100 * np.log(abs(R / values[grid, base]))
                with np.load(SOURCE / grid / 'outcomes.npz') as z:
                    dY = max(abs(change - z['Y'][CASES.index(state)]))
                check(dY < 5.e-6, grid, state, 'log response mismatch', dY)
            logs.append(dict(grid=grid, state=state, n_keys=len(R), n_pcgs=len(counts),
                         mean_iterations=np.mean(counts) if counts else '', max_iterations=max(counts, default=''),
                         max_equation_residual=max(current, default=''), max_reciprocity=reciprocal,
                         max_abs_transfer_delta=abs_max, max_abs_relative_delta=rel_max,
                         max_log_response_delta=dY))
            print(grid, state, 'n:', len(R), 'abs:', abs_max, 'rel:', rel_max, flush=True)
    save(out / 'complete_fields.csv', logs)
    summary = dict(n_states=len(logs), n_transfer_checks=sum(t['n_keys'] for t in logs),
                   n_pcgs=sum(t['n_pcgs'] for t in logs), gauge_electrode=ground + 1)
    for name in ('max_equation_residual', 'max_reciprocity', 'max_abs_transfer_delta',
                 'max_abs_relative_delta', 'max_log_response_delta', 'max_iterations'):
        summary[name] = max(t[name] for t in logs if t[name] not in (None, ''))
    report(out / 'complete_fields.json', summary)
    return summary


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out', default='all_field_check')
    opt = ap.parse_args()
    out = (HERE / opt.out).resolve()
    check(out.parent == HERE and not out.exists(), 'choose a fresh local folder')
    out.mkdir()
    before = snapshot()
    print(all_fields(geometry(), out))
    check(before == snapshot(), 'source changed')
    report(out / 'sources.json', before)
