"""Independent field checks using a tensor Neumann preconditioner; no sparse LU."""
from support import (SOURCE, CASES, DIRS, GRIDS, np, math, check, save, report, read, erf)
from scipy.linalg import eigh_tridiagonal
from itertools import product
import json


def axes(grid):
    step = {'fine': .5, 'coarse': 1.}[grid]
    pad, width = [0.], step
    while pad[-1] < 35:
        width *= 1.6
        pad.append(pad[-1] + width)
    pad = np.array(pad[1:])
    return (np.r_[-1 - pad[::-1], np.arange(-1, 15 + step, step), 15 + pad],
            np.r_[-1 - pad[::-1], np.arange(-1, 11 + step, step), 11 + pad],
            np.r_[5.5, np.arange(6, 32 + step, step), 32 + pad])


def models(grid):
    coords = [a[:-1] + np.diff(a) / 2 for a in axes(grid)]
    x, y, z = np.meshgrid(*coords, indexing='ij', sparse=True)
    base = .35 * np.sin(.25 * x - 1.75) * np.cos(.2 * z - 3) + .20 * np.sin((y + z - 20) / 3)
    def bump(c):
        return np.exp(-((x-c)**2 + (y-5)**2) / (2 * 1.25**2)) * (
            erf((z-7) / (.45 * math.sqrt(2))) + erf((22.2-z) / (.45 * math.sqrt(2)))) / 2
    yield 'unit', 'unit', np.zeros_like(base)
    yield 'hetero', 'hetero', base
    for side, c in (('I', 2), ('P', 12)):
        for tag, amp in [('weak', 1.25), ('strong', 2)]:
            yield side + '_' + tag, 'unit', math.log(amp) * bump(c)
        if side == 'I':
            yield 'I_decrease', 'unit', math.log(.5) * bump(c)
        yield side + '_hetero', 'hetero', base + math.log(2) * bump(c)
    for i in range(5):
        r2 = ((x - (2 + 2.5*i))/2.2)**2 + ((y-5)/1.1)**2 + ((z-16.43)/2)**2
        yield 'body_' + str(i), 'hetero', base + math.log(2) * np.exp(-r2 / 2)


def reference_sign(xyz, q):
    # Homogeneous Green function, including reflection in the z=5.5 plane.
    a, b, m, n = xyz[q.T]
    def electric(x):
        def src(u):
            return 1 / np.sqrt(((x-u)**2).sum(axis=1))
        return src(a) + src(a * [1, 1, -1] + [0, 0, 11]) - src(b) - src(b * [1, 1, -1] + [0, 0, 11])
    return np.sign(electric(m) - electric(n))


class Tensor:
    """Finite volume constant-conductivity inverse, normalized by dual volumes."""
    def __init__(self, grid, xyz):
        self.axes = axes(grid)
        self.shape = tuple(len(a) for a in self.axes)
        self.ix = tuple(np.searchsorted(a, x) for a, x in zip(self.axes, xyz.T))
        check(all(np.array_equal(a[ix], x) for a, ix, x in zip(self.axes, self.ix, xyz.T)),
              'electrodes do not lie on nodes')
        eigen, basis = [], []
        for a in self.axes:
            h = np.diff(a)
            mass = (np.r_[0., h] + np.r_[h, 0.]) / 2
            main = (np.r_[0., 1/h] + np.r_[1/h, 0.]) / mass
            off = -1 / h / np.sqrt(mass[:-1] * mass[1:])
            w, v = eigh_tridiagonal(main, off)
            check(abs(w[0]) < 1e-10 and w[1] > 0, 'Neumann zero mode')
            w[0] = 0.
            v = v / np.sqrt(mass[:, None])
            v[:, 0] = 1 / np.sqrt(mass.sum())
            eigen.append(w)
            basis.append(v)
        L = eigen[0][:, None, None] + eigen[1][None, :, None] + eigen[2][None, None, :]
        L[0, 0, 0] = np.inf
        self.inverse = 1 / L
        self.basis = basis

    def homogeneous(self, q):
        # Point-to-point Green matrix at all 96 electrodes; no LU or full PDE solve.
        v = [u[ix] for u, ix in zip(self.basis, self.ix)]
        waves = np.einsum('ai,aj,ak->aijk', *v).reshape(len(v[0]), -1)
        waves *= np.sqrt(self.inverse.ravel())
        Z = waves @ waves.T
        a, b, m, n = q.T
        return Z[m, a] + Z[n, b] - Z[m, b] - Z[n, a]

    def apply(self, x):
        def rotate(u, v):
            return np.tensordot(u, v, axes=(0, 0))
        # Each transform moves the leading axis to the trailing position.
        for v in self.basis:
            x = rotate(x, v)
        x *= self.inverse
        for v in self.basis:
            x = rotate(x, v.T)
        return x

    def stiffness(self, sigma):
        # Flux across dual faces: area/length, averaging four adjacent cells.
        g = []
        for i in range(3):
            dx = np.diff(self.axes[i])
            dy = np.diff(self.axes[(i + 1) % 3])
            dz = np.diff(self.axes[(i + 2) % 3])
            val = sigma.transpose(i, (i+1) % 3, (i+2) % 3) / dx[:, None, None]
            val *= dy[None, :, None] * dz[None, None, :] / 4
            out = np.zeros((len(dx), len(dy)+1, len(dz)+1))
            for j, k in product(range(2), repeat=2):
                out[:, j:j+len(dy), k:k+len(dz)] += val
            g.append(out)
        def apply(u):
            result = np.zeros_like(u)
            for i in range(3):
                perm = (i, (i+1) % 3, (i+2) % 3)
                potential = u.transpose(perm)
                target = result.transpose(perm)
                flux = g[i] * (potential[:-1] - potential[1:])
                target[:-1] += flux
                target[1:] -= flux
            return result
        return apply

    def solve(self, operator, a, b):
        # On the quotient by constant potentials; all sources are balanced.
        current = np.zeros(self.shape)
        current[tuple(c[a] for c in self.ix)] = 1.
        current[tuple(c[b] for c in self.ix)] = -1.
        residual = current.copy()
        u = np.zeros(self.shape)
        r0 = 0.
        for it in range(1, 101):
            z = self.apply(residual)
            rho = np.vdot(residual, z)
            search = z if it == 1 else z + (rho / r0) * search
            Ad = operator(search)
            step = rho / np.vdot(search, Ad)
            u += step * search
            residual -= step * Ad
            if np.max(abs(residual)) <= 5.e-13:
                worst = np.max(abs(current - operator(u)))
                check(worst < 1.e-10, 'independent current balance', worst)
                return u[self.ix], it, worst
            r0 = rho
        raise ArithmeticError('PCG iteration limit')


def audit(obj, out):
    diagnostics, selected, mesh = [], [], {}
    subset = [int(pr[idx[0]]) for pr, idx in zip(obj.probes, obj.ranks)] + [int(obj.fit[0])]
    polarity = reference_sign(obj.xyz, obj.q)
    onplane = (obj.xyz[obj.q, 0] == 7).all(axis=1)
    check(onplane.sum() == 776 and (polarity != 0).all(), 'on-plane support')
    for grid in GRIDS:
        data = SOURCE / grid
        tensor = Tensor(grid, obj.xyz)
        fields = {r['state']: r for r in read(data / 'fields.csv')}
        with np.load(data / 'outcomes.npz') as f:
            check(np.array_equal(f['q'], obj.q) and np.array_equal(f['xyz'], obj.xyz), grid, 'geometry')
            check(tuple(f['labels']) == CASES and f['ok'].all(), grid, 'case support')
            mesh[grid] = dict(zip(CASES, f['Y']))
        summary = json.loads((data / 'checks.json').read_text())
        check(len(fields) == 14 and summary['ok'] == 3144 and summary['on_plane'] == 776, grid)
        stored = {}
        for name, base, model in models(grid):
            r = fields[name]
            check(r['reference'] == base and int(r['n_cells']) == model.size and
                  int(r['n_nodes']) == math.prod(tensor.shape), grid, name, 'model dimensions')
            with np.load(data / (name + '.npz')) as f:
                R = f['R']
                dm = np.max(abs(model.ravel() - f['model']))
                check(dm < 1e-13 and np.array_equal(f['q'], obj.q), grid, name, 'model', dm)
                check(np.isfinite(R).all() and np.array_equal(np.sign(R), polarity) and
                      int(r['sign_mismatch']) == 0, grid, name, 'polarity')
                check(float(r['current_res']) == float(f['res']) < 1.e-8 and
                      float(r['reciprocity']) == float(f['rec']) < 1.e-9, grid, name, 'saved residual')
            sigma = np.exp(model)
            check(abs(sigma.min() - float(r['min_sigma'])) < 1e-13 and
                  abs(sigma.max() - float(r['max_sigma'])) < 1e-13, grid, name, 'conductivity extrema')
            stored[name] = R
            result = dict(grid=grid, state=name, reference=base, n_cells=model.size,
                          max_model_delta=dm, saved_current_res=float(r['current_res']),
                          saved_reciprocity=float(r['reciprocity']), n_transfer_checks=0,
                          max_abs_transfer_delta='', max_abs_relative_transfer_delta='',
                          max_pcg_residual='', max_pcg_iterations='', max_log_response_delta='')
            if name == 'unit':
                val = tensor.homogeneous(obj.q)
                delta = val - R
                result.update(n_transfer_checks=len(val), max_abs_transfer_delta=max(abs(delta)),
                              max_abs_relative_transfer_delta=max(abs(delta / R)))
            elif grid == 'fine':
                A = tensor.stiffness(sigma)
                error, relative, balance, iterations = [], [], [], []
                for task, key in zip([*DIRS, 'training'], subset):
                    a, b, m, n = obj.q[key]
                    potential, nsteps, worst = tensor.solve(A, a, b)
                    change = float(potential[m] - potential[n] - R[key])
                    error.append(abs(change))
                    relative.append(abs(change / R[key]))
                    balance.append(worst)
                    iterations.append(nsteps)
                    selected.append(dict(state=name, role=task, canonical_key=key + 1, delta_R=change,
                                         abs_relative_delta_R=relative[-1], current_residual=worst,
                                         pcg_iterations=nsteps))
                result.update(n_transfer_checks=len(error), max_abs_transfer_delta=max(error),
                              max_abs_relative_transfer_delta=max(relative),
                              max_pcg_residual=max(balance), max_pcg_iterations=max(iterations))
            if result['n_transfer_checks']:
                check(result['max_abs_transfer_delta'] < 1e-10 and
                      result['max_abs_relative_transfer_delta'] < 2e-8, grid, name, 'transfer', result)
            if name != 'hetero':
                recalculated = 100 * (np.log(abs(R)) - np.log(abs(stored[base])))
                dy = max(abs(recalculated - mesh[grid][name]))
                check(dy < 1e-10, 'log response', name, dy)
                result['max_log_response_delta'] = dy
            diagnostics.append(result)
            print(grid, name, 'transfer checks:', result['n_transfer_checks'],
                  'max abs:', result['max_abs_transfer_delta'], flush=True)
        for strength in ('weak', 'strong'):
            peak = max(abs(mesh[grid]['I_' + strength][onplane] - mesh[grid]['P_' + strength][onplane]))
            check(abs(peak - summary['mirror'][strength]) < 1e-14 and peak < 1e-6, 'reflected contrast')
        for key, col in [('max_rec', 'reciprocity'), ('max_res', 'current_res')]:
            check(max(float(r[col]) for r in fields.values()) == summary[key], 'saved summary', key)
    rows = read(SOURCE / 'coarsening.csv')
    support = {'all': np.ones(len(obj.q), bool), 'axial': (obj.q < 48).all(axis=1),
               'transverse': (obj.q >= 48).all(axis=1)}
    check(len(rows) == 39, 'grid comparison count')
    for row in rows:
        mask = support[row['subset']]
        f, c = [mesh[g][row['label']][mask] for g in GRIDS]
        d = f - c
        check(int(row['n']) == mask.sum(), 'coarsening support')
        check(abs(abs(f).mean() - float(row['mean_abs_fine'])) < 1e-12 and
              abs(abs(d).mean() - float(row['mean_abs_difference'])) < 1e-12 and
              abs(max(abs(d)) - float(row['max_abs_difference'])) < 1e-12, 'grid MAE')
        if np.any(f):
            check(abs(math.sqrt((d@d)/(f@f)) - float(row['mismatch_rel_l2'])) < 1e-12, 'grid l2')
        else:
            check(not row['mismatch_rel_l2'] and not np.any(c), 'zero control')
    save(out / 'fields.csv', diagnostics)
    save(out / 'pcg_sample.csv', selected)
    report(out / 'forward.json', dict(n_models=len(diagnostics), n_pcgs=len(selected),
        n_unit_checks=sum(t['n_transfer_checks'] for t in diagnostics if t['state']=='unit'),
        n_log_responses=len(CASES)*2*len(obj.q), n_coarsening_rows=len(rows),
        max_transfer_delta=max(t['max_abs_transfer_delta'] for t in diagnostics if t['n_transfer_checks']),
        max_pcg_residual=max(t['current_residual'] for t in selected),
        max_model_delta=max(t['max_model_delta'] for t in diagnostics),
        max_log_response_delta=max(t['max_log_response_delta'] for t in diagnostics if t['state']!='hetero')))
    return mesh
