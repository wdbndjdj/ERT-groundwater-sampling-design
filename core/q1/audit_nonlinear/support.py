"""Shared utilities for the independent nonlinear audit; no production imports."""
import os
for name in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS',
             'NUMEXPR_NUM_THREADS', 'BLIS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ[name] = '1'
import csv
import hashlib
import json
import math
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from scipy.special import erf

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
SOURCE = ROOT / 'decision/sources'
SIM = ROOT / 'decision/simulation'
MODES = ('clean', 'independent_1', 'independent_3', 'electrode_and_drift')
DIRS = ('shallow_to_deep', 'deep_to_shallow', 'west_to_east', 'east_to_west')
BUDGETS = ('1', '4', '12', '32', 'all')
TAGS = ('B', 'I', 'mid', 'P', 'choice', 'uniform', 'best_endpoint')
CASES = ('unit', 'I_weak', 'I_strong', 'P_weak', 'P_strong', 'I_decrease',
         'I_hetero', 'P_hetero', 'body_0', 'body_1', 'body_2', 'body_3', 'body_4')
GRIDS = ('fine', 'coarse')


def check(ok, *message):
    if not ok:
        raise ValueError(message)


def read(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def save(path, rows):
    with path.open('w', encoding='utf8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    check(len(read(path)) == len(rows), 'readback', path)


def report(path, data):
    text = json.dumps(data, indent=2, sort_keys=True, allow_nan=False, default=lambda x: x.item()) + '\n'
    path.write_text(text, encoding='utf8', newline='\n')
    check(path.read_text(encoding='utf8') == text, 'report readback', path)


def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def snapshot():
    files = [ROOT / name for name in ('protocols/06_nonlinear.md', 'protocols/06.sha256',
             'decision/nonlinear.py', 'decision/simulate.py', 'decision/probe.py',
             'cape/operators/primary.npz', 'cape/eligibility/keys.csv',
             'external_na/derived/geometry.csv', 'cape/cape_data.py', 'cape/operator_cape.py',
             'challenge/common.py', 'physics/buried.py', 'physics/spectral.py',
             '../ert_stage2/wet_controls.py', '../ert_stage2/configs/inversion.json',
             '../ert_stage2/dc3d.py')]
    for p in (SOURCE, SIM):
        files.extend(f for f in p.rglob('*') if f.suffix in ('.csv', '.json', '.npz'))
    original = {p.relative_to(ROOT).as_posix(): sha(p) for p in sorted(files)}
    check(original['protocols/06_nonlinear.md'] == (ROOT / 'protocols/06.sha256').read_text().split()[0],
          'protocol hash')
    return original


def basis():
    # Reintegrate the smooth screen functions by Gaussian quadrature, rather
    # than the archived analytic antiderivatives. Last block is the exterior.
    abscissa, weights = np.polynomial.legendre.leggauss(48)
    def avg(a, h, n, fun):
        x = a + h * (np.arange(n)[:, None] + (abscissa + 1) / 2)
        return fun(x) @ (weights / 2)
    X = lambda center: avg(-1, 2, 8, lambda x: np.exp(-0.5 * ((x - center) / 1.25)**2))
    y = avg(-1, 2, 6, lambda x: np.exp(-0.5 * ((x - 5) / 1.25)**2))
    z = avg(6, 4, 6, lambda x: (erf((x - 7) / (.45 * math.sqrt(2))) -
                                  erf((x - 22.2) / (.45 * math.sqrt(2)))) / 2)
    loc = np.stack([np.kron(np.kron(X(c), y), z) for c in (2, 12)], axis=1)
    U = np.column_stack((np.ones(289), np.r_[np.tile(z, 48), 0.]))
    G = np.vstack((loc, [0., 0.]))
    return U, G


def geometry():
    with np.load(ROOT / 'cape/operators/primary.npz') as f:
        q, xyz, S, ok = [f[k] for k in ('q', 'xyz', 'S', 'ok')]
    rows = read(ROOT / 'cape/eligibility/keys.csv')
    check(len(rows) == 3144 and xyz.shape == (96, 3) and q.shape == (3144, 4), 'array layout')
    check(all(int(r['key_id']) == i + 1 and int(r['machine']) == int(ok[i])
              for i, r in enumerate(rows)), 'operator eligibility')
    common = np.array([int(r['common']) for r in rows], dtype=bool)
    use = common & ok
    check(use.sum() == 3063 and (np.diff(np.sort(q, axis=1), axis=1) > 0).all(), 'canonical support')
    chronology = [[[], []] for r in rows]
    for i, row in enumerate(read(ROOT / 'external_na/derived/geometry.csv')):
        k = int(row['key_id']) - 1
        check(int(row['row_id']) == i + 1 and
              list(q[k] + 1) == [int(row['key_' + c]) for c in 'abmn'], 'geometry key', i)
        chronology[k][int(row['direction']) > 0].append(i)
    check(all(len(a) == len(b) > 0 for a, b in chronology), 'reciprocal pairs')
    x, y = np.array([sorted((sum(a) / len(a), sum(b) / len(b))) for a, b in chronology]).T * 2 / 7199 - 1
    order = np.column_stack((x, y, x*x, y*y, x*y))
    xx, zz = xyz[q, 0], xyz[q, 2]
    left = np.all(q < 24, axis=1)
    right = np.all((q >= 24) & (q < 48), axis=1)
    cross = (q < 48).all(axis=1) & ~left & ~right
    fit = np.flatnonzero(use & (q >= 48).all(axis=1))
    mask = (cross & (zz <= 18).all(axis=1), cross & (zz >= 19).all(axis=1), left, right)
    probes = [np.flatnonzero(use & m) for m in mask]
    check(len(fit) == 753 and [len(p) for p in probes] == [89, 74, 179, 185], 'probe/test groups')
    check((xx[fit] == 7).all(), 'training plane')
    for j, pr in enumerate(probes):
        check(not np.intersect1d(q[pr], q[probes[j ^ 1]]).size and
              not np.intersect1d(q[pr], q[fit]).size, 'disjoint contacts')
    U, G = basis()
    J = S @ G
    check(np.max(abs(J[fit, 0] - J[fit, 1])) < 1e-10, 'linear reflection')
    score = abs(J[:, 0] - J[:, 1])
    ranks = [np.argsort(-np.round(score[p], 12), kind='stable') for p in probes]
    return SimpleNamespace(q=q, xyz=xyz, use=use, fit=fit, probes=probes, ranks=ranks,
                           U=U, G=G, J=J, X=S @ U, order=order)


def perms(obj):
    out = []
    for j, pr in enumerate(obj.probes):
        gen = np.random.Generator(np.random.PCG64(764918 + j))
        out.append(np.array([gen.permutation(len(pr)) for _ in range(1024)]))
    return out
