"""Purged inner tuning for between-survey signed 3-D smooth-change models.

Only the numerical inputs are read from the frozen study. Run using python -B.
"""
from __future__ import annotations
import csv, hashlib, json, os, sys, time
from dataclasses import dataclass
from pathlib import Path
from types import SimpleNamespace

sys.dont_write_bytecode = True
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
            "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np
import scipy
import scipy.linalg as la

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[1] / "ert_stage2"
CENTRES = (3, 4, 5, 9, 10, 11, 12)
TAU, DELTA = 1 / 64., 1.5
GRID = tuple(2.**i for i in range(-14, 5, 2))
FAMILIES = ("smooth", "background", "informed")
LIMIT = float("inf")
KEYFILES = ("ertstudy.py", "dc3d.py", "configs/study.json",
            "data/derived/electrodes.csv", "data/derived/observations.csv",
            "identifiability/basis.csv", "split_audit/pair_folds.csv",
            "wet_controls.py", "run_field.py", "configs/inversion.json")


def need(cond, msg):
    if not cond:
        raise ValueError(msg)


def sha(b):
    return hashlib.sha256(b).hexdigest()


def hashes(src=SOURCE):
    return {name: sha((src / name).read_bytes()) for name in KEYFILES}


def memory_mib():
    if os.name == "nt":
        import ctypes as c
        class PMC(c.Structure):
            _fields_ = [("cb", c.c_uint32), ("faults", c.c_uint32),
                        ("peak", c.c_size_t), ("current", c.c_size_t),
                        ("rest", c.c_size_t * 6)]
        pm = PMC()
        pm.cb = c.sizeof(pm)
        got = c.windll.psapi.GetProcessMemoryInfo(c.c_void_p(-1), c.byref(pm), pm.cb)
        need(got, "cannot read process memory")
        return pm.peak / (1024**2)
    import resource
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024**(2 if sys.platform == "darwin" else 1))


def keys_hash(keys):
    return sha(("\n".join(keys) + "\n").encode())


def label(x):
    return "limit" if x == LIMIT else x


def save_csv(path, records):
    need(len(records), "empty output: " + str(path))
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=tuple(records[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(records)
    with path.open(encoding="utf-8", newline="") as f:
        need(len(list(csv.DictReader(f))) == len(records), "record count " + str(path))


def save_json(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False,
                               default=lambda x: x.tolist()) + "\n", encoding="utf-8")
    json.loads(path.read_text(encoding="utf-8"))


@dataclass(frozen=True)
class Geom:
    keys: np.ndarray
    abmn: np.ndarray
    folds: np.ndarray
    order: np.ndarray
    raw: np.ndarray
    H: np.ndarray
    U: np.ndarray
    W: np.ndarray
    A: np.ndarray
    triangular: np.ndarray


def load(source=SOURCE):
    source = source.resolve()
    tic = time.perf_counter()
    sys.path.insert(0, str(source))
    import ertstudy as es
    need(es.HERE == source and tuple(es.CFG["bracketed"]) == CENTRES, "wrong source")
    p = es.load_pairs()
    lin = es.linear(p)
    need(lin.S.shape == (2347, 257), "unexpected sensitivity shape")
    need(np.array_equal(p.rid[1:], np.broadcast_to(p.rid[1], p.rid[1:].shape)), "row-order drift")
    fold = p.folds["strict_fold"]
    need(len(set(p.keys)) == 2347 and set(fold) == {1, 2, 3, 4, 5}, "unfrozen keys")
    good = {e: lin.ok & p.ok[e-1] & p.ok[e+1] for e in CENTRES}
    common = np.logical_and.reduce(list(good.values()))
    need([good[e].sum() for e in (3, 9)] == [1932, 1947] and common.sum() == 1810,
         "eligibility mismatch")
    need(all(np.all(p.settings[e-1:e+2] == p.settings[e, 0, 0]) for e in CENTRES),
         "setting changes within window")
    basis = es.loadrows("identifiability/basis.csv")
    need([int(r["block0"]) for r in basis] == list(range(257)), "basis ordering")
    U = np.array([[float(r[n]) for n in ("uniform", "shallow_sheet", "screen_gaussian")]
                  for r in basis])
    need(np.array_equal(U[:, 0], np.ones(257)) and
         np.array_equal(U[:, 1], np.r_[np.tile([1., 0., 0., 0.], 64), 0.]) and
         U[-1, 2] == 0 and U[:, 2].max() == 1, "unexpected physical modes")
    H = es.H
    R = la.cholesky(H, lower=False)
    Q, T = la.qr(R @ U, mode="full", pivoting=False)
    W = la.solve_triangular(R, Q)
    # Eliminate any privileged direction from the no-well prior, independently
    # constructing its two-dimensional projector using ONLY the two base modes.
    U2 = U[:, :2]
    K = H @ U2
    P2 = K @ la.solve(U2.T @ H @ U2, K.T, assume_a="pos")
    K3 = H @ W[:, 2]
    orth = np.max(np.abs(W.T @ H @ W - np.eye(257)))
    full = np.max(abs(H @ W @ (H @ W).T - H))
    comp = np.max(abs(H - P2 - (H @ W[:, 2:]) @ (H @ W[:, 2:]).T))
    err = np.max(abs(W[:, :3] @ T[:3] - U))
    residual = U[:, 2] - U2 @ la.solve(U2.T @ H @ U2, K.T @ U[:, 2], assume_a="pos")
    r = H @ residual
    well = np.max(abs(np.outer(r, r)/(residual @ r) - np.outer(K3, K3)))
    need(max(orth, full, comp, err, well) < 1e-10, "metric rotation error")
    signed_error = np.max(abs(lin.S[lin.ok].sum(axis=1) + 1))
    need(signed_error < 2e-7 and np.min(lin.S) < 0 < np.max(lin.S), "invalid signed S")
    x = (p.rid[1, :, 0] - 1285) / 1285
    z = (p.rid[1, :, 1] - 3872) / 1302
    O = np.column_stack((x, z, x*x, z*z, x*z))
    g = Geom(p.keys, p.abmn, fold, O, lin.S, H, U, W, lin.S @ W, T[:3])
    for val in vars(g).values():
        val.flags.writeable = False
    diag = dict(signed_shape=lin.S.shape, signed_min=lin.S.min(), signed_max=lin.S.max(),
                row_sum_error=signed_error, signed_matrix_sha256=sha(lin.S.tobytes()),
                orth_error=orth, precision_error=full, no_well_error=comp,
                basis_error=err, well_projector_error=well,
                n_common=int(common.sum()), common_sha256=keys_hash(g.keys[common]),
                load_seconds=time.perf_counter()-tic, peak_mib_after_load=memory_mib(),
                numpy=np.__version__, scipy=scipy.__version__, python=sys.version)
    return SimpleNamespace(geometry=g, mean=p.mean, good=good, common=common,
                           diag=diag, source=source)


def split(g, eligible, k):
    """Inner indices are local to the packed training vector, never raw labels."""
    outer_blind = np.unique(g.abmn[g.folds == k])
    train_geom = ~np.isin(g.abmn, outer_blind).any(1)
    tr = np.flatnonzero(train_geom & eligible)
    te = np.flatnonzero((g.folds == k) & eligible)
    need(len(tr) > 0 and len(te) > 0 and not np.intersect1d(g.abmn[tr], outer_blind).size,
         "outer overlap")
    local = np.zeros(len(tr), int)
    inner = {}
    for j in range(1, 6):
        if j == k:
            continue
        blind = np.unique(g.abmn[train_geom & (g.folds == j)])
        train = np.flatnonzero(~np.isin(g.abmn[tr], blind).any(1))
        val = np.flatnonzero(g.folds[tr] == j)
        need(min(len(train), len(val)) > 0 and not np.intersect1d(g.abmn[tr[train]], blind).size
             and not np.intersect1d(train, val).size, "inner split failure")
        local[val] += 1
        inner[j] = (train, val)
    need(np.all(local == 1) and len(inner) == 4, "inner coverage")
    return tr, te, inner


def features(g, train, test):
    active = np.unique(g.abmn[train])
    need(not np.intersect1d(active, g.abmn[test]).size, "shared electrode")
    indices = np.r_[train, test]
    z = np.zeros((len(indices), 96), dtype=float)
    z[np.arange(len(z))[:, None], g.abmn[indices]] = .25
    E = z[:, active] @ la.helmert(len(active)).T
    O = g.order[indices] - g.order[train].mean(0)
    need(not E[len(train):].any() and abs(O[:len(train)].mean(0)).max() < 1e-12,
         "unseen electrode gain or order leakage")
    N = np.column_stack((O, E))
    P = np.r_[np.full(5, 3.), np.full(len(active)-1, 1.2)]
    return N[:len(train)], N[len(train):], P


def coeffs(family, lam):
    if lam == LIMIT:
        need(family in ("background", "informed"), "unknown reduced limit")
        return np.full(2 if family == "background" else 3, TAU)
    need(family in FAMILIES and lam in GRID, "invalid tuning option")
    p = np.full(257, lam)
    if family != "smooth":
        p[:2] = TAU
    if family == "informed":
        p[2] = lam * TAU / (lam + TAU)
    return p


def maxnorm(x):
    return float(np.max(abs(x)))


class Fit:
    """One split, one physical dimension. No validation labels enter this object."""
    def __init__(self, g, train, test, y, nf, d):
        ntrain, ntest, pn = nf
        self.X = np.column_stack((g.A[train, :d], ntrain))
        self.T = np.column_stack((g.A[test, :d], ntest))
        self.pn, self.d, self.y = pn, d, y
        need(y.shape == (len(train),) and np.isfinite(y).all(), "training target")
        self.gram = self.X.T @ self.X
        self.rhs = self.X.T @ y
        # Transform the gradient back to physical coordinates as a second check.
        self.orig = g.H @ g.W if d == 257 else g.triangular[:d, :d].T
        initial = self.X.T @ np.clip(y, -DELTA, DELTA)
        self.scale = max(1., maxnorm(initial))
        self.rawscale = max(1., self.rawnorm(initial))

    def rawnorm(self, v):
        return max(maxnorm(v[self.d:]), maxnorm(self.orig @ v[:self.d]))

    def solve(self, pp):
        X, y = self.X, self.y
        reg = np.r_[pp, self.pn]
        need(len(pp) == self.d and min(reg) > 0, "bad precision")
        def objective(b):
            u = abs(X @ b - y)
            t = np.minimum(u, DELTA)
            return t @ (u - .5*t) + .5 * b @ (reg * b)
        eye = np.diag_indices_from(self.gram)
        normal = self.gram.copy()
        normal[eye] += reg
        b = la.solve(normal, self.rhs, assume_a="pos", check_finite=False)
        for step in range(151):
            res = X @ b - y
            grad = X.T @ np.clip(res, -DELTA, DELTA) + reg*b
            rel, raw = maxnorm(grad) / self.scale, self.rawnorm(grad) / self.rawscale
            if max(rel, raw) < 1e-9:
                pred = self.T @ b
                need(np.isfinite(pred).all(), "non-finite prediction")
                return pred, dict(steps=step, grad=rel, grad_physical=raw,
                                  tail=int(np.sum(abs(res) > DELTA)),
                                  n_physical=self.d, objective=float(objective(b)),
                                  penalty=float(.5*b @ (reg*b)))
            core = abs(res) < DELTA
            if core.sum() * 2 > len(y):
                tails = X[~core]
                Hess = normal - tails.T @ tails
            else:
                q = X[core]
                Hess = q.T @ q
                Hess[eye] += reg
            move = la.solve(Hess, -grad, assume_a="pos", check_finite=False)
            slope = grad @ move
            value = objective(b)
            for j in range(42):
                scale = 2.**(-j)
                trial = b + scale * move
                if objective(trial) <= value + 1.e-4 * scale * slope + 1.e-13 * max(1., abs(value)):
                    b = trial
                    break
            else:
                raise ArithmeticError("Newton backtracking failed")
        raise ArithmeticError("Newton did not reach both stationarity criteria")


def score(y, pred):
    err = abs(y - pred)
    need(y.shape == pred.shape and np.isfinite(err).all(), "bad score")
    return dict(mdae=float(np.median(err)), mae=float(np.mean(err)),
                rmse=float(np.mean(err*err)**.5), p90=float(np.quantile(err, .9)))


def sizes(g, tr, te):
    return dict(n_train=len(tr), n_test=len(te), n_active=len(np.unique(g.abmn[tr])),
                n_shared=len(np.intersect1d(g.abmn[tr], g.abmn[te])),
                train_hash=keys_hash(g.keys[tr]), test_hash=keys_hash(g.keys[te]))


def options(family):
    return GRID if family == "smooth" else GRID + (LIMIT,)


def nested(g, tr, te, inner, ytrain):
    """Fit and tune without an argument for the outer test outcomes."""
    need(len(ytrain) == len(tr), "unpacked outer labels")
    path, tuning, chosen = [], [], {}
    for j, (i, v) in inner.items():
        it, iv = tr[i], tr[v]
        support = sizes(g, it, iv)
        feat = features(g, it, iv)
        solvers = {d: Fit(g, it, iv, ytrain[i], feat, d) for d in (2, 3, 257)}
        for family in FAMILIES:
            for lam in options(family):
                pp = coeffs(family, lam)
                pred, info = solvers[len(pp)].solve(pp)
                path.append(dict(inner=j, model=family, lam=label(lam), **support,
                                 **info, **score(ytrain[v], pred)))
    need(len(path) == 4*(len(GRID)*3+2), "incomplete search")
    for family in FAMILIES:
        losses = {}
        for lam in options(family):
            records = [r for r in path if r["model"] == family and r["lam"] == label(lam)]
            need(len(records) == 4, "missing validation fold")
            losses[lam] = float(np.mean([r["mdae"] for r in records]))
        target = min(losses.values())
        win = max(l for l, val in losses.items() if val <= target + 1e-10)
        chosen[family] = win
        for l, value in losses.items():
            tuning.append(dict(model=family, lam=label(l), inner_mean_mdae=value,
                               selected=int(l == win), on_grid_edge=int(l in (GRID[0], GRID[-1])),
                               reduced_limit=int(l == LIMIT)))
    outer_feat = features(g, tr, te)
    fitted = {d: Fit(g, tr, te, ytrain, outer_feat, d) for d in (2, 3, 257)}
    jobs = {"base": ("background", LIMIT), "well": ("informed", LIMIT),
            **{m: (m, chosen[m]) for m in FAMILIES},
            "matched": ("informed", chosen["background"])}
    held, fits = {}, []
    for name, (family, lam) in jobs.items():
        pp = coeffs(family, lam)
        held[name], diag = fitted[len(pp)].solve(pp)
        fits.append(dict(model=name, lam=label(lam), **diag))
    return path, tuning, fits, held


def check_direct(g, tr, te, ytrain, fits, held):
    """Re-solve selected models using unrotated physical coordinates and penalties."""
    from wet_controls import huber, DELTA as delta, RIDGE as reg
    need(delta == DELTA and TAU == reg, "priors changed")
    ntr, nte, pn = features(g, tr, te)
    K = g.H @ g.U[:, :2]
    P2 = K @ la.solve(g.U[:, :2].T @ K, K.T, assume_a="pos")
    R = (g.H - P2) @ g.U[:, 2]
    P3 = np.outer(R, R) / (g.U[:, 2] @ R)
    out = {}
    for row in fits:
        m, lam, d = row["model"], row["lam"], row["n_physical"]
        if d < 257:
            A = g.raw @ g.U[:, :d]
            P = TAU * g.U[:, :d].T @ g.H @ g.U[:, :d]
        else:
            A = g.raw
            P = lam*g.H
            if m != "smooth":
                P = P + (TAU-lam)*P2
            if m in ("informed", "matched"):
                P = P + (lam*TAU/(lam+TAU)-lam)*P3
        coef, info = huber(np.column_stack((A[tr], ntr)), ytrain, la.block_diag(P, np.diag(pn)))
        error = maxnorm(np.column_stack((A[te], nte)) @ coef - held[m])
        need(error < 1e-5 and info["relative_grad_inf"] < 1e-8, "direct-coordinate mismatch")
        out[m] = error
    return out
