"""3-D surface DC resistivity by a conservative vertex-centred finite volume scheme.

SI units; depth is positive downward. Arrays of cells are C-ordered (z fastest).
Only NumPy and SciPy are required.  See docs/dc3d.md for equations and tests.
"""
from __future__ import annotations

from functools import cached_property
from time import perf_counter

import numpy as np
from scipy import sparse as sp
from scipy.sparse.linalg import splu


def _surface(electrodes):
    p = np.array(electrodes, dtype=float, copy=True)
    if p.ndim != 2 or p.shape[1] not in (2, 3) or p.shape[0] < 4 or not np.isfinite(p).all():
        raise ValueError("Expected at least four finite xy or xyz electrode coordinates")
    if p.shape[1] == 3 and np.any(np.abs(p[:, 2]) > 1e-9):
        raise ValueError("Only a flat surface z=0 is supported")
    if np.unique(p[:, :2], axis=0).shape[0] != p.shape[0]:
        raise ValueError("Physical electrode locations must be distinct")
    return p[:, :2]


def make_grid(electrodes, h=0.8, pad=12.0, growth=1.6, *, hz=None, zgrowth=1.35):
    """Return x, y, z node coordinates (m). pad is a minimum length, not a cell count.

    The horizontal uniform core covers all electrodes plus >=1 cell on each side.
    Exterior cell widths grow geometrically. Vertical layers start at hz (default
    0.5*h) and grow at zgrowth until at least pad metres depth.
    """
    p = _surface(electrodes)
    hz = h * 0.5 if hz is None else hz
    if not np.isfinite([h, pad, growth, hz, zgrowth]).all() or min(h, hz, pad) <= 0:
        raise ValueError("h, hz and pad must be finite positive lengths")
    if growth < 1 or zgrowth < 1:
        raise ValueError("Growth factors must be >=1")

    def offsets(start, ratio):
        if ratio == 1.0:
            count = int(np.ceil(pad / start))
        else:
            count = int(np.ceil(np.log1p(pad * (ratio - 1) / start) / np.log(ratio)))
        return np.cumsum(start * ratio ** np.arange(count))

    tail = offsets(h * growth, growth)
    axes = []
    for vals in p.T:
        nc = int(np.ceil(np.ptp(vals) / h)) + 2
        core = (vals.min() + vals.max()) * 0.5 + h * (np.arange(nc + 1) - nc / 2)
        axes.append(np.r_[core[0] - tail[::-1], core, core[-1] + tail])
    return (*axes, np.r_[0.0, offsets(hz, zgrowth)])


def _quad(abmn, ne):
    q = np.asarray(abmn)
    if q.ndim != 2 or q.shape[1] != 4 or not len(q) or not np.issubdtype(q.dtype, np.integer):
        raise ValueError("abmn must be a nonempty integer array of shape (nd,4)")
    if q.min() < 0 or q.max() >= ne:
        raise IndexError("Use zero-based ABMN indices, not acquisition IDs")
    if (np.diff(np.sort(q, axis=1), axis=1) == 0).any():
        raise ValueError("Four distinct electrodes required per quadrupole")
    return q.astype(np.intp, copy=True)


def halfspace_resistance(electrodes, abmn, rho=1.0):
    """Signed homogeneous half-space transfer resistance (ohm), source +A,-B; V_M-V_N."""
    p = _surface(electrodes)
    q = _quad(abmn, len(p))
    if not np.isfinite(rho) or rho <= 0:
        raise ValueError("A finite positive scalar resistivity is required")
    a, b, m, n = p[q.T]
    def invdist(x, y):
        return 1.0 / np.linalg.norm(x - y, axis=1)
    return (rho / (2 * np.pi)) * ((invdist(a, m) - invdist(b, m))
                                  - (invdist(a, n) - invdist(b, n)))


def _operators(nodes, volumes):
    """D = oriented nodal differences; G @ sigma = edge conductances.

    Every cell contributes [volume/(4*length**2)] * sigma to each of its 12 edges.
    """
    nn = tuple(map(len, nodes))
    ids = np.arange(np.prod(nn), dtype=np.int32).reshape(nn)
    nc = volumes.size
    ends, edge_lists, weights = [], [], []
    start = 0
    for axis in range(3):
        left, right = [slice(None)] * 3, [slice(None)] * 3
        left[axis], right[axis] = slice(None, -1), slice(1, None)
        ends.append(np.column_stack((ids[tuple(left)].ravel(), ids[tuple(right)].ravel())))
        edges = np.arange(start, start + len(ends[-1]), dtype=np.int32).reshape(ids[tuple(left)].shape)
        start += edges.size
        others = [i for i in range(3) if i != axis]
        for k, l in [(0, 0), (0, 1), (1, 0), (1, 1)]:
            sl = [slice(None)] * 3
            sl[others[0]], sl[others[1]] = slice(k, None if k else -1), slice(l, None if l else -1)
            edge_lists.append(edges[tuple(sl)].ravel())
        shape = [1, 1, 1]
        shape[axis] = -1
        value = volumes / (4 * np.diff(nodes[axis]).reshape(shape) ** 2)
        weights.extend([value.ravel()] * 4)
    D = sp.csr_matrix((np.tile([-1., 1.], start), np.vstack(ends).ravel(),
                       np.arange(0, 2 * start + 1, 2, dtype=np.int32)), shape=(start, ids.size))
    G = sp.coo_matrix((np.concatenate(weights),
                       (np.concatenate(edge_lists), np.tile(np.arange(nc, dtype=np.int32), 12))),
                      shape=(start, nc)).tocsr()
    return D, G


def _projection(nodes, p):
    """Bilinear interpolation on the surface. Its transpose injects current."""
    i, j = [], []
    for axis, coord in zip(nodes[:2], p.T):
        if np.any(coord < axis[0]) or np.any(coord > axis[-1]):
            raise ValueError("Electrode outside mesh footprint")
        idx = np.clip(np.searchsorted(axis, coord, side="right") - 1, 0, len(axis) - 2)
        i.append(idx)
        j.append((coord - axis[idx]) / (axis[idx + 1] - axis[idx]))
    nx, ny, nz = map(len, nodes)
    ix, iy = i
    tx, ty = j
    offsets = nz * np.array([0, ny, 1, ny + 1])
    idxs = nz * (ix * ny + iy)[:, None] + offsets
    weights = np.column_stack(((1 - tx) * (1 - ty), tx * (1 - ty), (1 - tx) * ty, tx * ty))
    P = sp.csr_matrix((weights.ravel(), idxs.ravel(), np.arange(0, 4 * len(p) + 1, 4)),
                      shape=(len(p), nx * ny * nz))
    P.eliminate_zeros()
    return P


def _dipoles(pos, neg, ne):
    return sp.coo_matrix((np.tile([1., -1.], len(pos)),
                          (np.repeat(np.arange(len(pos)), 2), np.column_stack((pos, neg)).ravel())),
                         shape=(len(pos), ne)).tocsr()


class DC3D:
    """Fixed geometry, reusable forward, Jacobian, tangent and adjoint operators.

    For modest meshes; a sparse LU and fields for the last model are retained.
    Pass ln(conductivity in S/m) as a flat cell vector. Geometry is immutable in use.
    """

    def __init__(self, x, y, z, electrodes, abmn, *, block=64, rhs_block=12):
        self.nodes = tuple(np.array(a, dtype=float, copy=True) for a in [x, y, z])
        for axis in self.nodes:
            if axis.ndim != 1 or len(axis) < 2 or not np.isfinite(axis).all() or not np.all(np.diff(axis) > 0):
                raise ValueError("Each grid axis must be finite and strictly increasing")
        if self.nodes[2][0] != 0:
            raise ValueError("Depth nodes must start at 0 m")
        if block < 1 or rhs_block < 1:
            raise ValueError("Block sizes must be positive")
        self.block, self.rhs_block = int(block), int(rhs_block)
        self.shape = tuple(len(a) - 1 for a in self.nodes)
        self.ncell = int(np.prod(self.shape))
        mids = [0.5 * (a[:-1] + a[1:]) for a in self.nodes]
        self.centers = np.stack(np.meshgrid(*mids, indexing="ij"), axis=-1).reshape(-1, 3)
        w = [np.diff(a) for a in self.nodes]
        vol = w[0][:, None, None] * w[1][None, :, None] * w[2][None, None, :]
        self.volumes = vol.ravel()
        self.electrodes = _surface(electrodes)
        self.ne = len(self.electrodes)
        self.abmn = _quad(abmn, self.ne)
        self.nd = len(self.abmn)
        self.halfspace = halfspace_resistance(self.electrodes, self.abmn)
        self.D, self.G = _operators(self.nodes, vol)
        self.nnode = self.D.shape[1]
        self.P = _projection(self.nodes, self.electrodes)
        self._D = self.D[:, :-1].tocsr()  # remove a single remote corner as voltage gauge
        self._P = self.P[:, :-1].tocsr()
        self._Q = (_dipoles(np.arange(self.ne - 1), np.full(self.ne - 1, self.ne - 1), self.ne) @ self._P).T.tocsc()
        a, b, m, n = self.abmn.T
        self._src = _dipoles(a, b, self.ne)
        self._rec = _dipoles(m, n, self.ne)
        self._state = None
        self.timings = {}
        self.n_factor = 0

    def _solve(self, lu, rhs):
        U = np.empty(rhs.shape, order="F")
        for first in range(0, rhs.shape[1], self.rhs_block):
            sl = slice(first, first + self.rhs_block)
            b = rhs[:, sl]
            U[:, sl] = lu.solve(b.toarray(order="F") if sp.issparse(b) else np.asfortranarray(b))
        return U

    def _read(self, U):
        Z = np.zeros((self.ne, self.ne))
        Z[:, :-1] = self._P @ U
        a, b, m, n = self.abmn.T
        return (Z[m, a] - Z[m, b]) - (Z[n, a] - Z[n, b])

    def _fields(self, m):
        model = np.asarray(m, dtype=float)
        if model.shape != (self.ncell,) or not np.isfinite(model).all():
            raise ValueError(f"Expected a finite log-conductivity vector of length {self.ncell}")
        if self._state is not None and np.array_equal(model, self._state["m"]):
            return self._state
        with np.errstate(over="raise", under="ignore"):
            sigma = np.exp(model)
        if np.any(sigma <= 0):
            raise ValueError("Exponential of supplied model underflowed")
        self._state = None
        t0 = perf_counter()
        g = self.G @ sigma
        A = (self._D.T @ self._D.multiply(g[:, None])).tocsc()
        A.sort_indices()
        t1 = perf_counter()
        lu = splu(A, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0,
                  options={"SymmetricMode": True})
        self.n_factor += 1
        t2 = perf_counter()
        U = self._solve(lu, self._Q)
        R = self._read(U)
        t3 = perf_counter()
        self.timings = {"assemble_s": t1 - t0, "factor_s": t2 - t1, "solve_s": t3 - t2}
        self._state = dict(m=model.copy(), sigma=sigma, g=g, lu=lu, U=U, R=R)
        return self._state

    def _edges(self, state):
        if "E" not in state:
            E = np.empty((self.ne, self._D.shape[0]))
            E[:-1] = (self._D @ state["U"]).T
            E[-1] = 0.0
            state["E"] = E
        return state["E"]

    @cached_property
    def unit_raw(self):
        return self._fields(np.zeros(self.ncell))["R"].copy()

    @cached_property
    def _ratio(self):
        r = np.full(self.nd, np.nan)
        np.divide(self.halfspace, self.unit_raw, out=r, where=self.unit_raw != 0)
        return r

    @cached_property
    def correction_ok(self):
        return np.isfinite(self._ratio) & (self._ratio >= 0.2) & (self._ratio <= 5.0)

    @cached_property
    def correction(self):
        """Fixed geometric correction. Unsafe rows retain the raw value; inspect correction_ok."""
        return np.where(self.correction_ok, self._ratio, 1.0)

    def _scale(self, corrected):
        return self.correction if corrected else np.ones(self.nd)

    def _gram_jacobian(self, E, proj, scale):
        """Weighted electrode Gram matrices, efficient for sparse parameter support."""
        a, b, m, n = self.abmn.T
        J = np.zeros((self.nd, proj.shape[0]), order="F")
        # Reorder once: gather contiguous electrode vectors for one support at a time.
        edges = np.ascontiguousarray(E.T)
        for k in range(proj.shape[0]):
            lo, hi = proj.indptr[k:k + 2]
            if hi == lo:
                continue
            gram = np.zeros((self.ne, self.ne))
            for start in range(lo, hi, 2048):
                sl = slice(start, min(hi, start + 2048))
                local = edges[proj.indices[sl]]
                gram += local.T @ (proj.data[sl, None] * local)
            J[:, k] = -scale * ((gram[a, m] - gram[a, n]) - (gram[b, m] - gram[b, n]))
        return J

    def forward(self, m, jac=False, basis=None, corrected=True):
        """Signed R [ohm], or (R, dR/dln(sigma) @ basis). basis=None means identity."""
        if basis is not None and not jac:
            raise ValueError("basis requires jac=True")
        scale = self._scale(corrected)
        s = self._fields(m)
        R = s["R"] * scale
        if not jac:
            return R
        t0 = perf_counter()
        E = self._edges(s)
        B = basis
        if B is not None:
            if not sp.issparse(B):
                B = np.asarray(B, dtype=float)
            if B.ndim != 2 or B.shape[0] != self.ncell:
                raise ValueError("basis must be a (ncell,nparameters) matrix")
        if sp.issparse(B):
            proj = (self.G @ B.tocsr().multiply(s["sigma"][:, None])).T.tocsr()
            if self.nd >= max(128, self.ne) and self.ne <= 192:
                J = self._gram_jacobian(E, proj, scale)
                self.timings["jac_s"] = perf_counter() - t0
                return R, J
        else:
            proj = self.G.T
        J = np.empty((self.nd, self.ncell if B is None else B.shape[1]))
        block = max(1, min(self.block, (24 * 1024**2) // (8 * E.shape[1])))
        for k in range(0, self.nd, block):
            sl = slice(k, k + block)
            a, b, m1, n = self.abmn[sl].T
            tmp = E[a] - E[b]
            tmp *= E[m1] - E[n]
            j = (proj @ tmp.T).T
            if not sp.issparse(B):
                j *= s["sigma"]
                if B is not None:
                    j = j @ B
            J[sl] = -scale[sl, None] * j
        self.timings["jac_s"] = perf_counter() - t0
        return R, J

    def jvp(self, m, v, corrected=True):
        """Independent tangent PDE solve dR/dln(sigma) @ v, without explicit J."""
        scale = self._scale(corrected)
        s = self._fields(m)
        v = np.asarray(v, dtype=float)
        if v.shape != (self.ncell,) or not np.isfinite(v).all():
            raise ValueError("v must be a finite cell vector")
        dg = self.G @ (s["sigma"] * v)
        rhs = -(self._D.T @ (dg[:, None] * (self._D @ s["U"])))
        return scale * self._read(self._solve(s["lu"], rhs))

    def vjp(self, m, w, corrected=True):
        """Independent electrode-matrix contraction dR/dln(sigma).T @ w."""
        scale = self._scale(corrected)
        s = self._fields(m)
        w = np.asarray(w, dtype=float)
        if w.shape != (self.nd,) or not np.isfinite(w).all():
            raise ValueError("w must be a finite data vector")
        E = self._edges(s)
        W = self._src.T @ self._rec.multiply((w * scale)[:, None])
        prod = np.einsum("ij,ij->j", E, W @ E)
        return -s["sigma"] * (self.G.T @ prod)

    def conservation(self, m):
        """Check all equations, including the omitted gauge row, for the unit dipoles."""
        s = self._fields(m)
        Q = np.vstack((self._Q.toarray(), np.zeros((1, self.ne - 1))))
        err = self.D.T @ (s["g"][:, None] * (self._D @ s["U"])) - Q
        return {"max_injected_imbalance_A": float(np.max(np.abs(Q.sum(axis=0)))),
                "max_full_equation_residual_A": float(np.max(np.abs(err))),
                "max_gauge_residual_A": float(np.max(np.abs(err[-1])))}

