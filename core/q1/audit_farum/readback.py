"""Reconstruct Farum rows, line identity, registration, numerical screening and splits.

The only source inputs are selected_tx2.zip, inputs.csv, marker_pixels.csv and the
two saved operators. No derived field or fit tables enter any decision.
"""
from __future__ import annotations

import csv
import hashlib
import io
import zipfile
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.spatial.distance import cdist

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / 'external_eu' / 'farum'
OPER = HERE.parent / 'farum_test' / 'operators'
LINES = {'TZ': (6, 7, 8, 9), 'NS': (2, 5, 7), 'DS': (1, 2, 3, 4)}
ROUNDS = (3, 4, 8, 9)


def verify(condition, message):
    if not condition:
        raise ValueError(message)


def records(path):
    with path.open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))


def save(path, rows):
    rows = list(rows)
    verify(len(rows) > 0, f'Empty output: {path}')
    with path.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def indices_sha(ids):
    return hashlib.sha256(np.asarray(ids, dtype='<i8').tobytes(order='C')).hexdigest()


def maxabs(a):
    return float(np.abs(a).max(initial=0.))


@dataclass(frozen=True)
class Obs:
    row: int
    res: float
    rho: float
    flip_mn: bool

    @property
    def window(self):
        return 1 <= self.rho <= 1000


def electrode_data(folder):
    """Build transect holes from R3 profile order; sort unique measured depths."""
    files = records(folder/'inputs.csv')
    raw = {}
    point_sets = []
    collars = {}
    with zipfile.ZipFile(folder/'selected_tx2.zip') as z:
        verify(len(files) == len(z.namelist()) == 21, 'Input manifest size')
        for f in files:
            part = z.read(f['member'])
            verify(hashlib.sha256(part).hexdigest() == f['sha256'], f['member'])
            verify(len(part) == int(f['bytes']), f['member'] + ' length')
            # The first physical line is blank or a labelled header in each member.
            v = np.loadtxt(io.BytesIO(part), skiprows=1, usecols=range(24))
            line, rnd = f['line'], int(f['round'])
            verify(np.isfinite(v).all(), f'Invalid numeric DC fields {line} {rnd}')
            verify(np.array_equal(v[:, 23] == 0,
                                  (v[:, 21] >= 1) & (v[:, 21] <= 1000)), 'ResFlag')
            # Resolve axis reversal and encode each electrode in integer millimetres.
            xy = np.sort(v[:, 8:16].reshape(-1, 2, 4), axis=1).transpose(0, 2, 1)
            xyz = np.concatenate([xy, -v[:, 4:8, None]], axis=2)
            key = np.rint(1000*xyz).astype(np.int64)
            verify(maxabs(xyz - key/1000) < 1e-8, 'Sub-millimetre rounding')
            verify((xyz[:, :, 2] > 0).all(), 'Nonpositive depth')
            raw[line, rnd] = key, v[:, 20:22].copy()
            point_sets.append(np.unique(key.reshape(-1, 3), axis=0))
            if rnd == 3:
                by_distance = np.unique(
                    np.column_stack((v[:, :4].ravel(), key[:, :, :2].reshape(-1, 2))), axis=0)
                for h, item in zip(LINES[line], by_distance, strict=True):
                    point = tuple(map(int, item[1:]))
                    verify(collars.setdefault(h, point) == point, 'Conflicting collar')
    verify(len(collars) == len(set(collars.values())) == 9, 'Unique holes')
    origin = np.array([*collars[7], 0])
    all_rows = np.unique(np.concatenate(point_sets), axis=0)
    order = []
    for hole in range(1, 10):
        subset = all_rows[(all_rows[:, :2] == collars[hole]).all(axis=1)]
        verify(len(subset) == 32 and (np.diff(subset[:, 2]) > 0).all(), 'Depth order')
        order.extend(subset)
    verify(len(order) == len(all_rows), 'Unassigned electrodes')
    reverse = {tuple(x): i+1 for i, x in enumerate(order)}
    coords = (np.asarray(order) - origin) / 1000
    table = {}
    off_line = []
    # Other rounds have supplied geometry above but do not supply any response.
    for (line, rnd), (key, dc) in raw.items():
        if rnd not in (1, *ROUNDS):
            continue
        per_round = {}
        for row, (loc, (r, rho)) in enumerate(zip(key, dc, strict=True), start=2):
            a, b, m, n = (reverse[tuple(p)] for p in loc)
            verify(len({a,b,m,n}) == 4, 'Repeated electrode')
            holes = {(k-1)//32 + 1 for k in (a, b, m, n)}
            if not holes.issubset(LINES[line]):
                off_line.append((line, rnd, tuple(sorted(holes))))
                continue
            q = min(a,b), max(a,b), min(m,n), max(m,n)
            verify(q not in per_round, f'Duplicate canonical key {line}, R{rnd}: {q}')
            sign = -1 if (a>b) != (m>n) else 1
            per_round[q] = Obs(row, float(sign*r), float(rho), m>n)
        table[line, rnd] = per_round
    verify(set(off_line) == {('NS', 8, (6,))}, 'Unanticipated off-line reading')
    metadata = dict(members=len(files), readings=sum(map(lambda t: len(t[0]), raw.values())),
                    off_line_count=len(off_line), easting_E7_m=origin[0]/1000,
                    northing_E7_m=origin[1]/1000, electrodes=len(order))
    return coords, table, metadata


def green(coords, q):
    """Pair potential matrix for all electrodes plus same-sign surface images."""
    direct = cdist(coords, coords)
    np.fill_diagonal(direct, np.inf)
    image = cdist(coords, coords * [1, 1, -1])
    amp = 1/direct + 1/image
    a, b, m, n = (q-1).T
    terms = np.stack([amp[a,m], amp[a,n], amp[b,m], amp[b,n]])
    denominator = terms.sum(axis=0)
    signed = np.dot([1., -1., -1., 1.], terms)
    return signed/(4*np.pi), np.abs(signed)/denominator


def panels(coords, table):
    """Intersect by line first. A repeated key from a different line cannot fill R1."""
    line_for = {}
    all_baselines = {}
    for line in LINES:
        for q in table[line, 1].keys() & table[line, 3].keys():
            if table[line, 1][q].window and table[line, 3][q].window:
                all_baselines.setdefault(q, line)
        if all((line, r) in table for r in ROUNDS):
            for q in set.intersection(*(set(table[line, r]) for r in ROUNDS)):
                line_for.setdefault(q, line)
    ordered = sorted(line_for)
    q = np.array(ordered, dtype=np.int64)
    g, cancel = green(coords, q)
    n = len(q)
    line = np.array([line_for[k] for k in ordered])
    res = np.full((n, 5), np.nan)
    rho = np.full((n, 5), np.nan)
    flipped = np.zeros(n, dtype=bool)
    other_baseline = np.zeros(n, dtype=bool)
    conflict = np.zeros(n, dtype=bool)
    tx2_rows = np.zeros((n, 5), dtype=int)
    for i, (k, l) in enumerate(zip(ordered, line, strict=True)):
        for j, rnd in enumerate((1, *ROUNDS)):
            obs = table[l, rnd].get(k)
            if obs is not None:
                res[i,j], rho[i,j], tx2_rows[i,j] = obs.res, obs.rho, obs.row
        flipped[i] = table[l, 3][k].flip_mn != table[l, 8][k].flip_mn
        if k in all_baselines and l != all_baselines[k]:
            other_baseline[i] = True
            conflict[i] = table[all_baselines[k], 3][k].res != res[i,1]
    signed = (res*g[:, None] > 0) & (rho > 0)
    window = (rho >= 1) & (rho <= 1000)
    positive = signed[:, 1:].all(axis=1)
    manual = positive & window[:, 1:].all(axis=1)
    baseline = manual & (signed[:, 0] & window[:, 0])
    holes = (q-1)//32 + 1
    cross = np.ptp(holes, axis=1) > 0
    verify(all(len(set(row)) <= 2 for row in holes), 'Unexpected three-hole reading')
    verify(not (baseline & other_baseline).any(), 'Two possible R1 sources')
    verify(not (cross & flipped & manual).any(), 'Cross-hole M/N flip')
    index = {'main': manual, 'three': baseline, 'omit_E7': manual & (holes != 7).all(axis=1),
             'positive': positive}
    # Differences of logs avoid forming any zero/nonfinite ratios.
    responses = {}
    for name, early, late, keep in [('pre', 0, 1, baseline), ('F1', 1, 2, positive),
                                     ('F2', 3, 4, positive)]:
        y = np.full(n, np.nan)
        y[keep] = 100 * (np.log(np.abs(res[keep, late])) - np.log(np.abs(res[keep, early])))
        responses[name] = y
    meta = dict(raw_intersection=n, ordered_ABMN_sha256=indices_sha(q),
                by_mask_before_geometry={k:int(v.sum()) for k,v in index.items()},
                cross_before_geometry=int((manual & cross).sum()),
                SB_MN_flips=int((manual & flipped).sum()),
                unmatched_line_pre=int((manual & other_baseline).sum()),
                unequal_R3_across_lines=int((manual & conflict).sum()),
                three_by_line={k:int((baseline & (line == k)).sum()) for k in ('TZ','NS')})
    return dict(q=q, line=line, res=res, tx2=tx2_rows, g=g, cancel=cancel, masks=index,
                y=responses, cross=cross, holes=holes, flipped=flipped, metadata=meta)


def map_layouts(folder, coords):
    """Fit real-coordinate similarity and affine maps independently of source tables."""
    pixels = records(folder/'marker_pixels.csv')
    control = coords[::32, :2]
    maps, errors = {}, []
    for fig in ('1d', '5'):
        def points(group):
            entries = sorted((p for p in pixels if p['figure'] == fig and p['group'] == group),
                             key=lambda p:int(p['index']))
            return np.array([[float(p['px']), -float(p['py'])] for p in entries])

        px = points('E')
        groups = ['F1'] if fig == '1d' else ['F1', 'F2']
        verify(px.shape == control.shape == (9, 2), 'Map controls')
        for kind in ('similarity', 'affine'):
            def design(p):
                x, y = (p-px.mean(axis=0)).T
                A = np.zeros((2*len(p), 4 if kind == 'similarity' else 6))
                A[::2,0] = A[1::2,1] = 1.
                if kind == 'similarity':
                    A[::2, 2:] = np.column_stack((x, -y))
                    A[1::2, 2:] = np.column_stack((y, x))
                else:
                    A[::2, 2:4] = A[1::2, 4:6] = np.column_stack((x, y))
                return A
            fits, positions = [], {}
            for group in groups:
                positions[group] = []
            for omit in [-1, *range(9)]:
                keep = np.arange(9) != omit
                params, _, rank, _ = np.linalg.lstsq(design(px[keep]), control[keep].ravel(),
                                                     rcond=None)
                verify(rank == len(params), 'Registration rank')
                predicted = (design(px) @ params).reshape(9,2)
                fits.append(np.linalg.norm(predicted-control, axis=1))
                for group in groups:
                    positions[group].append((design(points(group)) @ params).reshape(-1,2))
            loo = np.diag(np.array(fits[1:]))
            worst = []
            for group, xy in positions.items():
                maps[fig, kind, group] = xy[0]
                worst.append(np.linalg.norm(np.asarray(xy[1:])-xy[0], axis=2).max())
            errors.append(dict(figure=fig, transform=kind,
                               rms_m=np.sqrt(np.mean(np.square(fits[0]))), max_m=max(fits[0]),
                               loo_rms_m=np.sqrt(np.mean(loo**2)), loo_max_m=max(loo),
                               max_source_loo_shift_m=max(worst)))
    a = maps['1d','similarity','F1']
    b = maps['5','similarity','F1']
    gap = np.linalg.norm(a-b, axis=1)
    verify(a.shape == b.shape == (7,2) and maps['5','similarity','F2'].shape == (14,2),
           'Source counts')
    return maps, errors, dict(IP4_discrepancy_m=gap[3], maximum_other_m=np.delete(gap,3).max())


def screen(folder, label, coords, panel):
    """Condition on the supplied normalized sensitivity and raw forward predictions."""
    q, g, eta = panel['q'], panel['g'], panel['cancel']
    with np.load(folder/(label+'.npz'), allow_pickle=False) as z:
        assigned = z['active'][z['q']] + 1
        verify(np.array_equal(assigned,q), 'Operator order')
        verify(np.array_equal(z['active'],np.unique(q)-1), 'Active indices')
        verify(maxabs(z['xyz']-coords[z['active']]) < 1e-12, 'Operator coordinates')
        S, raw = z['S'], z['raw']
        err = np.abs(raw-g)/np.abs(g)
        valid = (raw*g > 0) & (eta >= .01) & (err <= .25)
        verify(np.array_equal(valid, z['ok']), 'Geometric screening')
        check_g, check_eta, check_err = maxabs(z['g']-g), maxabs(z['cancel']-eta), maxabs(z['err']-err)
        verify(max(check_g,check_eta,check_err) < 1e-12, 'Analytic diagnostics')
    verify(S.shape == (len(q),2146) and np.isfinite(S).all(), 'Operator dimensions')
    uniform = maxabs(S[valid].sum(axis=1)+1)
    verify(uniform < 1e-7 and not np.any(S[~valid]), 'Uniform-response identity')
    diag = dict(mesh=label, numerical_pass=int(valid.sum()), max_delta_g=check_g,
                max_delta_eta=check_eta, max_delta_error=check_err, max_abs_uniform_plus_1=uniform,
                manual_pass=int((valid & panel['masks']['main']).sum()),
                cross_pass=int((valid & panel['masks']['main'] & panel['cross']).sum()),
                failed_cancellation=int((eta < .01).sum()), failed_raw_error=int((err > .25).sum()))
    return S, valid, diag


def folds(panel, mask):
    holes = panel['holes']
    pairs = sorted({tuple(sorted(set(h))) for h in holes if len(set(h)) == 2})
    result = {}
    for e, f in pairs:
        a, b = (holes == e).any(axis=1), (holes == f).any(axis=1)
        test = np.where(mask & a & b)[0]
        if not len(test):
            continue
        train = np.where(mask & ~a & ~b)[0]
        verify(len(train)>0, 'Empty training set')
        verify(not np.intersect1d(holes[train],holes[test]).size, 'Shared hole')
        verify(not np.intersect1d(panel['q'][train],panel['q'][test]).size, 'Shared electrode')
        result[f'E{e}-E{f}'] = train, test
    covered = np.sort(np.concatenate([test for _,test in result.values()]))
    verify(np.array_equal(covered, np.flatnonzero(panel['cross'] & mask)), 'Pair coverage')
    return result


def save_members(out, panel, masks, partitions):
    rows = []
    for i, (line,q) in enumerate(zip(panel['line'],panel['q'],strict=True)):
        record = dict(index=i, line=line, q_key='-'.join(map(str,q)), cross=int(panel['cross'][i]))
        for rnd, val in zip((1,*ROUNDS), panel['tx2'][i], strict=True):
            record[f'R{rnd}_TX2_line'] = int(val) if val else ''
        for key,y in panel['y'].items():
            record[key+'_100ln'] = float(y[i]) if np.isfinite(y[i]) else ''
        record.update({k:int(keep[i]) for k,keep in masks.items()})
        rows.append(record)
    save(out/'keys.csv', rows)
    membership = []
    for support, per_pair in partitions.items():
        for pair, (train, test) in per_pair.items():
            row = dict(support=support, pair=pair)
            for label, ids in [('train',train),('test',test)]:
                row[label+'_n'] = len(ids)
                row[label+'_sha256'] = indices_sha(ids)
                row[label+'_indices'] = ';'.join(map(str,ids))
            membership.append(row)
    save(out/'folds.csv', membership)
