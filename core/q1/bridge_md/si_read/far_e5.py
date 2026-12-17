"""Maryland: keep all fits frozen; omit contact 5 only when scoring far tests.

Run after the coverage and location experiments. No training is performed.
Dependencies: Python 3.10+ and NumPy. A supplied output file must be new.
"""
from __future__ import annotations
import argparse
import csv
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
POPS = {'common': [3,4,5,9,10,11,12], 'endpoint03': [3], 'endpoint09': [9]}
STATUS = ('T','N_fixed','N_scaled')


def need(ok, label):
    if not ok:
        raise ValueError(label)


def read(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def npz(path, keys=None):
    with np.load(path, allow_pickle=False) as d:
        return {k:d[k] for k in (d.files if keys is None else keys)}


def recompute(root):
    """Check raw geometric purges and rescore stored per-observation predictions."""
    base = root/'coverage'
    loc = base/'location'
    g = npz(base/'frozen/geometry.npz')
    labels = npz(base/'fits/labels.npz')
    q, folds = g['abmn']+1, g['folds']
    dist = np.linalg.norm(g['xy'] - (10.43754,10.74988), axis=1)
    near = dist <= 2.
    far = ~near[q-1].any(axis=1)
    e5 = (q == 5).any(axis=1)
    need(np.array_equal(near, g['near']) and near.sum() == 21 and np.array_equal(far,g['far']),
         'near and far definitions')
    need(not near[4] and abs(dist[4] - 2.54851992) < 1.e-7 and np.argmin(dist)+1 == 52,
         'electrode indices or coordinates changed')
    check = {(r['population'], r['epoch'], r['status']):r for r in read(loc/'results/risks.csv')
             if r['metric'] == 'mdae'}
    results = []
    for i, (pop, epochs) in enumerate(POPS.items()):
        good = g['eligible'][i]
        test = []
        foldscores = []
        for k in range(1,6):
            s = npz(loc/f'inputs/{pop}_{k}.npz')
            # Use the whole pre-QC group, not just the far or surviving observations.
            hold = folds == k
            allowed = ~np.isin(q, q[hold]).any(axis=1)
            for j in range(6):
                if j == k:
                    continue
                tag = 'outer' if j == 0 else f'inner{j}'
                validation = hold if j == 0 else (allowed & (folds == j))
                train = allowed & ~np.isin(q, q[validation]).any(axis=1) & good
                for suffix,mask in [('T',train), ('N',train & far), ('V',validation & good & far)]:
                    ids = s[f'{tag}_{suffix}']
                    need(np.array_equal(ids, np.flatnonzero(mask)), 'split mismatch')
                    if j > 0 or suffix != 'V':
                        need(not e5[ids].any(), 'contact 5 entered fitting or validation')
            v = s['outer_V']
            test.extend(v.tolist())
            group = []
            for j,epoch in enumerate(epochs):
                path = loc/f'fits/{pop}_t{epoch:02d}_k{k}.npz'
                pred = npz(path,['predictions'])['predictions'][:, :3, :]
                need(pred.shape == (3,3,len(v)), 'model and policy axes')
                truth = labels[pop][j,v]
                error = np.abs(truth[None,None,:] - pred)
                need(np.isfinite(error).all(), 'undefined error')
                keep = ~e5[v]
                need(keep.any(), 'empty fold')
                group.append(np.stack([np.median(error, axis=2),np.median(error[:,:,keep], axis=2)]))
            foldscores.append(group)
        need(np.array_equal(np.sort(test),np.flatnonzero(good & far)), 'coverage')
        agg = np.mean(foldscores, axis=0)
        for e, risks in zip(epochs, agg, strict=True):
            label = f't{e:02d}'
            for ix, status in enumerate(STATUS):
                r = check[pop, label, status]
                baseline = [float(r[m]) for m in ('R_B','R_K','R_F')]
                np.testing.assert_allclose(risks[0,ix],baseline,rtol=0,atol=1e-11)
            for cut, risk in enumerate(risks):
                B, K, F = risk.T
                G, L, P = B-K, B-F, F-K
                np.testing.assert_allclose(G,L+P,rtol=0,atol=1e-13)
                n = len(test) - cut*int(e5[test].sum())
                row = dict(population=pop, window=label, omit_5=cut, n_score=n,
                           e5_all=int((good & e5).sum()), e5_far=int(e5[test].sum()),
                           G_T=G[0], G_Nfixed=G[1], G_Nscaled=G[2],
                           delta_G_fixed=G[0]-G[1], delta_L_fixed=L[0]-L[1], delta_P_fixed=P[0]-P[1],
                           delta_G_scaled=G[0]-G[2], delta_L_scaled=L[0]-L[2], delta_P_scaled=P[0]-P[2])
                results.append(row)
    return results


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--q1',type=Path,default=HERE.parents[1])
    p.add_argument('--output',type=Path)
    args = p.parse_args()
    rows = recompute(args.q1)
    def export(f):
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    if args.output:
        with args.output.open('x',encoding='utf-8',newline='') as f:
            export(f)
    else:
        export(sys.stdout)


if __name__ == '__main__':
    main()
