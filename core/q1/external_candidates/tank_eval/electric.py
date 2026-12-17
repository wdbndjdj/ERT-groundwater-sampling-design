"""Surface-only audit and current-plus-reference refits; no water input or PDE solve."""
import csv
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from scipy.special import ndtr

LOCK = "eb679a611242f12feacc7f54060685cdec8cd53ca48115d9887e8f58f45471d3"
DEPTH = (.16, .26, .36)
SIX = ("W3", "W14", "W20", "W25", "W19", "W36")


def check(ok, message):
    if not ok:
        raise ValueError(message)


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def read(p):
    with p.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def js(p):
    return json.loads(p.read_text(encoding="utf-8-sig"))


def initialize(tank):
    sys.path.insert(0, str(tank))
    import compare as cmp
    import bounded as box
    check(box.HERE == tank and cmp.HERE == tank, "wrong tank module")
    root = tank / "acquisition"
    archive = root / "new_support"
    info = js(archive / "audit.json")
    check(digest(tank / "instrument.py") == info["code_sha256"] and
          digest(tank / "AMENDMENT_01.md") == info["amendment_sha256"] and
          info["protocol_sha256"] == box.PIN, "archived analysis provenance")
    check(digest(archive / "held_fields.npz") == info["field_sha256"] and
          digest(root / "scan_audit.csv") == info["mask_sha256"], "surface evidence")
    box.verify("observations.npz", "wells.csv", "fec.csv", "sequence.csv")
    xyz, q, seq, line, barriers = box.geometry()
    op = cmp.operators(xyz, q, seq, line)["solid"]
    U, G, H, centres = cmp.bank(barriers)
    design = cmp.design(q, seq, op, U, G, H, centres)
    with np.load(archive / "held_fields.npz", allow_pickle=False) as f:
        check(f["names"].tolist()[:2] == ["K", "F"], "model order")
        original = f["fields"][:, :, :2].copy()
    check(original.shape == (26, 4, 2, 960) and np.isfinite(original).all(), "archived fields")
    stations = {r["well"]: (float(r["x_m"]), float(r["y_m"]))
                for r in box.table("wells.csv") if r["kind"] == "well"}
    names = SIX + tuple(w for w in stations if w not in SIX)
    check(len(set(names)) == len(stations) == 44 and set(names) == set(stations), "well count")
    nested = [(r["well"], float(r["depth_m"])) for r in box.table("sequence.csv")
              if r["kind"] == "embedded"]
    check(sorted(nested) == sorted((w, z) for w in SIX for z in DEPTH[:2]), "well selection")
    def block(xyz):
        ijk = tuple(min(len(e) - 2, int(np.searchsorted(e, c, side="right")) - 1)
                    for e, c in zip(box.EDGES, xyz, strict=True))
        check(min(ijk) >= 0 and ijk[2] in (1, 2, 3), "block indices")
        return int(np.ravel_multi_index(ijk, box.PARAM))
    ids = np.array([[block((*stations[w], z)) for z in DEPTH] for w in names])
    check((ids % 4 == [1, 2, 3]).all() and len(np.unique(ids[:6])) == 18, "sampling geometry")
    edge = box.EDGES[-1]
    gz = np.sqrt(2*np.pi)*.06*np.diff(ndtr((edge - .08)/.06))/np.diff(edge)
    check(np.all(np.diff(gz[1:]) < 0) and (U[ids, 1] == 0).all(), "depth geometry")

    # Independently reconstruct only eligibility and the response for each bin.
    # No response from a different bin reaches cmp.fit.
    with np.load(tank / "derived/observations.npz", allow_pickle=False) as f:
        time = f["relative_s"]
        resistance = f["resistance_ohm"][:, seq-1]
    reject = np.array([int(r["quarantine"]) for r in read(root / "scan_audit.csv")], bool)
    check(np.array_equal(np.flatnonzero(reject)+1, np.arange(374,420)), "quarantine")
    ref_scans = np.flatnonzero(time[:,-1] < 0)
    check(np.array_equal(ref_scans, np.arange(99)), "pre-release reference")
    complete = ~reject & (((time[:,0] >= 0) & (time[:,-1] < 72*3600)) |
                          (time[:,0] >= 72*3600))
    check(int(complete.sum()) == 1649, "complete retained scans")
    valid = np.isfinite(resistance) & (resistance*op["R"][None,:] > 0)

    def median(idx):
        allowed = 5*valid[idx].sum(0) >= 4*len(idx)
        x = np.full(len(seq), np.nan)
        with np.errstate(divide="ignore", invalid="ignore"):
            vals = np.where(valid[idx][:,allowed], 100*np.log(np.abs(resistance[idx][:,allowed])), np.nan)
        x[allowed] = np.nanmedian(vals, axis=0)
        return x

    ref = median(ref_scans)
    prefix = (op["eligible"] & np.isfinite(ref) & np.isfinite(median(ref_scans[:49]))
              & np.isfinite(median(ref_scans[-49:])))
    check(int(prefix.sum()) == 153, "pre-control eligibility")
    keyed = read(root / "key_support.csv")
    common = np.array([int(v["new_support"]) for v in keyed], bool)
    check(np.array_equal(seq, [int(v["seq"]) for v in keyed]) and
          np.array_equal(seq[~common], [29]), "archived 152-key support")
    cutoff, last, labels, masks = {}, {}, {}, {}
    for b in range(1,26):
        idx = np.flatnonzero(complete & (time[:,82]//43200 == b-1))
        last[b] = int(time[idx].max())
        cutoff[b] = max(last[b], 43200*b)
        labels[b] = median(idx) - ref
        masks[b] = np.isfinite(labels[b]) & op["eligible"]
        prefix &= masks[b]
        check(np.array_equal(prefix, common) if b >= 2 else prefix.all(), "prefix mismatch")
        check(np.array_equal(masks[b], common) if b in (2,3) else masks[b].all(), "current support")
    check(np.all(np.diff(list(cutoff.values())) > 0), "bin chronology")
    splits, rows = cmp.split_records(q, line, common)
    old = read(archive / "splits.csv")
    check(len(rows) == len(old) == 12 and
          all(all(str(v) == logged[k] for k, v in row.items())
              for row, logged in zip(rows, old, strict=True)), "archived split IDs")
    all_splits, _ = cmp.split_records(q, line, np.ones(len(seq), bool))
    check(len(splits) == len(all_splits) == 4, "outer folds")

    def at_ports(fields):
        values = fields.mean(axis=0)[:,ids]
        # For each fixed well, averaging four fits still leaves just 1 and gz.
        fit = values[..., :1] + ((values[..., :1]-values[..., -1:]) /
              (gz[1]-gz[3])) * (gz[1:]-gz[1])
        check(np.max(np.abs(fit-values)) < 1e-9, "departure from one depth column")
        return values

    def refit(bins):
        result = {}
        fitted, reused, nfits, grad = [], [], 0, 0.
        for b in sorted(set(map(int,bins))):
            check(b >= 2, "future support for bin one")
            if np.array_equal(masks[b], common):
                result[b] = at_ports(original[b])
                reused.append(b)
                continue
            check(masks[b].all(), "unexpected current-only mask")
            temp = np.empty_like(original[b])
            for k,(tr,te,inner) in enumerate(all_splits):
                fit = cmp.fit(design, tr, te, inner, labels[b][tr].copy(), "nested")
                nfits += int(fit["nfits"])
                grad = max(grad, float(fit["relative_grad"]))
                for j,name in enumerate(("K","F")):
                    coeff, chosen = fit["coefs"][name], fit["pick"][name][0]
                    temp[k,j] = U @ coeff[:2] + G[:,chosen]*coeff[2]
            fitted.append(b)
            result[b] = at_ports(temp)
            print("Current + baseline: refitted bin", b, "on 153 keys", flush=True)
        check(grad < 1e-8, "gradient")
        return result, dict(refit_bins=fitted, reused_bins=reused,
                            outer_refits=4*len(fitted), model_fits=nfits,
                            maximum_relative_gradient=grad)

    return names, cutoff, last, {b: at_ports(original[b]) for b in range(2,26)}, refit, gz

