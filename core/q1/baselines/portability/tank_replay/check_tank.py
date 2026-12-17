"""Protocol 14: independent read-only check on a completed local tank replay.

Run with Python -B, NumPy and SciPy. Supply --tank OUT/tank_private/q1/external_lab/tank.
No project modules, water joins or decision outputs are imported. Standard output
is one aggregate JSON object. No input, report or cache is written by the script.
"""
import argparse
import csv
import hashlib
import json
import math
import os
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from io import BytesIO
from itertools import combinations, product
from pathlib import Path
from statistics import fmean as mean
from xml.etree import ElementTree as xml
from zipfile import ZipFile

sys.dont_write_bytecode = True
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from scipy.special import ndtr

WELLS = tuple("W" + str(n) for n in range(1, 45))
SIX = ("W3", "W14", "W20", "W25", "W19", "W36")
DEPTHS = ("0.16", "0.26", "0.36")
PAIRS = tuple(combinations(range(3), 2))
FIXED = ("upper", "outer", "lower")
MODELS = ("K", "F")
BIN = 12 * 3600
NEW = "acquisition/new_support/"
DIM = (4.2926, 2.4384, 0.36)
SHAPE = (20, 12, 4)
EPS = 1e-8


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


class Source:
    def __init__(self, path):
        self.root = path.resolve()
        self.digests = {}

    def file(self, name, expected=None):
        p = self.root / name
        if name not in self.digests:
            with p.open("rb") as f:
                self.digests[name] = hashlib.file_digest(f, "sha256").hexdigest()
        check(expected is None or self.digests[name] == expected, "source digest: " + name)
        return p

    def rows(self, name):
        with self.file(name + ".csv").open(encoding="utf-8-sig", newline="") as f:
            return list(csv.DictReader(f, strict=True))

    def meta(self, name):
        return json.loads(self.file(name + ".json").read_bytes())

    def unchanged(self):
        for name, expected in self.digests.items():
            with (self.root / name).open("rb") as f:
                check(hashlib.file_digest(f, "sha256").hexdigest() == expected, "input changed")


def fingerprint(v):
    return hashlib.sha256(np.asarray(v, dtype="<i8").tobytes()).hexdigest()


def electrical_clock(t):
    # Recover the mask from channels, drive identities and timestamps, not losses.
    seq = sorted(t.rows("derived/sequence"), key=lambda r: int(r["seq"]))
    check([int(r["seq"]) for r in seq] == list(range(1, 166)), "sequence order")
    embedded = [(r["well"], r["depth_m"]) for r in seq if r["kind"] == "embedded"]
    check(embedded == list(product(SIX, DEPTHS[:2])), "well-depth identifiers")
    with np.load(t.file("derived/observations.npz"), allow_pickle=False) as a:
        time, channel = a["relative_s"], a["channel"].astype(int)
        v, i = a["voltage_mv"], a["current_ma"]
        resistance = np.divide(v, i, out=np.full_like(v, np.nan), where=i != 0)
        check(np.array_equal(resistance, a["resistance_ohm"], equal_nan=True), "signed resistance")
    check(time.shape == (1796, 165) and np.all(np.diff(time.ravel()) >= 0), "scan clocks")
    drive = np.array([(r["a"], r["b"]) for r in seq])
    same = np.diff(time, axis=1) == 0
    bad_drive = same & (drive[1:] != drive[:-1]).any(1)
    exp = np.column_stack((np.ones(len(time)), np.where(same, channel[:, :-1]+1, 1)))
    cross = time[:-1, -1] == time[1:, 0]
    rejected = (channel != exp).any(1) | bad_drive.any(1) | np.r_[cross, False] | np.r_[False, cross]
    check((bad_drive.sum(), (channel != exp).sum(), cross.sum()) == (1194, 46, 45)
          and np.array_equal(np.flatnonzero(rejected)+1, np.arange(374, 420)), "quarantine")
    scans = t.rows("acquisition/scan_audit")
    check(np.array_equal(rejected, [int(r["quarantine"]) for r in scans]), "archived quarantine")
    pre = time[:, -1] < 0
    on = (time[:, 0] >= 0) & (time[:, -1] < 6*BIN)
    off = time[:, 0] >= 6*BIN
    usable = (on | off) & ~rejected
    check((pre.sum(), (on & usable).sum(), (off & usable).sum()) == (99, 366, 1283), "scan phases")
    bins = time[:, 82] // BIN + 1
    op = t.meta("physics/audit")
    check(tuple(op["block_counts"]) == SHAPE and tuple(op["dimensions_m"]) == DIM, "grid")
    with np.load(t.file("physics/solid.npz", op["solid"]["npz_sha256"]), allow_pickle=False) as p:
        seq_id, lines, geom = p["seq"], p["line"], p["eligible"]
        check(geom.shape == (153,) and geom.all(), "eligible physical keys")
        check([(int(r["seq"]), r["line"]) for r in seq if r["kind"] == "surface"]
              == [(int(j), "ABCD"[k]) for j, k in zip(seq_id, lines)], "surface key order")
        r = resistance[:, seq_id-1]
        valid = np.isfinite(r) & (r * p["R"] > 0)
    archived = t.rows("acquisition/key_support")
    check(np.array_equal(seq_id, [int(r["seq"]) for r in archived]), "support map order")
    keys = np.array([r["new_support"] == "1" for r in archived])
    check(keys.sum() == 152 and np.bincount(lines[keys]).tolist() == [83, 21, 21, 27], "support")
    contacts = [{seq[j-1][col] for j in seq_id[keys & (lines == k)] for col in "abmn"} for k in range(4)]
    check(all(a.isdisjoint(b) for a,b in combinations(contacts, 2)), "contact leakage")
    def eligible(ix):
        check(len(ix) > 0, "empty endpoint")
        return 5 * valid[ix].sum(0) >= 4 * len(ix)
    def level(ix):
        values = np.where(valid[ix][:, keys], np.abs(r[ix][:, keys]), np.nan)
        return np.nanmedian(100*np.log(values), axis=0)
    reference = np.flatnonzero(pre)
    start = geom & eligible(reference) & eligible(reference[:49]) & eligible(reference[-49:])
    check(start.all(), "pre-control support")
    prefix = start.copy()
    result = {}
    contrast = np.full((26, len(keys)), np.nan)
    contrast[0, keys] = level(reference[-49:]) - level(reference[:49])
    base = level(reference)
    for b in range(1, 26):
        ix = np.flatnonzero(usable & (bins == b))
        now = eligible(ix)
        prefix &= now
        result[b] = (int(time[ix].max()), np.array_equal(prefix, keys), int((start & now).sum()))
        contrast[b, keys] = level(ix) - base
    check(all(result[b][1] for b in range(2, 26)), "changed cumulative keys")
    return result, keys, lines, len(embedded), contrast


def fields(t, keys, lines, contrast):
    # Independently establish both length-four axes. Reconstruct the signed
    # spatial component from the selected centre and coefficient; the residual
    # must be constant below the top layer, and constant within the top layer.
    meta = t.meta(NEW + "audit")
    t.file("PROTOCOL.md", meta["protocol_sha256"])
    t.file("AMENDMENT_01.md", meta["amendment_sha256"])
    check(meta["common_keys"] == 152 and meta["shared_electrodes"] == 0, "fit metadata")
    with np.load(t.file(NEW + "held_fields.npz", meta["field_sha256"]), allow_pickle=False) as f:
        names = list(f["names"])
        held = f["fields"]
    check(held.shape == (26, 4, 4, 960) and np.isfinite(held).all() and
          names == ["K", "F", "line_B", "mirror"], "fields")
    held = held.reshape(26, 4, 4, *SHAPE)
    for r in t.rows(NEW + "splits"):
        outer, inner = ("ABCD".index(r[k]) for k in ("outer", "inner"))
        tr = keys & (lines != outer)
        for label, mask in [("train", tr), ("test", keys & ~tr), ("fit", tr & (lines != inner)),
                            ("validation", tr & (lines == inner))]:
            check(fingerprint(np.flatnonzero(mask)) == r[label+"_hash"], "inner/outer key hash")
        check(r["outer_shared"] == r["inner_shared"] == "0", "split overlap")
    selected = [r for r in t.rows(NEW+"selections") if r["setting"] == "main" and r["model"] in MODELS]
    sel = {(int(r["bin"]), r["test"], r["model"]): r for r in selected}
    check(len(sel) == len(selected) == 208, "selection keys")
    metric_rows = [r for r in t.rows(NEW+"folds") if r["setting"] == "main" and r["model"] in MODELS]
    metrics = {(int(r["bin"]), r["test"], r["model"]): r for r in metric_rows}
    check(len(metrics) == len(metric_rows) == 208, "fold metric keys")
    manifest = [r for r in t.rows(NEW+"prediction_index") if r["setting"] == "main"]
    check(len(manifest) == 104 and {(int(r["bin"]), r["test"]) for r in manifest}
          == set(product(range(26), "ABCD")), "prediction keys")
    lib = {int(r["index0"]): (float(r["centre_x_m"]), float(r["centre_y_m"]))
           for r in t.rows("comparison/library")}
    def kernel(axis, mu):
        sigma = (0.2, 0.2, 0.06)[axis]
        edge = np.linspace(0, DIM[axis], SHAPE[axis]+1)
        return np.diff(ndtr((edge-mu)/sigma))*math.sqrt(2*math.pi)*sigma/np.diff(edge)
    z = kernel(2, 0.08)  # Experimental source depth, not the 0.06 m proxy midpoint.
    check(np.all(np.diff(z[1:]) < 0), "declining depth weights")
    peak = score_error = 0.
    with np.load(t.file(NEW+"sealed_predictions.npz", meta["sealed_prediction_sha256"]), allow_pickle=False) as p:
        for row in manifest:
            b, line = int(row["bin"]), row["test"]
            j = "ABCD".index(line)
            head = row["id"].zfill(3) + "_"
            test = np.flatnonzero(keys & (lines == j))
            train = np.flatnonzero(keys & (lines != j))
            check(np.array_equal(p[head+"idx"], test) and fingerprint(test) == row["te_hash"]
                  and fingerprint(train) == row["tr_hash"], "held-line indices")
            winner = int(p[head+"inner"][:, :118].mean(0).argmin())
            for m in MODELS:
                record = metrics[b, line, m]
                check(int(record["n"]) == len(test) and int(record["n_train"]) == len(train), "fold counts")
                difference = np.abs(contrast[b, test] - p[head+m])
                measured = np.array([np.median(difference), difference.mean(), np.quantile(difference, .9)])
                saved = np.array([float(record[c]) for c in ("mdae", "mae", "p90")])
                check(np.isfinite(measured-saved).all(), "nonfinite held-line loss")
                score_error = max(score_error, float(np.max(abs(measured-saved))))
                r = sel[b, line, m]
                idx = int(r["indices0"])
                x, y = float(r["x_m"]), float(r["y_m"])
                check(idx == (120 if m == "K" else winner) and lib[idx] == (x, y), "location selection")
                xy = np.outer(kernel(0, x), sum(kernel(1, y+d) for d in (-0.4, 0., 0.41)))
                local = float(r["local_coef"]) * xy[:, :, None] * z
                residual = held[b, j, names.index(m)] - local
                peak = max(peak, float(np.ptp(residual[:, :, 1:])), float(np.ptp(residual[:, :, 0])))
    check(peak < 1e-9, "well/field axis or depth mismatch")
    check(score_error < 1e-8, "bin-to-prediction mismatch")
    return held[:, :, :2].mean(axis=1), peak, score_error


def workbook(t, archive):
    with ZipFile(t.file(archive["workbook_archive"], archive["workbook_sha256"])) as source:
        member, = [s for s in source.namelist() if s.endswith("/Experiment_3_Fluid_Electrical_Conductivity.xlsx")]
        book = BytesIO(source.read(member))
    with ZipFile(book) as z:
        strings = ["".join(e.itertext()) for e in xml.fromstring(z.read("xl/sharedStrings.xml"))]
        def cell(c):
            v = c.findtext("{*}v")
            return strings[int(v)] if c.attrib.get("t") == "s" else v
        def col(label):
            j = 0
            for c in label.rstrip("0123456789"):
                j = j*26 + ord(c)-64
            return j
        rows = xml.fromstring(z.read("xl/worksheets/sheet1.xml")).find("{*}sheetData")
        grid = {int(r.attrib["r"]): {col(c.attrib["r"]): cell(c) for c in r} for r in rows}
    return grid


def water(t, metadata):
    # Match on workbook well label, round and depth header, NOT row order.
    book = workbook(t, metadata)
    wells = {r["well"]: (r["x_m"], r["y_m"]) for r in t.rows("derived/wells") if r["kind"] == "well"}
    check(set(wells) == set(WELLS), "interior well IDs")
    raw = [r for r in t.rows("derived/fec") if r["kind"] == "well"]
    source = {(int(r["round"]), r["well"], r["depth_m"]): r for r in raw}
    check(len(raw) == len(source) == 44*32*3, "water key count")
    times, obs = {}, {}
    for visit in range(1, 33):
        offset = 10*(visit-1)
        check(book[1][offset+1] == "Well ID" and book[1][offset+2].startswith("time (hour)"), "round headers")
        for j, suffix in [(9, "20 cm above base"), (5, "10 cm above base"), (3, "base")]:
            check(book[1][offset+j] == "EC (uS/cm) " + suffix, "depth header")
        labels = [(row.get(offset+1), i) for i, row in book.items() if row.get(offset+1) in wells]
        check(len(labels) == len(dict(labels)) == 44, "well identity")
        for w, i in labels:
            h = float(book[i][offset+2])
            check(times.setdefault(visit, h*3600) == h*3600, "inconsistent round clock")
            values = []
            for z, j in zip(DEPTHS, (9, 5, 3)):
                r = source[visit, w, z]
                v = book[i].get(offset+j)
                check((r["x_m"], r["y_m"]) == wells[w] and int(r["source_row"]) == i
                      and int(r["source_ec_column"]) == offset+j and float(r["t_h"]) == h, "well-depth join")
                check((not v and not r["ec_us_cm"]) or (v and float(v) == float(r["ec_us_cm"])), "handheld EC")
                values.append(Fraction(v) if v and 300 <= float(v) <= 2000 else None)
            if None not in values:
                obs[visit, w] = tuple(values)
    check(times[2] == 0 and all(times[i] < times[i+1] for i in range(1, 32)), "round order")
    check(all((2, w) in obs for w in WELLS), "time-zero well coverage")
    return times, obs, wells


def choices(field, wells, floating=False):
    def cell(k, x):
        if floating:
            return min(SHAPE[k]-1, int(np.searchsorted(np.linspace(0., DIM[k], SHAPE[k]+1),
                                                       float(x), side="right"))-1)
        q = Fraction(x)*SHAPE[k]/Fraction(str(DIM[k]))
        return min(SHAPE[k]-1, math.floor(q))
    layers = [cell(2, z) for z in DEPTHS]
    check(layers == [1, 2, 3], "physical depth join")
    result, blocks = {}, {}
    for w, coord in wells.items():
        i, j = blocks[w] = (cell(0, coord[0]), cell(1, coord[1]))
        for b, m in product(range(2, 26), MODELS):
            x = field[b, MODELS.index(m), i, j, layers]
            v = np.rint(x*1e8).astype(np.int64)
            check(np.all(np.diff(v) >= 0) or np.all(np.diff(v) <= 0), "nonmonotone depth ranking")
            # Omitting any one of the tied lowest scores gives an optimal pair.
            result[b, w, m] = tuple(p for p, (a, c) in enumerate(PAIRS) if v[3-a-c] == v.min())
    return result, blocks


def panel(times, bins, observations, decision, stations, *, relaxed=False, partial=False):
    rows, first = [], {}
    for r in range(3, 32):  # never look for the next *available* round
        eligible = [b for b, (end, _, _) in bins.items() if max(BIN*b, end) <= times[r]]
        if not eligible or max(eligible) < 2:
            continue
        b = max(eligible)
        check(bins[b][1] and times[r] < times[r+1], "surface support or time leakage")
        available = [w for w in stations if (2, w) in observations and (r+1, w) in observations
                     and (relaxed or (r, w) in observations)]
        if not available or (not partial and len(available) != len(stations)):
            continue
        for w in available:
            start = observations[2, w]
            target = [max(Fraction(0), z-v) for z, v in zip(observations[r+1, w], start)]
            L = tuple(float(max(target)-max(target[a], target[c])) for a, c in PAIRS)
            policies = {name: (i,) for i, name in enumerate(FIXED)}
            policies["uniform"] = (0, 1, 2)
            if not relaxed:
                current = [z-v for z, v in zip(observations[r, w], start)]
                sums = [current[a]+current[c] for a, c in PAIRS]
                policies["current"] = tuple(j for j, s in enumerate(sums) if s == max(sums))
            for m in MODELS:
                policies[m] = decision[b, w, m]
                policies[m+"_first"] = first.setdefault((w, m), policies[m])
            costs = {k: mean(L[j] for j in p) for k, p in policies.items()}
            rows.append((r, b, w, costs, policies))
    return rows


def summarize(rows, grouping="round"):
    groups = defaultdict(list)
    wells = defaultdict(lambda: defaultdict(list))
    for r, b, w, costs, _ in rows:
        group = {"round": r, "bin": b, "well": w}[grouping]
        groups[group].append(costs)
        wells[group][w].append(costs)
    def total(m):
        return mean(mean(c[m] for c in group) for group in groups.values())
    out = {m: total(m) for m in rows[0][3]}
    out["best_pooled"] = min(out[m] for m in FIXED)
    # A fixed pair may differ by well. For incomplete panels each well's
    # contribution is still weighted by 1 / number of available wells that round.
    ids = {row[2] for row in rows}
    out["best_by_well"] = sum(min(sum(sum(c[m] for c in wells[g].get(w, ()))/len(groups[g])
                                       for g in groups)/len(groups) for m in FIXED) for w in ids)
    for m in MODELS:
        out["upper_minus_"+m] = out["upper"] - out[m]
        out["first_minus_"+m] = out[m+"_first"] - out[m]
    return dict(rounds=len({row[0] for row in rows}), bins=len({row[1] for row in rows}),
                wells=len(ids), decisions=len(rows), loss_and_contrasts=out)


def changes(rows):
    result = {}
    for m in MODELS:
        change, different, transition, altered, reps = 0, 0, set(), set(), Counter()
        for r, b, w, c, p in rows:
            if p[m] != p[m+"_first"]:
                change += 1
                transition.add(r)
                altered.add((b, w))
            different += int(abs(c[m]-c[m+"_first"]) > EPS)
            reps[len(p[m])] += 1
        result[m] = dict(changed_distributions=change, changed_expected_payoffs=different,
                         affected_rounds=len(transition), changed_bin_wells=len(altered),
                         decisions_by_number_of_tied_pairs=dict(sorted(reps.items())))
    return result


def run(t):
    meta = t.meta("derived/audit")
    for name in ("sequence.csv", "wells.csv", "fec.csv", "observations.npz"):
        t.file("derived/"+name, meta["outputs"][name]["sha256"])
    bins, keys, lines, channels, contrast = electrical_clock(t)
    physical, error, score_error = fields(t, keys, lines, contrast)
    times, obs, wells = water(t, meta)
    actions, locations = choices(physical, wells)
    float_actions, floating = choices(physical, wells, True)
    primary = panel(times, bins, obs, actions, SIX)
    clocks = {r:b for r,b,_,_,_ in primary}
    used = set(clocks.values())
    check(len(primary) == 144 and len(clocks) == 24 and len(used) == 14, "primary support")
    check(all(bins[b][0] <= times[r] and b*BIN <= times[r] < times[r+1] for r, b in clocks.items()),
          "completed bins")
    check(all(locations[w] == floating[w] for w in SIX), "primary edge convention")
    def sensitivity(stations, grouping="round", **kw):
        return summarize(panel(times, bins, obs, actions, stations, **kw), grouping)
    def phase(injection):
        return summarize([row for row in primary if (row[1] <= 6) == injection])
    def alt(stations):
        return panel(times, bins, obs, float_actions, stations)
    full = panel(times, bins, obs, actions, WELLS)
    floating_full = alt(WELLS)
    check(len(full) == 7*44 and alt(SIX) == primary, "coordinate sensitivity")
    result = {
        "audit": dict(embedded_labels_only=channels, source_water_slots=len(WELLS)*32*3,
                      surface_keys=int(keys.sum()), quarantined_scans=46, held_line_checks=104,
                      reconstructed_K_F_fields=208, max_field_residual_spread=error,
                      max_held_metric_error=score_error,
                      prefix_mismatches=sum(not bins[b][1] for b in used),
                      present_only_changed_bins=sum(bins[b][2] != 152 for b in used),
                      present_only_changed_rounds=sum(bins[b][2] != 152 for b in clocks.values()),
                      actual_ends_after_nominal_all=sum(stamp > b*BIN for b,(stamp,_,_) in bins.items()),
                      actual_ends_after_nominal_used=sum(bins[b][0] > b*BIN for b in used),
                      nominal_only_changed_rounds=sum(int(times[r]//BIN) != b for r,b in clocks.items()),
                      minimum_actual_margin_s=min(times[r]-bins[b][0] for r,b in clocks.items()),
                      min_target_lag_h=min(times[r+1]-times[r] for r in clocks)/3600,
                      max_target_lag_h=max(times[r+1]-times[r] for r in clocks)/3600,
                      first_bin=min(used), exact_vs_float_boundary_wells=sum(locations[w] != floating[w] for w in WELLS),
                      primary_float_changes=0, strict44_float_changed_distributions={
                          m: sum(a[4][m] != b[4][m] for a,b in zip(full,floating_full)) for m in MODELS}),
        "equal_round": summarize(primary),
        "equal_bin": summarize(primary, "bin"),
        "relative_to_first": changes(primary),
        "injection_by_bin": phase(True),
        "washout_by_bin": phase(False),
        "complete_target_no_current": sensitivity(SIX, relaxed=True),
        "available_six_equal_well": sensitivity(SIX, "well", partial=True),
        "available_44_equal_well": sensitivity(WELLS, "well", partial=True),
        "available_six_equal_round": sensitivity(SIX, partial=True),
        "available_44_equal_round": sensitivity(WELLS, partial=True),
        "strict_44": summarize(full),
        "strict_44_float_boundaries": summarize(floating_full),
    }
    t.unchanged()
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tank", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(run(Source(args.tank)), allow_nan=False, indent=2))
