"""Independent conditional R3 audit. Usage: python audit_r3.py ZIP_DIRECTORY"""
from decimal import Decimal as D, ROUND_HALF_EVEN, localcontext
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from pathlib import Path
import sys
from zipfile import ZipFile

import numpy as np

# Frozen protocol inputs, not inferred by matching survey numbers.
DATES = "0716 0717 0718 0719 0720 0721 0722 0723 0724 0725 0726 0728 0730 0801 0803".split()
BALANCED = set("0716 0718 0719 0720 0722 0724 0726 0801".split())
OMIT = set("020728_2 020728_3 020730_3 020803_3".split())
DEPTHS = list(map(D, "7.26 9.09 10.85 12.77 14.61 16.43 18.28 20.12 21.94 23.78 25.61 27.46 29.23".split()))
INPUTS = {
    "geometry.zip": "a23b25619de964e72ebbe95359b1d8048117ac86223a5f57721f75b3394c217c",
    "R3_inversions.zip": "f87370e1abd4b21dff9fcb5d849b815df484ce0cb6a899dbbad98ff4d9ab980d",
}
ACTION_SHA = "9f9a554ce1c86a3bace4821e198fb97df89e31be9648cac894557c53e3e8c1f8"


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def grid(geo):
    def lines(name, skip):
        return geo.read(name).decode("ascii").replace("\r", "").splitlines()[skip:]

    cols = zip(*(row.split("\t") for row in lines("nodeloc.txt", 1)))
    nodes = [np.array([float(s) for s in col if s]) for col in cols]
    x, y, z = nodes
    pad = 2.0 ** np.arange(7)
    for axis, mid, n in [(x, 7, 36), (y, 5, 28)]:
        check(np.all(axis + axis[::-1] == 2*mid), "horizontal symmetry")
        check(np.array_equal(np.diff(axis), np.r_[pad[::-1], np.full(n, .5), pad]), "xy grid")
    check(z[0] == 0 and np.array_equal(np.diff(z), np.r_[np.full(64, .5), pad]), "z grid")
    mesh = np.array([r.split() for r in lines("elelocinmesh.txt", 1)], int)
    loc = np.array([r.split() for r in lines("elecposi.txt", 2)], int)
    check(np.array_equal(mesh[:, 0], np.arange(1, 131)) and
          np.array_equal(loc[:, 0], np.arange(1, 97)), "electrode IDs")
    xyz = np.column_stack([axis[mesh[:, i]-1] for i, axis in enumerate(nodes, 1)])
    check(np.array_equal(xyz[:96, :2], loc[:, 1:3]) and np.all(xyz[96:, 2] == 0), "contacts")
    for j, mid in [(0, 7), (1, 5)]:
        reflected = xyz.copy()
        reflected[:, j] = 2*mid - reflected[:, j]
        check(sorted(map(tuple, xyz)) == sorted(map(tuple, reflected)), "contact symmetry")
    check(np.array_equal(loc[xyz[:96, 2] != loc[:, 3], 0], np.r_[25:49, 73:97]), "depth IDs")
    for i in (24, 72):
        check(np.array_equal(xyz[i:i+24, 2], loc[i:i+24, 3][::-1]), "depth reversal")
    check(x[25] == 7 and y[21] == 5, "center node")


def mismatches(a):
    # Count failures of adjacent copies, allowing a triple at either end of an odd axis.
    def count(v):
        n = np.count_nonzero(v[:-1:2] != v[1::2])
        return n + (np.count_nonzero(v[-2] != v[-1]) if len(v) % 2 else 0)
    total = 0
    for axis in range(3):
        b = np.moveaxis(a, axis, 0)
        total += min(count(b), count(b[::-1])) if len(b) % 2 else count(b)
    return int(total)


def layout(fields, nz):
    shape = (50, 42, nz)
    others = [sh for sh in permutations(shape) if sh != shape]
    fewest = min(mismatches(a.reshape(sh)) for a in fields.values() for sh in others)
    check(fewest > 0, "ambiguous rectangular axis order")
    for a in fields.values():
        for j, n in enumerate(shape):
            b = np.moveaxis(a, j, 0)
            same = (b[1:] == b[:-1]).reshape(n-1, -1).all(axis=1)
            runs = np.arange(n-1) % 2 == 0
            if n % 2:
                runs[-1] = True
            check(np.array_equal(same, runs), "unexpected whole-plane runs")
        center = a[24, 20, :]
        for sx, sy in product((1, -1), repeat=2):
            block = a[::sx, ::sy, :][24:26, 20:22, :]
            check(np.all(block == center), "center values depend on horizontal signs")
        check(not np.array_equal(center, center[::-1]), "unexpected z symmetry")
    return {"files": len(fields), "slow_to_fast": shape,
            "runs": [n//2 for n in shape], "fewest_wrong_order_copy_errors": fewest}


def register(full, short):
    # Compare all same-prefix combinations, not a selected survey on each date.
    stats = []
    for (fn, a), (sn, b) in product(full.items(), short.items()):
        if fn[:6] != sn[:6]:
            continue
        row = []
        for f, c in [(a, b), (np.log(a), np.log(b))]:
            loss = np.array([[np.abs(f[:, :, k:k+61] - c[::u, ::v, ::w]).mean()
                              for k in range(11)] for u, v, w in product((1, -1), repeat=3)])
            check(np.count_nonzero(loss <= loss[0, 10]) == 1, "registration differs or ties")
            row.extend([loss[0, 10], loss[0, 0], loss[1:, :].min()])
        stats.append(row + [np.count_nonzero(a[:, :, 10:] == b)])
    check(len(stats) == 13, "same-date comparisons")
    keys = ("raw_best", "raw_offset0", "raw_best_flip", "log_best", "log_offset0",
            "log_best_flip", "equal_cells")
    ranges = {k: [round(float(min(v)), 6), round(float(max(v)), 6)] for k, v in zip(keys, zip(*stats))}
    ranges["equal_cells"] = list(map(int, ranges["equal_cells"]))
    return {"pairs": len(stats), "candidates_each": 88, "unique_best_both_metrics":
            "no relative flips; full[:, :, 10:71]", "ranges": ranges}


def actions(archive, full):
    # Re-read decimal tokens at flat offsets; no NumPy reshape in the decision calculation.
    def read(name):
        tokens = archive.read("R3_inversions/" + name + ".res").split()
        return [[D(s.decode("ascii")) for s in tokens[i:i+71]]
                for i in (71*(42*a+b) for a, b in product((24, 25), (20, 21)))]

    ref = read("020715")
    changes = {}
    for name in sorted(full):
        if name[2:6] in DATES:
            cells = read(name)
            changes[name] = [sum(100*(r[k]/v[k]).ln() for r, v in zip(ref, cells))/4
                             for k in range(71)]
    check(len(changes) == 30 and OMIT <= changes.keys(), "calendar")
    # grid() verified the 0.5 spacing across the entire port interval.
    indices = [int(d*2) for d in DEPTHS]
    check(all(d*2 != k for d, k in zip(DEPTHS, indices)), "port on cell boundary")

    def mean(names):
        return [sum(values)/len(names) for values in zip(*(changes[n] for n in names))]

    def interp(v, d):
        x = 2*d - D(".5")
        i = int(x)
        return v[i] + (x-i)*(v[i+1]-v[i])

    rows = ["date,variant,n_files,port_a_0,port_b_0,probability_numerator,probability_denominator"]
    sequence = {}
    for day in DATES:
        all_names = [n for n in changes if n.startswith("02"+day)]
        sub = [n for n in all_names if n not in OMIT]
        a, b = mean(all_names), mean(sub)
        normal, reverse = [a[k] for k in indices], [a[70-k] for k in indices]
        n = len(all_names)
        variants = [("full30", n, normal), ("subset26", len(sub), [b[k] for k in indices]),
                    ("centers", n, [interp(a, d) for d in DEPTHS]), ("reverse_z", n, reverse),
                    ("reverse_sign", n, [-v for v in normal]), ("reverse_both", n, [-v for v in reverse])]
        if day in BALANCED:
            check(all_names == sub, "balanced-day mismatch")
            variants.append(("balanced8", len(sub), [b[k] for k in indices]))
        for variant, nf, values in variants:
            q = [v.quantize(D("1e-8"), rounding=ROUND_HALF_EVEN) for v in values]
            sums = {(i, j): q[i]+q[j] for i, j in combinations(range(13), 2)}
            best = max(sums.values())
            opts = tuple(pair for pair, value in sums.items() if value == best)
            sequence.setdefault(variant, []).append(opts)
            for i, j in opts:
                rows.append(f"2002-{day[:2]}-{day[2:]},{variant},{nf},{i},{j},1,{len(opts)}")
    digest = sha256(("\n".join(rows)+"\n").encode("ascii")).hexdigest()
    check(digest == ACTION_SHA, "action digest differs from independent freeze")
    base = sequence["full30"]
    check(base == sequence["subset26"] == sequence["centers"], "subset or interpolation mismatch")
    check([v for day, v in zip(DATES, base) if day in BALANCED] == sequence["balanced8"],
          "complete-day mismatch")
    return {"decisions": sum(map(len, sequence.values())), "pair_rows": len(rows)-1,
            "sha256": digest, "all_restrictions_match_on_common_dates": True,
            "days_distinct_choices_switches":
            {m: [len(s), len(set(s)), sum(u != v for u, v in zip(s, s[1:]))] for m, s in sequence.items()}}


def main(root):
    for name, digest in INPUTS.items():
        check(sha256((root/name).read_bytes()).hexdigest() == digest, "checksum: "+name)
    with ZipFile(root/"geometry.zip") as geo:
        grid(geo)
    with ZipFile(root/"R3_inversions.zip") as archive:
        full, short = {}, {}
        for path in sorted(archive.namelist()):
            if path.startswith("R3_inversions/") and path.endswith(".res"):
                key = Path(path).stem
                target, nz = (short, 61) if key.endswith("_notop") else (full, 71)
                a = np.fromstring(archive.read(path), sep=" ").reshape(50, 42, nz)
                check(np.all(np.isfinite(a) & (a > 0)), "invalid field")
                target[key] = a
        check((len(full), len(short)) == (40, 7), "file counts")
        result = {"full": layout(full, 71), "notop": layout(short, 61),
                  "all_four_horizontal_signs_equal_at_center": True,
                  "all_center_profiles_change_on_z_reversal": True,
                  "electrode_depth_reversals": ["25-48", "73-96"],
                  "registration": register(full, short)}
        with localcontext() as ctx:
            ctx.prec = 45
            result["actions"] = actions(archive, full)
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Usage: python audit_r3.py ZIP_DIRECTORY")
    main(Path(sys.argv[1]))
