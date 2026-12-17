"""Offline map registration; needs only Python stdlib, marker_pixels.csv and build.py.

Primary: WRR Fig. 1d for F1, Fig. 5 for F2. Fig. 5 F1 is also preserved.
No ERT measurements are read for registration or for selection of a layout.
"""
from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from math import sqrt
from pathlib import Path

from build import BASE, HOLES, ORIGIN, require, table

# Thalund-Hansen (2023), thesis, pp. 10-11. 39.18 m reference surface.
# Intervals are descriptive, not a statement of dose, actual spread or per-well depth.
DEPTHS = {"F1": (13.0, 17.0), "F2": (13.75, 16.25)}
O = complex(*ORIGIN)
CONTROL = [complex(e, n) - O for e, n, top in HOLES.values()]


def similarity(p, t):
    # y has already been reflected to make positive up.
    pc, tc = sum(p)/len(p), sum(t)/len(t)
    coeff = sum((z-pc).conjugate()*(u-tc) for z, u in zip(p, t)) / sum(abs(z-pc)**2 for z in p)
    return lambda z: coeff*(z-pc) + tc


def affine(p, t):
    pc, tc = sum(p)/len(p), sum(t)/len(t)
    pp, tt = [z-pc for z in p], [u-tc for u in t]
    a = sum(z.real*z.real for z in pp)
    b = sum(z.real*z.imag for z in pp)
    d = sum(z.imag*z.imag for z in pp)
    q = sum(z.real*u for z, u in zip(pp, tt))
    r = sum(z.imag*u for z, u in zip(pp, tt))
    c1, c2 = (q*d - r*b)/(a*d - b*b), (r*a - q*b)/(a*d - b*b)
    return lambda z: c1*(z-pc).real + c2*(z-pc).imag + tc


def rms(xs):
    return sqrt(sum(x*x for x in xs) / len(xs))


def fmt(x):
    return f"{x:.6f}"


def leave_one_out(method, p, t):
    return [method(p[:j] + p[j+1:], t[:j] + t[j+1:]) for j in range(len(p))]


def register(out, pixels):
    raw = defaultdict(list)
    with pixels.open(encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            group = raw[row["figure"], row["group"]]
            require(int(row["index"]) == 1 + len(group), "Unexpected marker order")
            group.append(complex(float(row["px"]), -float(row["py"])))
    require({k: len(v) for k, v in raw.items()} ==
            {("1d", "E"): 9, ("5", "E"): 9, ("1d", "F1"): 7, ("5", "F1"): 7, ("5", "F2"): 14},
            "Unexpected marker count")
    out.mkdir(parents=True, exist_ok=True)
    primary, alt = [], []
    header = ("event source_id figure row_from_north x_m y_m depth_min_m depth_max_m "
              "easting_m northing_m affine_x_m affine_y_m affine_shift_m loo_max_shift_m")
    with table(out, "registration", "figure transform n_holes rms_m max_m loo_rms_m loo_max_m "
               "max_source_loo_shift_m") as diagnostics, table(
               out, "registration_controls", "figure hole expected_x_m expected_y_m "
               "similarity_x_m similarity_y_m residual_m loo_residual_m") as controls:
        for fig in ("1d", "5"):
            p, t = raw[fig, "E"], CONTROL
            for method in (similarity, affine):
                tr = method(p, t)
                loo = leave_one_out(method, p, t)
                err = [abs(tr(z) - u) for z, u in zip(p, t)]
                cv = [abs(fn(z) - u) for z, u, fn in zip(p, t, loo)]
                group = raw[fig, "F1" if fig == "1d" else "F2"]
                drift = max(abs(fn(z) - tr(z)) for fn in loo for z in group)
                diagnostics([fig, method.__name__, len(p), *map(fmt, (rms(err), max(err), rms(cv),
                                                                     max(cv), drift))])
                if method is similarity:
                    for j, (z, u) in enumerate(zip(p, t)):
                        controls([fig, f"E{j+1}", *map(fmt, (u.real, u.imag, tr(z).real, tr(z).imag,
                                                             err[j], cv[j]))])
            sim, aff = similarity(p, t), affine(p, t)
            loo = leave_one_out(similarity, p, t)
            for event in ("F1", "F2"):
                for i, px in enumerate(raw.get((fig, event), []), start=1):
                    xy, xy_alt = sim(px), aff(px)
                    xy_map = xy + O
                    uncertainty = max(abs(fn(px) - xy) for fn in loo)
                    # Only F1 has an identified correspondence to labelled IPs (thesis Fig. 4).
                    # F2_mNN are local west-to-east map identifiers, NOT field IDs IPnR.
                    label = f"IP{i}" if event == "F1" else f"F2_m{i:02d}"
                    row = (1 if i <= 4 else 2) if event == "F1" else (1 if i <= 5 else 2 if i <= 9 else 3)
                    item = [event, label, fig, row, fmt(xy.real), fmt(xy.imag), *DEPTHS[event],
                            fmt(xy_map.real), fmt(xy_map.imag), fmt(xy_alt.real), fmt(xy_alt.imag),
                            fmt(abs(xy_alt - xy)), fmt(uncertainty)]
                    (alt if event == "F1" and fig == "5" else primary).append(item)
    with table(out, "sources", header) as write:
        for row in primary:
            write(row)
    with table(out, "sources_F1_alternative", header + " difference_from_1d_m") as write:
        for row, ref in zip(alt, primary[:7]):
            require(row[1] == ref[1], "Map marker mismatch")
            delta = abs(complex(*map(float, row[4:6])) - complex(*map(float, ref[4:6])))
            write([*row, fmt(delta)])
    print("Digitized primary locations:", len(primary), "alternate F1 locations:", len(alt))
    print("Tables written to:", out.resolve())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pixels", type=Path, default=BASE / "marker_pixels.csv")
    parser.add_argument("--out", type=Path, default=BASE)
    args = parser.parse_args()
    register(args.out, args.pixels)

