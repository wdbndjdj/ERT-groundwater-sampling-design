"""Reconstruct Farum electrode, ERT, and common-quadrupole tables, offline.

Uses only the Python standard library. Run from any directory:
    python build.py --out NEW_DIRECTORY
    python build.py --out NEW_DIRECTORY --archive /path/to/inversion_inputs.zip
There is no inversion, fitting, or selection by predictive response.
"""
from __future__ import annotations

import argparse
import csv
from collections import defaultdict, namedtuple
from contextlib import contextmanager
from hashlib import sha256
from math import dist, isfinite, pi
from pathlib import Path
from statistics import median
from zipfile import ZipFile

BASE = Path(__file__).resolve().parent
LINES = {"TZ": (6, 7, 8, 9), "NS": (2, 5, 7), "DS": (1, 2, 3, 4)}
CONTRASTS = [(1, 3), (3, 4), (3, 5), (3, 6), (3, 7), (3, 8),
             (7, 8), (8, 9), (8, 10)]
# Reference values from TX2; require every role in every row to match exactly
# at the printed millimetre resolution. Depth is positive downward in metres.
# Hole labels follow WRR Sect. 2.4.1 and along-profile order in TX2.
HOLES = {
    1: (711331.338, 6191128.427, 10.45),
    2: (711333.725, 6191128.936, 10.60),
    3: (711335.951, 6191129.556, 10.90),
    4: (711338.432, 6191130.091, 10.45),
    5: (711333.048, 6191131.945, 10.60),
    6: (711329.911, 6191133.725, 10.75),
    7: (711332.500, 6191134.684, 10.60),
    8: (711334.896, 6191135.502, 10.60),
    9: (711337.275, 6191135.982, 10.60),
}
ORIGIN = HOLES[7][:2]
FIRST25 = ("xA xB xM xN dA dB dM dN UTMxA UTMxB UTMxM UTMxN "
           "UTMyA UTMyB UTMyM UTMyN sA sB sM sN Res Rho Dev ResFlag Ngates").split()
LAST9 = "NPulses Current WaveType AcqDelay ResInt IPtime SPIP Tstart Tend".split()
Row = namedtuple("Row", "lineno resistance rho")


def require(cond, reason):
    if not cond:
        raise ValueError(reason)


@contextmanager
def table(out, basename, header):
    with (out / (basename + ".csv")).open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header.split())
        yield w.writerow


def holes_of(q):
    return tuple((i - 1) // 32 + 1 for i in q)


def keystr(q):
    return "-".join(map(str, q))


def reciprocal_group(q):
    return min(q, q[2:] + q[:2])


def canonical(ids):
    a, b, m, n = ids
    s = (-1 if a > b else 1) * (-1 if m > n else 1)
    return tuple(sorted((a, b)) + sorted((m, n))), s


def config(q):
    a, b, m, n = holes_of(q)
    if a == b == m == n:
        return "SB"
    if a == b and m == n:
        return "AB-MN"
    if {a, b} == {m, n}:
        return "AM-BN"
    raise ValueError(f"Unexpected configuration: {q}")


def make_electrodes(out):
    lut = {}
    with table(out, "electrodes",
               "electrode_id hole level_down easting_m northing_m depth_m x_m y_m z_m") as write:
        for h, (e, n, top) in HOLES.items():
            for j in range(32):
                i = (h - 1) * 32 + j + 1
                depth = round(top + 0.3 * j, 2)
                lut[e, n, depth] = i
                write([i, f"E{h}", j + 1, f"{e:.3f}", f"{n:.3f}", f"{depth:.2f}",
                       f"{e-ORIGIN[0]:.3f}", f"{n-ORIGIN[1]:.3f}", f"{-depth:.2f}"])
    return lut


def fullspace(points):
    def d(i, j):
        return 1.0 / dist(points[i], points[j])
    return (d(0, 2) - d(0, 3) - d(1, 2) + d(1, 3)) / (4.0 * pi)


def p95(samples):
    s = sorted(samples)
    u = 0.95 * (len(s) - 1)
    a = int(u)
    return s[a] + (u - a) * (s[a+1] - s[a])


def read_archive(out, archive, lookup):
    with (BASE / "inputs.csv").open(encoding="utf-8", newline="") as f:
        manifest = list(csv.DictReader(f))
    require(len(manifest) == 21, "Expected 21 transect rounds")
    readings, dates, seen_electrodes = {}, {}, set()
    with ZipFile(archive) as z, table(
            out, "measurements",
            "line round date tx2_line A B M N res_ohm rho_ohm_m dev res_flag current_A "
            "on_transect usable q_key family_key polarity") as record, table(
            out, "coverage",
            "line round quality header UTMx rows in_range off_line off_line_in_range usable "
            "n_SB n_AB_MN n_AM_BN reciprocal_pairs no_E7 n_electrodes "
            "median_abs_current_A p95_relerr_profile p95_relerr_UTM") as cover:
        for src in manifest:
            line, r = src["line"], int(src["round"])
            require(line in LINES and (line, r) not in readings, "Duplicate or invalid input")
            date = src["date"]
            require(dates.setdefault(r, date) == date, "Inconsistent date")
            data = z.read(src["member"])
            require(len(data) == int(src["bytes"]) and sha256(data).hexdigest() == src["sha256"],
                    "Unexpected TX2 member: " + src["member"])
            lines = data.decode("ascii").splitlines()
            header = lines[0].split()
            require(not header or (header[:25] == FIRST25 and header[-9:] == LAST9),
                    "TX2 layout changed")
            rows, raw_keys, seen, axes = {}, set(), set(), set()
            in_range = off = off_in_range = 0
            ep, eu, currents = [], [], []
            for lineno, text in enumerate(lines[1:], 2):
                tokens = text.split()
                fields = [float(x) for x in tokens[:25]]
                current = float(tokens[-8])
                # 25 leading fields, M/gate/std/IPflag per gate, mdly, nine trailing fields.
                require(len(tokens) == 35 + 4 * fields[24] and all(map(isfinite, fields))
                        and isfinite(current), f"Invalid TX2 columns {line} R{r}:{lineno}")
                require(fields[16:20] == [0., 0., 0., 0.], "Nonzero surface datum")
                points, profile, ids = [], [], []
                for j in range(4):
                    ax, ay = fields[8 + j], fields[12 + j]
                    axes.add("northing" if ax > ay else "easting")
                    xyz = (min(ax, ay), max(ax, ay), -fields[4+j])
                    i = lookup[xyz]
                    ids.append(i)
                    points.append(xyz)
                    profile.append((fields[j], xyz[2]))
                require(len(set(ids)) == 4, "Repeated electrode")
                seen_electrodes.update(ids)
                q, sign = canonical(ids)
                require(q not in raw_keys, f"Within-line duplicate: {line}, {r}, {q}")
                raw_keys.add(q)
                R, rho, dev, flag = fields[20:24]
                require(flag in (0., 1.) and ((flag == 0) == (1 <= rho <= 1000)),
                        "Flag and paper's manual window disagree")
                on_line = set(holes_of(q)).issubset(LINES[line])
                if not on_line:
                    require((line, r) == ("NS", 8) and set(holes_of(q)) == {6},
                            "Unexpected out-of-line data")
                in_range += int(flag == 0)
                off += int(not on_line)
                off_in_range += int(not on_line and flag == 0)
                usable = on_line and flag == 0
                if usable:
                    require(R != 0. and current != 0., "Zero DC value after flagging")
                    gu, gp = fullspace(points), fullspace(profile)
                    require(min(gu*R, gp*R) > 0., "Geometric polarity mismatch")
                    ep.append(abs(gp*rho/R - 1.))
                    eu.append(abs(gu*rho/R - 1.))
                    currents.append(abs(current))
                    rows[q] = Row(lineno, sign*R, rho)
                    seen.update(q)
                record([line, r, date, lineno, *ids, R, rho, dev, int(flag), current,
                        int(on_line), int(usable), keystr(q), keystr(reciprocal_group(q)), sign])
            require(len(axes) == 1, "Inconsistent UTM ordering within file")
            readings[line, r] = rows
            cover([line, r, src["quality"], "present" if header else "blank", axes.pop(),
                   len(lines)-1, in_range, off, off_in_range, len(rows),
                   *(sum(config(q) == family for q in rows) for family in ("SB", "AB-MN", "AM-BN")),
                   len(rows) - len({reciprocal_group(q) for q in rows}),
                   sum(7 not in holes_of(q) for q in rows), len(seen),
                   f"{median(currents):.7g}", f"{p95(ep):.7g}", f"{p95(eu):.7g}"])
    require(seen_electrodes == set(range(1, 289)), "Expected all 288 electrodes")
    return readings, dates


def summarize(qset):
    return [len(qset), len({reciprocal_group(q) for q in qset}),
            sum(7 not in holes_of(q) for q in qset),
            sum(config(q) != "SB" for q in qset),
            sum(config(q) != "SB" and 7 not in holes_of(q) for q in qset)]


def overlaps(out, readings, dates):
    with table(out, "overlap", "round line_i line_j common_quadrupoles same_R same_R_and_rho") as write:
        for r in sorted(dates):
            for i, l0 in enumerate(LINES):
                for l1 in list(LINES)[i+1:]:
                    if (l0, r) in readings and (l1, r) in readings:
                        d0, d1 = readings[l0, r], readings[l1, r]
                        common = d0.keys() & d1.keys()
                        require(all(config(q) == "SB" for q in common), "Expected shared wells only")
                        write([r, l0, l1, len(common),
                               sum(d0[q].resistance == d1[q].resistance for q in common),
                               sum(d0[q][1:] == d1[q][1:] for q in common)])


def match(out, readings, dates):
    panels = {}
    with table(out, "pairs", "contrast line before after date_before date_after tx2_before_line "
               "tx2_after_line A B M N res_before_ohm res_after_ohm rho_before_ohm_m "
               "rho_after_ohm_m configuration holes touches_E7 q_key family_key also_lines") as write, table(
               out, "pair_counts", "contrast line n_q n_family n_q_no_E7 n_crosshole n_crosshole_no_E7") as counts:
        for a, b in CONTRASTS:
            contrast = f"R{a}_R{b}"
            by_q = defaultdict(list)
            for line in LINES:
                if (line, a) not in readings or (line, b) not in readings:
                    continue
                shared = readings[line, a].keys() & readings[line, b].keys()
                counts([contrast, line, *summarize(shared)])
                for q in shared:
                    by_q[q].append(line)
            counts([contrast, "merged", *summarize(by_q)])
            panels[contrast] = set(by_q)
            for q, valid_lines in sorted(by_q.items()):
                line = valid_lines[0]
                left, right = readings[line, a][q], readings[line, b][q]
                require(left.resistance * right.resistance > 0., "Sign reversal in matched data")
                hs = sorted(set(holes_of(q)))
                write([contrast, line, a, b, dates[a], dates[b], left.lineno, right.lineno, *q,
                       left.resistance, right.resistance, left.rho, right.rho, config(q),
                       "-".join(f"E{h}" for h in hs), int(7 in hs), keystr(q),
                       keystr(reciprocal_group(q)), "|".join(valid_lines[1:])])
    with table(out, "common_support", "q_key family_key A B M N holes configuration touches_E7 "
               "in_R1_R3 in_R3_R5 in_R8_R10 in_R7_R8") as write:
        for q in sorted(panels["R3_R4"] & panels["R8_R9"]):
            hs = sorted(set(holes_of(q)))
            write([keystr(q), keystr(reciprocal_group(q)), *q, "-".join(f"E{h}" for h in hs),
                   config(q), int(7 in hs), *(int(q in panels[p]) for p in
                                            ("R1_R3", "R3_R5", "R8_R10", "R7_R8"))])
    return panels


def build(out, archive):
    out.mkdir(parents=True, exist_ok=True)
    lookup = make_electrodes(out)
    readings, dates = read_archive(out, archive, lookup)
    overlaps(out, readings, dates)
    panels = match(out, readings, dates)
    print("TX2 inputs:", len(readings), "electrodes:", len(lookup))
    print("Eligible line readings before overlap consolidation:", sum(map(len, readings.values())))
    print("Merged paired counts:", {k: len(v) for k, v in panels.items()})
    common = panels["R3_R4"] & panels["R8_R9"]
    print("Common to both injection contrasts:", len(common),
          "also in baseline contrast:", len(common & panels["R1_R3"]))
    print("Tables written to:", out.resolve())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=BASE / "selected_tx2.zip")
    parser.add_argument("--out", type=Path, default=BASE)
    args = parser.parse_args()
    build(args.out, args.archive)

