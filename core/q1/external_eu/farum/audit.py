"""Independent TX2 audit of R1/3, R3/4 and R8/9. No forward, inverse or layout model.

Reads the actual selected TX2 members and verifies exported pair identities and
values, without importing build.py. Alternative masks describe data support only.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import math
from collections import Counter, defaultdict, namedtuple
from pathlib import Path
from statistics import quantiles
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
LINES = {"TZ": {6, 7, 8, 9}, "NS": {2, 5, 7}, "DS": {1, 2, 3, 4}}
CONTRASTS = [(1, 3), (3, 4), (8, 9)]
MASKS = ["on_line", "log_abs_defined", "sign_stable", "positive_no_window", "manual_window"]
Obs = namedtuple("Obs", "n raw_id res rho flag")
Match = namedtuple("Match", "line start end")


def ensure(ok, reason):
    if not ok:
        raise ValueError(reason)


def holes(q):
    return sorted({(k-1)//32 + 1 for k in q})


def qid(q):
    return "-".join(str(i) for i in q)


def coord(e, n, z):
    # Use integer millimetres to match printed TX2 geometry.
    return tuple(round(1000*float(t)) for t in (e, n, z))


def read_csv(path):
    with path.open("r", encoding="utf-8", newline="") as f:
        yield from csv.DictReader(f)


def write_csv(out, name, rows):
    with (out / (name + ".csv")).open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def inputs(root, data):
    xyz = {int(row["electrode_id"]): coord(row["easting_m"], row["northing_m"], row["depth_m"])
           for row in read_csv(data / "electrodes.csv")}
    lookup = {v: k for k, v in xyz.items()}
    ensure(len(xyz) == len(lookup) == 288, "Invalid electrode table")
    observed = defaultdict(dict)
    off_line = Counter()
    with ZipFile(root / "selected_tx2.zip") as z:
        for src in read_csv(root / "inputs.csv"):
            r, line = int(src["round"]), src["line"]
            if r not in (1, 3, 4, 8, 9):
                continue
            body = z.read(src["member"])
            ensure(hashlib.sha256(body).hexdigest() == src["sha256"], "TX2 hash changed")
            for n, s in enumerate(body.splitlines()[1:], start=2):
                vals = s.split()
                ids = []
                for j in range(4):
                    east, north = sorted((float(vals[8+j]), float(vals[12+j])))
                    ids.append(lookup[coord(east, north, -float(vals[4+j]))])
                raw_id = tuple(ids)
                ensure(len(set(raw_id)) == 4, "Repeated electrode")
                if not set(holes(raw_id)).issubset(LINES[line]):
                    off_line[r, line, tuple(holes(raw_id))] += 1
                    continue
                a, b, m, v = raw_id
                q = min(a, b), max(a, b), min(m, v), max(m, v)
                # Independently orient the observed signed transfer resistance.
                resistance, rho, _, flag = (float(x) for x in vals[20:24])
                current = float(vals[-8])
                ensure(all(math.isfinite(x) for x in (resistance, rho, current)) and current != 0,
                       "Nonfinite DC or zero current")
                if a > b:
                    resistance = -resistance
                if m > v:
                    resistance = -resistance
                ensure(q not in observed[r, line], "Within-line collision")
                observed[r, line][q] = Obs(n, raw_id, resistance, rho, flag)
    ensure(off_line == {(8, "NS", (6,)): 28}, "Unexpected off-line inputs")
    return xyz, observed


def geometry(xyz, q):
    a, b, m, n = [xyz[i] for i in q]
    terms = [1000/math.dist(a, m), -1000/math.dist(b, m),
             1000/math.dist(b, n), -1000/math.dist(a, n)]
    s = math.fsum(terms)
    return s/(4*math.pi), abs(s)/math.fsum(map(abs, terms))


def select(xyz, observed):
    geo, panels = {}, {}
    for before, after in CONTRASTS:
        groups = {mask: {} for mask in MASKS}
        for line in LINES:
            left, right = observed[before, line], observed[after, line]
            for q in left.keys() & right.keys():
                a, b = left[q], right[q]
                if q not in geo:
                    geo[q] = geometry(xyz, q)
                g, _ = geo[q]
                nonzero = a.res != 0 and b.res != 0 and g != 0
                sign_stable = nonzero and a.res*b.res > 0
                positive = (sign_stable and min(a.rho, b.rho) > 0 and a.res*g > 0 and b.res*g > 0)
                manual = positive and 1 <= min(a.rho, b.rho) and max(a.rho, b.rho) <= 1000
                ensure(manual == (a.flag == b.flag == 0), "Unexpected manual flags")
                for mask, ok in zip(MASKS, (True, nonzero, sign_stable, positive, manual)):
                    if ok:
                        groups[mask].setdefault(q, Match(line, a, b))
        panels[f"R{before}_R{after}"] = groups
    return geo, panels


def confirm(data, panels):
    maps = {k: dict(v["manual_window"]) for k, v in panels.items()}
    for row in read_csv(data / "pairs.csv"):
        tag = row["contrast"]
        if tag not in maps:
            continue
        q = tuple(int(row[s]) for s in "ABMN")
        line, a, b = maps[tag].pop(q)
        ensure(row["q_key"] == qid(q) and row["line"] == line, "Mismatched pair")
        for suffix, obs in [("before", a), ("after", b)]:
            ensure(int(row[f"tx2_{suffix}_line"]) == obs.n, "Lineage mismatch")
            ensure(float(row[f"res_{suffix}_ohm"]) == obs.res, "Signed resistance mismatch")
            ensure(float(row[f"rho_{suffix}_ohm_m"]) == obs.rho, "Apparent resistivity mismatch")
    ensure(not any(maps.values()), "Missing pairs")


def p95(seq):
    return quantiles(seq, n=100, method="inclusive")[94]


def fmt(x):
    return f"{x:.9g}"


def geometry_stats(geo, keys):
    K = [abs(1/geo[q][0]) for q in keys if geo[q][0] != 0]
    eta = [geo[q][1] for q in keys]
    return dict(n_g_zero=len(keys)-len(K), eta_min=fmt(min(eta)),
                n_eta_lt_1e_3=sum(x < 0.001 for x in eta), abs_K_p95_m=fmt(p95(K)),
                abs_K_max_m=fmt(max(K)), n_abs_K_gt_10000_m=sum(x > 10000 for x in K))


def write_checks(out, geo, panels):
    summary = []
    for tag, masks in panels.items():
        for mask, panel in masks.items():
            rows = list(panel.values())
            pairs = [(u.start, u.end) for u in rows]
            stats = dict(contrast=tag, mask=mask, n_q=len(rows),
                         n_no_E7=sum(7 not in holes(q) for q in panel),
                         n_order_swaps=sum(a.raw_id != b.raw_id for a, b in pairs),
                         n_sign_reversals=sum(a.res*b.res < 0 for a, b in pairs),
                         n_zero_R_endpoint=sum(a.res*b.res == 0 for a, b in pairs),
                         **geometry_stats(geo, panel))
            logs = [abs(math.log(b.rho/a.rho) - math.log(b.res/a.res))
                    for a, b in pairs if a.res*b.res > 0 and min(a.rho, b.rho) > 0]
            stats.update(n_log_comparable=len(logs), abs_log_discrepancy_p95=fmt(p95(logs)),
                         abs_log_discrepancy_max=fmt(max(logs)))
            summary.append(stats)
    write_csv(out, "audit_pairs", summary)
    joint, details = [], []
    for mask in MASKS:
        ctl, first, second = [panels[tag][mask] for tag in ("R1_R3", "R3_R4", "R8_R9")]
        both = first.keys() & second.keys()
        triple = both & ctl.keys()
        strict = {q for q in triple if ctl[q].line == first[q].line == second[q].line}
        ensure(all(first[q].line == second[q].line for q in both), "F1/F2 line disagreement")
        ensure(all(ctl[q].end == first[q].start for q in strict), "Conflict at common baseline")
        cross = {q for q in both if len(holes(q)) > 1}
        joint.append(dict(mask=mask, n_F1_F2=len(both), n_F1_F2_no_E7=sum(7 not in holes(q) for q in both),
                          n_F1_F2_crosshole=len(cross), n_F1_F2_and_control=len(triple),
                          n_strict_line_all=len(strict),
                          n_R3_value_conflict=sum(ctl[q].end.res != first[q].start.res for q in triple),
                          n_AB_changed=sum(first[q].start.raw_id[:2] != second[q].start.raw_id[:2] for q in both),
                          n_MN_changed=sum(first[q].start.raw_id[2:] != second[q].start.raw_id[2:] for q in both),
                          n_F1_F2_pre_sign_reversals=sum(first[q].start.res*second[q].start.res < 0 for q in both),
                          **geometry_stats(geo, both)))
        if mask == "manual_window":
            print("Manual window, both events:", len(both), "same-line with control:", len(strict))
            print("Cross-hole subset:", len(cross), geometry_stats(geo, cross))
        if mask == "on_line":
            for q in sorted(both):
                f, s = first[q], second[q]
                details.append(dict(q_key=qid(q), line=f.line, holes="-".join(f"E{i}" for i in holes(q)),
                                    touches_E7=int(7 in holes(q)), A=q[0], B=q[1], M=q[2], N=q[3],
                                    R3_ohm=f.start.res, R4_ohm=f.end.res, R8_ohm=s.start.res, R9_ohm=s.end.res,
                                    R3_tx2_line=f.start.n, R4_tx2_line=f.end.n,
                                    R8_tx2_line=s.start.n, R9_tx2_line=s.end.n,
                                    MN_swapped_between_events=int(f.start.raw_id[2:] != s.start.raw_id[2:]),
                                    g_1_m=fmt(geo[q][0]), eta=fmt(geo[q][1])))
        else:
            for row in details:
                q = tuple(row[c] for c in "ABMN")
                row[mask] = int(q in both)
                if q in both:
                    ensure(first[q].line == second[q].line == row["line"], "Mask changed selected line")
                if mask == "manual_window":
                    row["also_control"] = int(q in triple)
                    row["same_line_control"] = int(q in strict)
                    row["control_line"] = ctl[q].line if q in triple else ""
                    row["R3_unequal_across_lines"] = int(q in triple and ctl[q].end.res != first[q].start.res)
    write_csv(out, "audit_joint", joint)
    write_csv(out, "layout_support_audit", details)


def audit(root, data, out):
    out.mkdir(parents=True, exist_ok=True)
    xyz, observed = inputs(root, data)
    geo, panels = select(xyz, observed)
    confirm(data, panels)
    write_checks(out, geo, panels)
    print("Three exported contrasts agree with independently decoded primary TX2 values and line numbers.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=HERE)
    parser.add_argument("--out", type=Path, default=HERE)
    args = parser.parse_args()
    audit(HERE, args.data, args.out)

