"""Read-only, solver-free replay of all protocol 16 certificates.

Run from study/q1: python -B thresholds/check.py --out thresholds/reproduced
Only aggregate diagnostics go to stdout. No unique LP witness is assumed.
"""
import argparse
from collections import Counter
import csv
from fractions import Fraction as Q
from itertools import combinations, product
import json
from math import lcm
from operator import sub
from pathlib import Path

import cape
import rifle
import tank


CAPE = {f"cape_{width}_{readout}" for width in (4, 2, 1) for readout in ("block", "point")}
GRID = {"K", "Z", "upper"}
POLICIES = {
    "cape_4_block": GRID | {"B", "F", "ZK", "smooth", "uniform", "persistence"}
                    | {f"feedback{k}_{t}" for k in (4, 13) for t in ("strict", "close")},
    "tank": set("K F repeat_K repeat_F upper extremes lower uniform current_water".split()),
    "rifle": set("upper outer lower uniform full_previous own_two frozen_first".split()),
}
COUNTS = {
    "tank": {w: 24 for w in ("W3", "W14", "W19", "W20", "W25", "W36")},
    "rifle": {"CD-06": 29, "CD-15": 39},
}
SUMMARY = ("panel fixed policy occasions wells thresholds shortfall best_fixed_shortfall "
           "fixed_pure_dominators minimum_pure_deficit best_threshold_advantage D exact_D").split()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def distinct(items):
    obj = dict(items)
    require(len(items) == len(obj), "duplicate JSON key")
    return obj


def table(path, columns):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        src = csv.DictReader(stream)
        require(sorted(src.fieldnames or []) == sorted(columns), f"{path.name}: columns")
        rows = list(src)
    require(all(None not in row and None not in row.values() for row in rows), f"{path.name}: width")
    return rows


def area(levels, curve):
    return sum((b-a)*h for a, b, h in zip(levels, levels[1:], curve))


def reconstruct(rows, levels, pairs, policies, sites):
    # Histograms are over the realized maximum BEFORE averaging policy draws.
    captures = {name: Counter() for name in policies | {"maximum"}}
    fixed = {w: [Counter() for _ in pairs] for w in sites}
    for w, _, weight, y, laws in rows:
        captures["maximum"][max(y)] += weight
        values = {(i, j): max(y[i], y[j]) for i, j in pairs}
        for k, pair in enumerate(pairs):
            fixed[w][k][values[pair]] += weight
        for name, law in laws.items():
            require(sum(law.values()) == 1, f"{name}: pair-law mass")
            for pair, probability in law.items():
                require(isinstance(probability, Q) and probability > 0 and pair in values,
                        f"{name}: pair-law support")
                captures[name][values[pair]] += weight * probability

    def survival(hist):
        # Subtract the entire atom at s before recording H(s): strictly >, not >=.
        mass = sum(hist.values())
        curve = []
        for s in levels:
            mass -= hist[s]
            curve.append(mass)
        require(mass == 0 and area(levels, curve) == sum(v*p for v, p in hist.items()),
                "integrated survival does not recover direct mean")
        return curve

    curves = {name: survival(hist) for name, hist in captures.items()}
    maximum = captures["maximum"]
    shortfalls = {}
    for name in policies:
        direct = sum(v*p for v, p in maximum.items()) - sum(v*p for v, p in captures[name].items())
        gap = list(map(sub, curves["maximum"], curves[name]))
        require(min(gap) >= 0 and area(levels, gap) == direct, f"{name}: integrated shortfall")
        shortfalls[name] = direct
    by_site = [survival(hist) for w in sites for hist in fixed[w]]
    pooled = [survival(sum(group, Counter())) for group in zip(*(fixed[w] for w in sites))]
    return curves, shortfalls, pooled, by_site


def sparse(raw, size):
    result = {int(k): Q(v) for k, v in raw.items()}
    require(all(str(int(k)) == k and 0 <= int(k) < size for k in raw)
            and all(p > 0 for p in result.values()), "invalid sparse support")
    return result


def certificate(a, h, fixed, groups):
    """Every primal column and every dual row, using exact rationals."""
    x = sparse(a["strategy"], len(fixed))
    u = sparse(a["utility"], len(h))
    require(all(sum(x.get(i, 0) for i in g) == 1 for g in groups), "primal mass")
    require(sum(u.values()) == 1, "dual mass")
    d = Q(a["D"])
    gaps = [v - sum(p*fixed[i][j] for i, p in x.items()) for j, v in enumerate(h)]
    require(max(gaps) == d >= 0, "primal bound")
    reward = lambda curve: sum(p*curve[j] for j, p in u.items())
    scores = [reward(curve) for curve in fixed]
    best = [max(scores[i] for i in g) for g in groups]
    require(reward(h) - sum(best) == d, "dual bound")
    require(all(gaps[j] == d for j in u)
            and all(scores[i] == b for g, b in zip(groups, best) for i in g if i in x),
            "complementary slackness")
    return d


def compare_mode(mode, block, pairs, levels, curves, fixed, shortfalls, summary, counts):
    # One group for common pairs; otherwise one per well, with weights already
    # included in fixed. Integer scaling makes pure-rule enumeration inexpensive.
    n = len(pairs)
    groups = [range(i, i+n) for i in range(0, len(fixed), n)]
    scale = lcm(*(v.denominator for c in [*fixed, *curves.values()] for v in c))
    scaled = lambda c: [v.numerator * (scale // v.denominator) for v in c]
    ints = [scaled(c) for c in fixed]
    plans = {plan: list(map(sum, zip(*(ints[i] for i in plan)))) for plan in product(*groups)}
    envelope = [Q(max(column), scale) for column in zip(*plans.values())]
    best_loss = area(levels, curves["maximum"]) - sum(
        max(area(levels, fixed[i]) for i in group) for group in groups)
    require(set(block) == set(shortfalls), f"{mode}: policy list")
    results = {}
    for name, a in block.items():
        h = curves[name]
        d = certificate(a, h, fixed, groups)
        integer_h = scaled(h)
        deficits = {plan: max(map(sub, integer_h, v)) for plan, v in plans.items()}
        dom = {plan for plan, delta in deficits.items() if delta == 0}
        single = Q(min(deficits.values()), scale)
        threshold = max(map(sub, h, envelope))
        require(0 <= threshold == Q(a["pure_threshold"]) <= d <= single == Q(a["best_single_rule"]),
                f"{name}: pure bounds")
        require(len(dom) == a["dominating"] == len(a["dominators"])
                and dom == set(map(tuple, a["dominators"])), f"{name}: pure dominators")
        row = summary.pop((mode, name))
        require(tuple(int(row[k]) for k in SUMMARY[3:6]) == counts
                and int(row["fixed_pure_dominators"]) == len(dom)
                and Q(row["exact_D"]) == d, f"{name}: summary counts or exact D")
        for key, value in (("shortfall", shortfalls[name]), ("best_fixed_shortfall", best_loss),
                           ("minimum_pure_deficit", single), ("best_threshold_advantage", threshold),
                           ("D", d)):
            require(float(row[key]) == float(value), f"{name}: summary {key}")
        results[name] = d
    return results, envelope


def verify(panel, rows, out, summary):
    policies = POLICIES.get(panel, GRID)
    counts = COUNTS.get(panel, {"MLS": 15})
    sites = sorted(counts)
    n = 13 if panel in CAPE else 3
    pairs = list(combinations(range(n), 2))
    require(Counter(w for w, *_ in rows) == counts and len({r[:2] for r in rows}) == len(rows),
            "occasions or well composition")
    for w, _, weight, y, laws in rows:
        require(weight == Q(1, len(sites)*counts[w]) and len(y) == n
                and all(isinstance(v, Q) and v >= 0 for v in y) and set(laws) == policies,
                "adapter weights, responses or policy set")
    levels = sorted({Q(0)} | {v for _, _, _, y, _ in rows for v in y})
    require(len(levels) == {"tank": 265, "rifle": 106}.get(panel, 49), "breakpoint count")
    obj = json.loads((out / f"{panel}.json").read_bytes(), object_pairs_hook=distinct)
    modes = {"common"} if len(sites) == 1 else {"common", "by_well"}
    require(set(obj) == modes | {"levels", "pairs", "sites", "threshold_convention"}
            and obj["sites"] == sites and list(map(tuple, obj["pairs"])) == pairs
            and list(map(Q, obj["levels"])) == levels
            and obj["threshold_convention"] == "strictly greater; zero-based indices",
            "threshold or pair metadata")
    curves, losses, common, separate = reconstruct(rows, levels, pairs, policies, sites)
    checks, result = {}, {}
    for mode in sorted(modes):
        fixed = common if mode == "common" else separate
        result[mode], checks["best_" + mode] = compare_mode(
            mode, obj[mode], pairs, levels, curves, fixed, losses, summary,
            (len(rows), len(sites), len(levels)))
    require(not summary, "extra summary rows")
    checks.update(curves, threshold=levels)
    data = table(out / f"{panel}.csv", checks)
    require(len(data) == len(levels) and all([Q(r[k]) for r in data] == c for k, c in checks.items()),
            "tabulated threshold curves")
    if panel in CAPE:
        require(all(result["common"][k] == 0 for k in GRID), "grid regression")
    else:
        require(all(result["by_well"][k] <= result["common"][k] for k in policies),
                "well-specific relaxation")
    return result


def main(out):
    records = {}
    for adapter, expected in ((cape, CAPE), (tank, {"tank"}), (rifle, {"rifle"})):
        batch = adapter.panels()
        require(set(batch) == expected, "adapter panel set")
        records.update(batch)
    summary = {panel: {} for panel in records}
    for row in table(out / "summary.csv", SUMMARY):
        block = summary[row["panel"]]
        key = row["fixed"], row["policy"]
        require(key not in block, "duplicate summary row")
        block[key] = row
    total = positive = 0
    for panel, rows in records.items():
        try:
            result = verify(panel, rows, out, summary[panel])
        except Exception as exc:
            raise ValueError(f"{panel}: {exc}") from exc
        for mode, values in result.items():
            nonzero = [f"{k}={v}" for k, v in values.items() if v]
            print(f"{panel}/{mode}: {len(values)} verified; D>0:", ", ".join(nonzero) or "none")
            total += len(values)
            positive += len(nonzero)
    require(total == 60, "certificate count")
    print(f"PASS: {len(records)} panels, {total} certificates ({positive} positive, {total-positive} zero); "
          "18 Cape K/Z/upper comparisons all zero.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True, help="directory of existing certificates")
    main(parser.parse_args().out)
