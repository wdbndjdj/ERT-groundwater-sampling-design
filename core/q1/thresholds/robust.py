"""Protocol 17: one threshold utility against every (pair, reduced calendar).

Run after Cape sampling and feedback. Only summary.csv is an aggregate;
certificates.json is a private, locally regenerable witness log. Use --verify
instead of --out to check both bounds independently, without running any LP.
"""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from math import lcm
from pathlib import Path
import argparse
import csv
import json

if __package__:
    from . import cape, envelope
else:
    import cape, envelope

need = envelope.need
ZERO, ONE = F(0), F(1)
HERE = Path(__file__).resolve().parent
PIN = "6cdfd646153ced6d5133adbc61bc9af5d87f607359900808fc83d0c3e2994248"
FULL = {"ZK": F(4, 1215), "smooth": F(1, 210), "persistence": F(1, 6)}
FAMILIES = ("any", "run")
BUDGETS = range(5)


def daily(records, levels, pairs, policy):
    """Integer numerator of daily P(schedule > s) - I(fixed > s)."""
    scale = lcm(*(q.denominator for *_, laws in records for q in laws[policy].values()))
    gains = [[] for _ in pairs]
    for _, _, _, y, laws in records:
        expected = [sum(int(q * scale) for (a, b), q in laws[policy].items()
                        if max(y[a], y[b]) > s) for s in levels]
        for col, (a, b) in zip(gains, pairs, strict=True):
            z = max(y[a], y[b])
            col.append([h - scale * (z > s) for h, s in zip(expected, levels, strict=True)])
    return gains, scale


def column(gains, scale, rival):
    """Negated gain lets envelope.game use a zero reference."""
    pair, drop = rival
    keep = [row for i, row in enumerate(gains[pair]) if i not in drop]
    return [F(-sum(v), scale * len(keep)) for v in zip(*keep, strict=True)]


def separate(gains, scale, utility, family, budget):
    """Exact worst retained mean for each fixed pair over sizes 0,...,budget."""
    den = lcm(*(q.denominator for q in utility.values()))
    kernel = [(j, int(q * den)) for j, q in utility.items()]
    for e, block in enumerate(gains):
        z = [sum(row[j] * q for j, q in kernel) for row in block]
        n, total = len(z), sum(z)
        order = sorted(range(n), key=lambda i: -z[i])
        best = (F(total, den * scale * n), (e, ()))
        for k in range(1, budget + 1):
            if family == "any":
                drop = tuple(sorted(order[:k]))
            else:
                start = max(range(n-k+1), key=lambda i: sum(z[i:i+k]))
                drop = tuple(range(start, start+k))
            val = F(total - sum(z[i] for i in drop), den * scale * (n-k))
            best = min(best, (val, (e, drop)))
        yield best


def solve(gains, scale, pairs, dates, levels, policy, family, budget):
    active = [(e, ()) for e in range(len(pairs))]
    columns = [column(gains, scale, a) for a in active]
    log = []
    while True:
        cert, _ = envelope.game([ZERO] * len(levels), [columns])
        upper, utility = cert["D"], cert["utility"]
        worst = list(separate(gains, scale, utility, family, budget))
        lower = min(val for val, _ in worst)
        more = [a for val, a in worst if val < upper]
        need(lower <= upper and not set(more).intersection(active), "invalid separation")
        log.append(dict(active=len(active), lower=str(lower), upper=str(upper), added=len(more)))
        if not more:
            need(lower == upper, "open minimax gap")
            break
        active.extend(more)
        columns.extend(column(gains, scale, a) for a in more)
    adversary = []
    for k, q in cert["strategy"].items():
        e, drop = active[k]
        adversary.append(dict(pair=list(pairs[e]), removed=[dates[i] for i in drop], mass=str(q)))
    return dict(policy=policy, family=family, budget=budget, exact_D=str(upper),
                utility=[dict(threshold=str(levels[j]), mass=str(q)) for j, q in utility.items()],
                adversary=adversary, iterations=log)


def calendars(n, family, budget):
    # Independent enumeration; no sorting, separation oracle, or floating arithmetic.
    choices = [[()]]
    for k in range(1, budget + 1):
        choices.append(list(combinations(range(n), k)) if family == "any"
                       else [tuple(range(i, i+k)) for i in range(n-k+1)])
    return choices


def verify_case(records, levels, pairs, dates, proof):
    """Check the lower bound on every pure rival and the upper on every threshold."""
    name, family, b = (proof[k] for k in ("policy", "family", "budget"))
    target = F(proof["exact_D"])
    n = len(records)
    masks = calendars(n, family, b)
    admissible = {tuple(dates[i] for i in drop) for group in masks for drop in group}
    utility = {F(v["threshold"]): F(v["mass"]) for v in proof["utility"]}
    need(len(utility) == len(proof["utility"]) and set(utility) <= set(levels) and
         sum(utility.values()) == 1 and min(utility.values()) > 0, "utility law")
    # Evaluate the utility on each achieved response, BEFORE averaging tied pairs.
    u = {v: sum((q for s, q in utility.items() if v > s), ZERO) for v in levels}
    need(u[ZERO] == 0 and max(u.values()) <= 1, "utility range")
    schedule = [sum(q * u[max(y[i], y[j])] for (i, j), q in laws[name].items())
                for _, _, _, y, laws in records]
    floor = ONE
    for i, j in pairs:
        gain = [a - u[max(y[i], y[j])] for a, (_, _, _, y, _) in zip(schedule, records, strict=True)]
        den = lcm(*(x.denominator for x in gain))
        ints = [int(x * den) for x in gain]
        total = sum(ints)
        for k, group in enumerate(masks):
            worst = min(total - sum(ints[t] for t in omit) for omit in group)
            floor = min(floor, F(worst, den * (n-k)))
    # Reconstruct a signed distribution directly from the opposing mixture. This
    # does not use the integer matrix, restricted LP, or restricted-game value.
    diff = Counter()
    opponents = proof["adversary"]
    need(sum(F(a["mass"]) for a in opponents) == 1, "adversary mass")
    for a in opponents:
        pair, drop, q = tuple(a["pair"]), tuple(a["removed"]), F(a["mass"])
        need(pair in pairs and drop in admissible and q > 0, "inadmissible adversary")
        mass = q / (n - len(drop))
        for _, d, _, y, laws in records:
            if d in drop:
                continue
            diff[max(y[pair[0]], y[pair[1]])] -= mass
            for (i, j), prob in laws[name].items():
                diff[max(y[i], y[j])] += mass * prob
    need(sum(diff.values()) == 0, "mass imbalance")
    ceiling = max(sum((q for x, q in diff.items() if x > s), ZERO) for s in levels)
    need(ZERO <= floor == target == ceiling <= ONE, ("certificate", name, family, b, floor, target, ceiling))
    return dict(panel="cape_4_block", policy=name, family=family, budget=b, occasions=n,
                thresholds=len(levels), pairs=len(pairs), calendars=len(admissible),
                adversaries=len(admissible)*len(pairs), D=float(target), exact_D=str(target))


def pure_examples(records, levels):
    """Two illustrative upper witnesses, rechecked without choosing an LP solution."""
    depths = [r["depth_m"] for r in cape.rows("sampling/electrical/geometry.csv")]
    examples = (("ZK", "2002-07-21", ("7.26", "12.77"), 17),
                ("smooth", "2002-08-04", ("9.09", "27.46"), 16))
    for name, date, labels, strict in examples:
        i, j = (depths.index(z) for z in labels)
        retained = [(y, law[name]) for _, d, _, y, law in records if d != date]
        need(len(retained) == 14, "witness date absent: " + date)
        gap = [sum((max(y[i], y[j]) > s) -
                   sum(p for (u, v), p in law.items() if max(y[u], y[v]) > s)
                   for y, law in retained) / F(len(retained)) for s in levels]
        need(min(gap) == 0 and sum(g > 0 for g in gap) == strict, "pure witness: " + name)
        print("PASS omit target", date, "fixed pair", "+".join(labels), "m vs", name,
              "- strictly better / tied / worse:", strict, len(gap) - strict, 0)


def verify(out, records, levels, pairs, dates):
    log = json.loads((out / "certificates.json").read_text(encoding="utf8"))
    need(log["protocol_sha256"] == PIN and log["target_dates"] == dates and
         log["thresholds"] == list(map(str, levels)), "calendar metadata")
    cases = log["cases"]
    keys = [(r["policy"], r["family"], r["budget"]) for r in cases]
    need(keys == list(product(FULL, FAMILIES, BUDGETS)), "incomplete cases")
    rows = [verify_case(records, levels, pairs, dates, r) for r in cases]
    d = {k: F(r["exact_D"]) for k, r in zip(keys, rows, strict=True)}
    for name, family, b in keys:
        val = d[name, family, b]
        need(val <= d[name, "run", b] and (b > 1 or val == d[name, "any", b]), "family nesting")
        need((val == FULL[name]) if b == 0 else (val <= d[name, family, b-1]), "budget nesting")
    pure_examples(records, levels)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    args = parser.add_mutually_exclusive_group(required=True)
    args.add_argument("--out", type=Path, help="new local output directory")
    args.add_argument("--verify", type=Path, help="existing output; recheck without optimization")
    a = parser.parse_args()
    out = a.out or a.verify
    for file, pin in (("16_thresholds.md", envelope.PIN), ("17_calendar.md", PIN)):
        need(sha256((HERE.parent / "protocols" / file).read_bytes()).hexdigest() == pin, "protocol " + file)
    records = cape.panels()["cape_4_block"]
    levels, _, adaptive, pairs, sites, common, _ = envelope.tables(records)
    dates = [r[1] for r in records]
    need(sites == ["MLS"] and len(records) == 15 and dates == sorted(set(dates))
         and all(r[2] == F(1,15) for r in records) and len(pairs) == 78 and
         len(levels) == 49 and levels[0] == 0, "Cape calendar")
    if a.out:
        need(not out.exists(), "use a new output directory")
        cases = []
        for policy in FULL:
            gains, scale = daily(records, levels, pairs, policy)
            for e, ref in enumerate(common[0]):
                col = column(gains, scale, (e, ()))
                need(col == [r-h for r, h in zip(ref, adaptive[policy], strict=True)],
                     "full calendar differs from protocol 16")
            for family, b in product(FAMILIES, BUDGETS):
                case = solve(gains, scale, pairs, dates, levels, policy, family, b)
                cases.append(case)
                print(policy, family, b, case["exact_D"], "LPs", len(case["iterations"]), flush=True)
        out.mkdir(parents=True, exist_ok=False)
        evidence = dict(protocol_sha256=PIN, target_dates=dates, thresholds=list(map(str, levels)),
                        convention="Strict exceedance; zero-based port pairs; removed targets in observed order.",
                        cases=cases)
        (out / "certificates.json").write_text(json.dumps(evidence, indent=2) + "\n",
                                               encoding="utf8", newline="\n")
    rows = verify(out, records, levels, pairs, dates)
    if a.out:
        envelope.save(out / "summary.csv", rows)
    with (out / "summary.csv").open(newline="", encoding="utf8") as fp:
        need(list(csv.DictReader(fp)) == [{k: str(v) for k, v in row.items()} for row in rows],
             "summary readback")
    print("PASS", len(rows), "exact certificates;", sum(r["adversaries"] for r in rows),
          "pair-calendar comparisons and", sum(r["thresholds"] for r in rows), "upper inequalities.")


if __name__ == "__main__":
    main()
