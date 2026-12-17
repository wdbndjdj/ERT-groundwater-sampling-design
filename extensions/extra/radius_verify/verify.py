"""Standalone rational verification of scoring-only radius witnesses (stdlib)."""
import argparse
import csv
import json
from collections import defaultdict
from datetime import date, datetime, timedelta
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parent
PORTS = tuple("mls_" + p for p in "GNT RT BUT BKT WT O GY Y P GN R BU BK".split())
PAIRS = tuple(combinations(range(len(PORTS)), 2))
DAYS = tuple(date(2002, 7, 16) + timedelta(i) for i in (*range(11), 12, 14, 16, 18))
N = len(DAYS)


def check(ok, context):
    if not ok:
        raise ValueError(context)


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f)


def load(study):
    readings = defaultdict(list)
    for row in read_csv(study / "external_na/derived/water.csv"):
        d = datetime.fromisoformat(row["nominal_datetime"]).date()
        for p in PORTS:
            if row[p].strip():
                readings[d, p].append(F(row[p]))
    ref = {}
    for p in PORTS:
        samples = [x for i in range(11, 16) for x in readings[date(2002, 7, i), p]]
        check(len(samples) == 5, ("baseline", p))
        ref[p] = median(samples)
    signed = [[median(readings[t + timedelta(1), p]) - ref[p] for p in PORTS] for t in DAYS]
    schedules = {name: {} for name in ("ZK", "smooth", "persistence")}
    for src in ("depth", "water_score"):
        for row in read_csv(study / "sampling" / src / "actions.csv"):
            name = row["model"]
            if src == "depth":
                if name != "ZK" or row["k"] != "2":
                    continue
                choices = [tuple(a) for a in json.loads(row["sets"])]
            else:
                if name not in ("smooth", "persistence"):
                    continue
                choices = [tuple(PORTS.index(p) for p in a.split("+")) for a in row["ports"].split(";")]
            d = date.fromisoformat(row.get("decision", row.get("date")))
            check(d not in schedules[name] and len(set(choices)) == len(choices) == int(row["n_sets"])
                  and choices and set(choices) <= set(PAIRS), (name, d, choices))
            schedules[name][d] = choices
    for name, mapping in schedules.items():
        check(set(mapping) == set(DAYS), (name, "schedule dates"))
    return signed, {name: [mapping[t] for t in DAYS] for name, mapping in schedules.items()}


def probability(rows, field):
    masses = {tuple(key): F(w) for *key, w in rows}
    check(len(masses) == len(rows) and sum(masses.values()) == 1 and min(masses.values()) > 0, field)
    return masses


def verify(signed, actions, case):
    eps = F(case["epsilon"])
    check(eps >= 0, eps)
    lo = [[max(F(0), d - eps) for d in row] for row in signed]
    hi = [[max(F(0), d + eps) for d in row] for row in signed]
    grid = sorted({F(0)} | {x for row in lo + hi for x in row})
    q = probability(case["utility"], "utility")
    opp = probability(case["opponents"], "opponents")
    check(all(type(i) is int and 0 <= i < len(grid) for (i,) in q), "utility index")
    check(all(type(j) is int and 0 <= j < len(PAIRS) and type(m) is int and 0 <= m < 2**N
              for j, m in opp), "opponent index/mask")

    # Lower: fix the entire utility first. Enumerate both daily extrema
    # against each fixed pair; actions share the perturbed profile.
    u = {x: sum((w for (i,), w in q.items() if x > grid[i]), F(0)) for x in grid}
    bounds = []
    for a, b in PAIRS:
        total = F(0)
        for t, choices in enumerate(actions):
            gaps = []
            for h in (a, b):
                v = [u[x] for x in lo[t]]
                v[h] = u[hi[t][h]]
                gaps.append(sum(max(v[i], v[j]) for i, j in choices) / len(choices) - max(v[a], v[b]))
            total += min(gaps)
        bounds.append(total / N)

    # Upper: reconstruct each masked outcome directly, then integrate
    # the schedule-minus-competitor distribution at every strict cut.
    delta = defaultdict(F)
    for (k, mask), weight in opp.items():
        a, b = PAIRS[k]
        atom = defaultdict(F)
        for t, choices in enumerate(actions):
            x = lo[t].copy()
            h = (a, b)[(mask >> t) & 1]
            x[h] = hi[t][h]
            for i, j in choices:
                atom[max(x[i], x[j])] += F(1, N * len(choices))
            atom[max(x[a], x[b])] -= F(1, N)
        check(sum(atom.values()) == 0, ("mass", k, mask))
        check(sum(u[x] * mass for x, mass in atom.items()) == min(bounds), ("slack row", eps, k, mask))
        for x, mass in atom.items():
            delta[x] += weight * mass
    tails = [sum((mass for x, mass in delta.items() if x > s), F(0)) for s in grid]
    check(all(tails[i] == max(tails) for (i,) in q), ("slack column", eps))
    check(min(bounds) == max(tails) == F(case["value"]), (eps, min(bounds), max(tails), case["value"]))
    return bounds, tails


def main(study, proofs, out):
    signed, schedules = load(study)
    levels = {d for row in signed for d in row}
    events = {F(0)} | {abs(d) for d in levels}
    events |= {abs(x - y) / 2 for x, y in combinations(levels, 2) if x + y > 0}
    print("signed targets:", sum(map(len, signed)), "events including zero:", len(events))
    report = {}
    for name, actions in schedules.items():
        proof = json.loads((proofs / (name + ".json")).read_text(encoding="utf-8-sig"))
        check(proof["policy"] == name and len(proof["cases"]) == 7, name)
        values, results = {}, []
        for case in proof["cases"]:
            e = F(case["epsilon"])
            check(e not in values, ("repeat", name, e))
            bounds, tails = verify(signed, actions, case)
            values[e] = min(bounds)
            print(name, e, "lower", min(bounds), "upper", max(tails), "pairs", len(bounds), "cuts", len(tails))
            results.append(dict(epsilon=str(e), value=str(values[e]), pair_bounds=list(map(str, bounds)),
                                threshold_gaps=list(map(str, tails))))
        first_zero = min(e for e, v in values.items() if v == 0)
        prev = max(e for e in events if e < first_zero)
        last_positive = max(e for e, v in values.items() if v > 0)
        check(first_zero in events and prev < last_positive < first_zero, ("unresolved interval", name))
        check(first_zero == F(proof["critical"]), ("critical mismatch", name, first_zero))
        print(name, "previous event", prev, "positive inside", last_positive, "first zero", first_zero)
        report[name] = dict(previous_event=str(prev), positive_probe=str(last_positive),
                            first_zero=str(first_zero), cases=results)
    if out:
        out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", type=Path, required=True, help="completed private study/q1 directory")
    parser.add_argument("--proofs", type=Path, default=HERE.parent / "tolerance/trial01")
    parser.add_argument("--out", type=Path, help="Optional exact pair and threshold data as JSON")
    args = parser.parse_args()
    main(args.study, args.proofs, args.out)
