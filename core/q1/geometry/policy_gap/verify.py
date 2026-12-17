"""Distribution-free expected-maximum gaps. Standard library; no water inputs."""
import csv
from collections import Counter, defaultdict
from datetime import date, timedelta
from decimal import Decimal, ROUND_HALF_EVEN
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
import json
from math import lcm
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1] / "sampling" / "resolution"
ACTION = ROOT / "actions.csv"
GEOMETRY = ROOT / "features.csv"
PORTS = ("7.26", "9.09", "10.85", "12.77", "14.61", "16.43", "18.28",
         "20.12", "21.94", "23.78", "25.61", "27.46", "29.23")
SUPPORTS = tuple((str(w), r) for r in ("block", "point") for w in (4, 2, 1))
REFERENCE = SUPPORTS[0]
MODELS = ("K", "Z", "upper")
K = (1, 2, 4)
PAIRS = (("K", "upper"), ("Z", "upper"), ("K", "Z"))
COMPARISONS = PAIRS + tuple((m, m) for m in MODELS)
FULL = (1 << len(PORTS)) - 1
TESTS = sorted(range(FULL + 1), key=lambda b: (b.bit_count(), b))


def choices(items):
    return tuple(sorted(sum(1 << j for j in a) for a in items))


def labels(bits):
    return "|".join(v for i, v in enumerate(PORTS) if bits & (1 << i))


def tomorrow(t):
    return (date.fromisoformat(t) + timedelta(days=1)).isoformat()


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def read_table(path, header):
    with path.open(encoding="utf-8-sig", newline="") as f:
        table = csv.DictReader(f)
        assert table.fieldnames == header.split(), (path, table.fieldnames)
        return list(table)


def load():
    geometry = read_table(GEOMETRY, "width readout depth_m unsplit top bottom localized")
    actions = read_table(ACTION, "width readout model k precision date sets")
    top = defaultdict(dict)
    for row in geometry:
        s = row["width"], row["readout"]
        j = PORTS.index(row["depth_m"])
        assert j not in top[s]
        top[s][j] = Decimal(row["top"]).quantize(Decimal("1e-8"), rounding=ROUND_HALF_EVEN)
    assert set(top) == set(SUPPORTS)
    upper = {}
    for s, scores in top.items():
        assert sorted(scores) == list(range(len(PORTS)))
        for k in K:
            cutoff = sorted(scores.values(), reverse=True)[k - 1]
            must = [i for i in scores if scores[i] > cutoff]
            tied = [i for i in scores if scores[i] == cutoff]
            upper[s, k] = choices(tuple(must) + add for add in combinations(tied, k - len(must)))
    laws, dates = {}, set()
    for row in actions:
        m = row["model"]
        if m not in MODELS or row["precision"] != "8":
            continue
        s, k, t = (row["width"], row["readout"]), int(row["k"]), row["date"]
        dates.add(t)
        key = (s, k, t, m)
        assert key not in laws and s in SUPPORTS and k in K
        raw = json.loads(row["sets"])
        assert raw and all(len(a) == len(set(a)) == k and
                           all(i in range(len(PORTS)) for i in a) for a in raw)
        law = choices(raw)
        assert len(set(law)) == len(law)
        if m == "upper":
            assert law == upper[s, k]
        laws[key] = law
    assert len(dates) == 15 and len(laws) == len(SUPPORTS) * len(K) * len(dates) * len(MODELS)
    return laws, sorted(dates)


def write_csv(name, rows):
    file = HERE / name
    with file.open("w", encoding="utf-8", newline="") as stream:
        out = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(rows)
    with file.open(encoding="utf-8", newline="") as f:
        assert list(csv.DictReader(f)) == [{k: str(v) for k, v in row.items()} for row in rows]


def average(xs):
    xs = list(xs)
    return sum(xs, Q(0)) / len(xs)


def run():
    if not __debug__:
        raise RuntimeError("Run without -O; verification needs assertions.")
    laws, dates = load()
    scale = lcm(*(len(a) for a in laws.values()))
    unique = set(laws.values())
    # hit[law][S] is the exact hit probability multiplied by scale.
    hit = {a: tuple(sum(bool(x & s) for x in a) * (scale // len(a))
                    for s in range(FULL + 1)) for a in unique}
    for a in unique:
        assert hit[a][FULL] == scale and hit[a][0] == 0
        for b in a:
            assert hit[a][FULL ^ b] == scale - scale // len(a)

    @lru_cache(None)
    def envelope(coefficients, count):
        # For every binary profile S, r(left)-r(right) = hit(right)-hit(left).
        if not coefficients:
            return Q(0), Q(0), 0, 0
        terms = tuple((coef, hit[a]) for a, coef in coefficients)
        val = [sum(c * vector[s] for c, vector in terms) for s in TESTS]
        hi, lo = max(val), min(val)
        si, sj = TESTS[val.index(hi)], TESTS[val.index(lo)]
        assert lo <= 0 <= hi
        return Q(hi, count * scale), Q(-lo, count * scale), si, sj

    def differences(pairs):
        c = Counter()
        for a, b in pairs:
            c[a] -= 1
            c[b] += 1
        plus, minus, si, sj = envelope(tuple(sorted((a, n) for a, n in c.items() if n)), len(pairs))
        # Verify witnesses separately, by counting misses rather than using hit tables.
        def loss(a, s):
            return Q(sum(not (x & s) for x in a), len(a)) if s else Q(0)
        for s, target in ((si, plus), (sj, -minus)):
            assert average(loss(a, s) - loss(b, s) for a, b in pairs) == target
        if len(pairs) == 1:
            a, b = pairs[0]
            assert (a == b) == (plus == 0) == (minus == 0)
            if len(b) == 1:
                # At a common budget, the sharp absolute gap to a fixed set is 1-P(A).
                assert max(plus, minus) == minus == 1 - Q(int(b[0] in a), len(a))
                assert plus == 1 - min(Q(sum(bool(v & (1 << j)) for v in a), len(a))
                                       for j in range(len(PORTS)) if b[0] & (1 << j))
        return plus, minus, si, sj

    def describe(name, k, s, t, pairs):
        plus, minus, si, sj = differences(pairs)
        return dict(comparison=name, k=k, width_m=s[0], readout=s[1],
                    decision_date=t, target_date=tomorrow(t), equivalent=int(not (plus or minus)),
                    sup_left_minus_right=plus, sup_right_minus_left=minus, sup_abs=max(plus, minus),
                    left_worse_ports_m=labels(si), right_worse_ports_m=labels(sj))

    def summarize(name, k, s, individual, dates_shared):
        p, m = (average(r[key] for r in dates_shared)
                for key in ("sup_left_minus_right", "sup_right_minus_left"))
        return dict(comparison=name, k=k, width_m=s[0], readout=s[1], n=len(individual),
                    same_law=sum(r["equivalent"] for r in individual),
                    worst_single=max(r["sup_abs"] for r in individual),
                    mean_single_envelope=average(r["sup_abs"] for r in individual),
                    sharp_mean_left_minus_right=p, sharp_mean_right_minus_left=m,
                    sharp_abs_mean=max(p, m))

    rows, pooled, summary = [], [], []
    for x, y in COMPARISONS:
        name = x + "-" + ("reference_" if x == y else "") + y
        for k in K:
            joint = defaultdict(list)
            cells = []
            for s in SUPPORTS:
                by_support = []
                for t in dates:
                    pair = laws[s, k, t, x], laws[REFERENCE if x == y else s, k, t, y]
                    joint[t].append(pair)
                    by_support.append(describe(name, k, s, t, [pair]))
                summary.append(summarize(name, k, s, by_support, by_support))
                cells.extend(by_support)
            by_date = [describe(name, k, ("all", "shared"), t, joint[t]) for t in dates]
            summary.append(summarize(name, k, ("all", "shared"), cells, by_date))
            rows.extend(cells)
            pooled.extend(by_date)
    write_csv("instances.csv", rows)
    write_csv("daily_shared.csv", pooled)
    write_csv("summary.csv", summary)
    report = {
        "status": "PASS", "precision": 8, "dates": dates, "ports_m": PORTS,
        "source_sha256": {p.name: digest(p) for p in (HERE / "DESIGN.md", ACTION, GEOMETRY)},
        "selection_rows": len(laws), "distinct_laws": len(unique), "common_denominator": scale,
        "binary_profiles": len(TESTS), "support_date_comparisons": len(rows),
        "shared_profile_comparisons": len(pooled), "summary_rows": len(summary),
        "geometry_upper_matches": len(dates) * len(K) * len(SUPPORTS),
        "output_sha256": {p: digest(HERE / p) for p in
                          ("instances.csv", "daily_shared.csv", "summary.csv")},
    }
    log = HERE / "verification.json"
    log.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    assert json.loads(log.read_text(encoding="utf-8")) == dict(report, ports_m=list(PORTS))
    for r in summary:
        if r["width_m"] == "all":
            print(*r.values())
    print("PASS:", report["support_date_comparisons"], "comparisons;", len(TESTS), "binary profiles")


if __name__ == "__main__":
    run()
