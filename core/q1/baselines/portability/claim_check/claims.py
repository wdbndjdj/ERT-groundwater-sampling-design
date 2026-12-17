"""Independent, read-only check of selected numerical claims and figure inputs.

Usage: python -B claims.py OUT               # completed OUT/study/q1
       python -B claims.py PATH_TO_Q1       # author analysis tree
       python -B claims.py OUT --field-only # explicitly limited to Figs. 2-3

Uses only the Python standard library. Requires local replay products, NOT the
small public reference tables. Checks the numbers behind the figures, not PDF
rendering, the TeX text, provenance, or the correctness of the original fits.
"""
import argparse
import ast
import csv
import json
import math
import sys
from collections import Counter
from datetime import date, timedelta
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
from statistics import fmean as mean, median
from zipfile import BadZipFile, ZipFile

DEPTHS = (7.26, 9.09, 10.85, 12.77, 14.61, 16.43, 18.28, 20.12, 21.94, 23.78, 25.61, 27.46, 29.23)
PORTS = tuple("mls_" + s for s in "GNT RT BUT BKT WT O GY Y P GN R BU BK".split())
DAYS = (*range(11), 12, 14, 16, 18)
DATES = tuple(str(date(2002, 7, 16) + timedelta(days=d)) for d in DAYS)
PAIRS = tuple(combinations(range(13), 2))
TIED = tuple(combinations(range(2, 6), 2))
UPPER = ((2, 3),)
MODELS = ("B", "K", "Z", "ZK")
PRIMARY = dict(variant="primary", k="2")
REFERENCE = dict(width="4", readout="block", k="2")
EPS = 1e-8


def require(condition, message):
    if not condition:
        raise ValueError(message)


def num(x):
    v = float(x)
    require(math.isfinite(v), "non-finite value")
    return v


def close(actual, expected, label):
    a, b = num(actual), num(expected)
    require(abs(a - b) <= EPS, f"{label}: {a:.10g} != {b:.10g}")


def printed(actual, expected, label, places=2):
    a = round(num(actual), places)
    require(a == expected, f"{label}: printed {a} != {expected}")


def subset(rows, **keys):
    return [r for r in rows if all(r[k] == v for k, v in keys.items())]


def index(rows, fields, **keys):
    out = {}
    for row in subset(rows, **keys):
        key = tuple(row[f] for f in fields.split())
        key = key[0] if len(key) == 1 else key
        require(key not in out, f"duplicate {fields}: {key}")
        out[key] = row
    require(out, f"no {fields} for {keys}")
    return out


def fields(row, label, **values):
    for name, value in values.items():
        close(row[name], value, f"{label} {name}")


class Tables:
    def __init__(self, path):
        self.root = next((p for p in (path / "study/q1", path / "q1") if p.is_dir()), path)
        require(self.root.is_dir(), "expected a completed replay or q1 directory")

    def file(self, name):
        p = self.root / name
        require(p.is_file(), "missing " + name)
        return p

    def csv(self, name, **keys):
        with self.file(name + ".csv").open(encoding="utf-8-sig", newline="") as f:
            reader = csv.DictReader(f, strict=True)
            headers = reader.fieldnames
            require(headers and len(headers) == len(set(headers)), name + ": invalid header")
            rows = list(reader)
            require(rows and all(None not in r and None not in r.values() for r in rows),
                    name + ": empty or malformed table")
        return subset(rows, **keys)

    def json(self, name):
        return json.loads(self.file(name + ".json").read_text(encoding="utf-8-sig"))

    def sampling(self, name, **keys):
        return self.csv("sampling/" + name, **keys)


def field(t):
    # Fig. 2: local and total gains share B as denominator. The manuscript
    # also reports the incremental reduction relative to F's own error.
    expected = {  # local/B, total/B, (F-K)/B, (F-K)/F, in percent
        "t03": (33.40, 40.40, 7.00, 10.51), "t04": (46.77, 54.00, 7.24, 13.59),
        "t05": (0.75, 1.59, 0.84, 0.84), "t09": (-4.62, 5.72, 10.34, 9.88),
        "t10": (9.12, -0.09, -9.20, -10.13), "t11": (2.87, -5.42, -8.30, -8.54),
        "t12": (2.61, -3.18, -5.78, -5.94), "pre": (9.80, 12.38, 2.58, 2.86),
        "near": (12.21, 9.93, -2.28, -2.60), "passage": (2.26, 2.80, 0.54, 0.55),
        "late": (-10.52, -6.64, 3.89, 3.52), "F1": (-0.60, -0.94, -0.34, -0.34),
        "F2": (-0.35, -0.38, -0.02, -0.02),
    }
    figure = index(t.csv("publication_data/field_comparison"), "period")
    require(set(figure) == set(expected), "13 field periods")
    md = t.csv("challenge/full/means")
    for e, n in [("t03", 1932), ("t09", 1947)]:
        fields(index(md, "model", population="endpoints", epoch=e)["B"], e, n=n, folds=5)
    cap = t.json("cape/eligibility/checks")
    fields(cap, "Cape support", n_keys=3144, n_common=3063, n_common_cross=2336,
           n_records=34 * 7200, n_dates=15)
    require(sorted(cap["flags"]) == ["t0721_1", "t0723_1"], "Cape flagged files")
    masks = index(t.json("farum_test/results/checks")["mask_counts"], "variant")
    fields(masks["main"], "Farum", n=1068, cross=943)
    fields(masks["pre_shared"], "Farum pre", n=836, cross=784)
    src = {
        "Maryland": index(md, "epoch model", population="intersection"),
        "Cape Cod": index(t.csv("cape/orbits/fixed_primary_1.25_nested/phases"), "phase model", series="main"),
        "Farum": index(t.csv("farum_test/results/means"), "event model", variant="main"),
    }
    for tag, want in expected.items():
        site = "Maryland" if tag[0] == "t" else ("Farum" if tag[0] == "F" else "Cape Cod")
        row = figure[tag]
        require(row["site"] == site, f"wrong site: {tag}")
        known = {"F1": "L1D1", "F2": "L2D2"}.get(tag, "K")
        source = [src[site][tag, m] for m in ("B", "F", known, "M")]
        for r in source:
            if site == "Maryland":
                fields(r, tag, n=1810, folds=5)
            if site == "Farum":
                fields(r, tag, n=943, folds=6)
        for metric in ("mdae", "mae", "p90"):
            raw = [num(r[metric]) for r in source]
            for m, v in zip("BFKM", raw):
                close(row[m + "_" + metric], v, tag + " " + m + " " + metric)
            b, f, k, _ = raw
            gains = (100*(b-f)/b, 100*(b-k)/b, 100*(f-k)/b, 100*(f-k)/f)
            for name, v, w in zip(("local", "total", "added", "relative_F"), gains, want):
                close(row[name + "_" + metric], v, tag + " " + name + " " + metric)
                if metric == "mdae":
                    printed(v, w, tag + " " + name)
        if site == "Farum":
            printed(row["relative_F_mae"], {"F1": 1.39, "F2": 0.03}[tag], tag + " MAE vs F")
    smooth = index(t.csv("baselines/si_smooth/distributed"), "period", site="Maryland", support="intersection")
    for tag, v, w, wins in [("t03", -1.29, 2.25, 4), ("t04", 23.97, 7.95, 5)]:
        r = smooth[tag]
        fields(r, tag, K_mdae=figure[tag]["K_mdae"], matched_better=wins, outer_cases=5)
        for name, col, want in (("K", "K_vs_background_pct", v), ("matched", "matched_pct", w)):
            close(r[col], 100 * (1 - num(r[name + "_mdae"]) / num(r["background_mdae"])), tag + col)
            printed(r[col], want, tag + col)


def bool_mask(archive, name, shape):
    # These small NumPy v1 Boolean arrays are plain row-major bytes, not pickles.
    info = archive.getinfo(name + ".npy")
    require(info.file_size < 20000, name + " mask size")
    data = archive.read(info)
    require(data[:8] == b"\x93NUMPY\x01\x00", name + " Boolean mask format")
    p = 10 + int.from_bytes(data[8:10], "little")
    header = ast.literal_eval(data[10:p].decode("ascii"))
    values = data[p:]
    require(header == dict(descr="|b1", fortran_order=False, shape=shape)
            and len(values) == math.prod(shape) and set(values) <= {0, 1}, name + " mask structure")
    return values


def coverage(t):
    with ZipFile(t.file("coverage/frozen/geometry.npz")) as archive:
        require(sum(bool_mask(archive, "near", (96,))) == 21, "near contacts")
        eligible = bool_mask(archive, "eligible", (3, 2347))
        far = bool_mask(archive, "far", (2347,))
        require([sum(eligible[i:i+2347]) for i in range(0, len(eligible), 2347)] == [1810, 1932, 1947],
                "Maryland support")
        require(sum(a*b for a, b in zip(eligible[:2347], far)) == 591, "distant support")
    folds = index(t.csv("coverage/frozen/coverage"), "fold", population="common")
    require(len(folds) == 5 and sum(int(r["n_far_test"]) for r in folds.values()) == 591, "distant folds")
    kw = dict(population="common", metric="mdae")
    risks = index(t.csv("coverage/results/risks"), "epoch policy method", **kw)
    loc = index(t.csv("coverage/location/results/risks"), "epoch status", **kw)
    deltas = index(t.csv("coverage/location/results/contrasts"), "epoch policy", **kw)
    controls = {"t03": [(0.2351, 0.1414, 0.3352), (0.2333, 0.1570, 0.3099), (0.2148, 0.1025, 0.3167)],
                "t04": [(0.1993, 0.1472, 0.2627), (0.1996, 0.1504, 0.2441), (0.1736, 0.1126, 0.2492)]}
    for e, policy, full, near, local, premium in [
        ("t03", "fixed", 0.2580, 0.0165, 0.1677, 0.0738), ("t04", "fixed", 0.2081, 0.0141, 0.1817, 0.0122),
        ("t03", "scaled", 0.2580, 0.0286, 0.1431, 0.0863), ("t04", "scaled", 0.2081, 0.0331, 0.2142, -0.0392),
    ]:
        label = e + " " + policy
        a, b = risks[e, policy, "full"], risks[e, policy, "near"]
        for i, method in enumerate(("uniform", "stratified", "electrode", "full", "near")):
            r = risks[e, policy, method]
            fields(r, label + " " + method, G=num(r["R_B"]) - num(r["R_K"]),
                   minus_near=num(r["G"]) - num(b["G"]), n_draws=512 if i < 3 else 1)
            if method == "electrode":
                close(r["fraction_le_near"], 0, label + " matched deletions")
            if i >= 3 or policy == "scaled":
                want = controls[e][i] if i < 3 else (full if i == 3 else near,) * 3
                for key, v in zip(("G", "G_q025", "G_q975"), want):
                    printed(r[key], v, label + " " + method + " " + key, 4)
        change = {}
        for c in ("B", "F", "K"):
            key = "R_" + c
            change[c] = num(loc[e, "T"][key]) - num(loc[e, "N_" + policy][key])
            if c != "F":
                close(change[c], num(a[key]) - num(b[key]), label + " " + c)
        r = deltas[e, policy]
        fields(r, label, gain_T=a["G"], gain_N=b["G"], delta_gain=num(a["G"]) - num(b["G"]),
               delta_local=change["B"]-change["F"], delta_premium=change["F"]-change["K"],
               B_full_minus_near=change["B"], K_full_minus_near=change["K"])
        printed(r["delta_local"], local, label + " local", 4)
        printed(r["delta_premium"], premium, label + " location", 4)
        if e == "t04" and policy == "fixed":
            printed(change["B"], 0.1610, "B full minus near", 4)
            printed(change["K"], -0.0329, "K full minus near", 4)


def actions(scores, k=2, raw=False):
    # Rank the entire list of labelled subsets by the multiset of their
    # scores. This preserves all ties without adding nearly equal floats.
    x = [num(v) if raw else round(num(v) * 10**8) for v in scores]
    subsets = list(combinations(range(len(x)), k))
    values = [tuple(sorted((x[i] for i in s), reverse=True)) for s in subsets]
    best = max(values)
    return tuple(s for s, v in zip(subsets, values) if v == best)


def decoded(row):
    choices = json.loads(row["sets"])
    require(all(type(i) is int for s in choices for i in s), "non-integer port index")
    return tuple(tuple(s) for s in choices)


def loss(y, distribution):
    # All listed sets are equiprobable. Take the maximum WITHIN a set first.
    return max(y) - mean(max(y[i] for i in s) for s in distribution)


def tomorrow(d):
    return str(date.fromisoformat(d) + timedelta(days=1))


def water(t):
    samples = t.csv("external_na/derived/water")
    byday = {}
    for row in samples:
        day = row["nominal_datetime"][:10]
        byday.setdefault(day, []).append(row)
    reference = [r for d in byday if "2002-07-11" <= d <= "2002-07-15" for r in byday[d]]
    def readings(rows, port):
        return [num(r[port]) for r in rows if r[port].strip()]
    ref = [readings(reference, port) for port in PORTS]
    require(all(len(q) == 5 for q in ref), "pooled July 11-15 reference")
    def signed(d):
        return tuple(median(readings(byday[d], port)) - median(q) for port, q in zip(PORTS, ref))
    current = {d: signed(d) for d in DATES}
    y = {d: tuple(max(v, 0) for v in signed(tomorrow(d))) for d in DATES}
    printed(mean(map(max, y.values())), 240.53, "mean next-date oracle")
    return current, y


def enumerate_distributions(x, y):
    # Project onto (s,+1) and (s,-1). The weak order can change only at
    # rational equality slopes; include the breakpoints, every interval,
    # both horizontal directions and the zero vector. No floating hull test.
    def vectors():
        yield 1, 0
        yield -1, 0
        yield 0, 0
        for sign in (1, -1):
            pivots = sorted({Fraction(0)} | {
                Fraction(sign * (y[j]-y[i]), x[i]-x[j]) for i, j in PAIRS if x[i] != x[j]})
            inner = [(a+b)/2 for a, b in zip(pivots, pivots[1:])]
            for s in pivots + inner + [pivots[0]-1, pivots[-1]+1]:
                yield s.numerator, sign * s.denominator

    def winning(v):
        totals = [v[i] + v[j] for i, j in PAIRS]
        top = max(totals)
        return tuple(pair for pair, value in zip(PAIRS, totals) if value == top)

    exact, expanded, positive = set(), set(), set()
    for a, b in vectors():
        score = [a*u + b*v for u, v in zip(x, y)]
        choice = winning(score)
        exact.add(choice)
        if a >= 0 and b >= 0:
            positive.add(choice)
        # Rounding can only fuse a contiguous run of tiers containing the
        # second-highest score. All such runs are attainable by rescaling
        # and translating those tiers into one bin.
        cutoff = sorted(score)[-2]
        for low, high in product(set(score), repeat=2):
            if low <= cutoff <= high:
                expanded.add(winning([low if low <= v <= high else v for v in score]))
    return exact, expanded, positive


def geometry(t, outcomes):
    features = t.sampling("depth/features")
    require(tuple(r["port"] for r in features) == PORTS and
            tuple(num(r["depth_m"]) for r in features) == DEPTHS and
            [int(r["layer"]) for r in features] == [0,0,1,1,2,2,3,3,3,4,4,5,5], "Fig. 5 ports")
    for r in features:
        close(num(r["z1"]) + num(r["z2"]), r["unsplit"], "split closure")
    whole, x, y = [[round(num(r[k]) * 10**8) for r in features] for k in ("unsplit", "z1", "z2")]
    # Fig. 5 plots pair means. Keep their common denominator 2*10**8
    # implicit so point and face membership are exact integer tests.
    points = {(i, j): (x[i]+x[j], y[i]+y[j]) for i, j in PAIRS}
    require(len(set(points.values())) == 21 and
            sorted(Counter(points[a] for a in TIED).values()) == [1, 1, 4], "Fig. 5 pair points")
    require(actions([r["z1"] for r in features]) == UPPER and
            actions([r["unsplit"] for r in features]) == TIED, "upper and full rankings")
    gap = num(features[4]["unsplit"]) - num(features[2]["unsplit"])
    printed(gap * 1e13, 2.12, "unrounded interval gap x 1e13")

    counts = index(t.sampling("quantization/counts", **REFERENCE), "rank")
    archive = t.sampling("quantization/catalogue", **REFERENCE)
    edges = index(t.sampling("quantization/envelopes", **REFERENCE), "rank kind")
    signs = index(t.sampling("water_score/signs", **PRIMARY), "family")
    floors, library = {}, {}
    for rank, a, b, sizes, minima, best in [
        ("one", whole, [0]*13, (3, 9), (70.27, 66.72), 76.34),
        ("two", x, y, (11, 29), (6.15, 4.68), 45.57),
    ]:
        exact, expanded, positive = enumerate_distributions(a, b)
        if rank == "two":
            vertices = sum(len({points[p] for p in policy}) == 1 for policy in exact)
            require(PAIRS in exact and vertices == 5 and len(exact)-vertices-1 == 5, "five vertices and five edges")
        fields(counts[rank], rank, nexact=sizes[0], nexpanded=sizes[1], decisions=30,
               outside_exact=0, outside_expanded=0)
        sub = index(archive, "id", rank=rank)
        lib = {i: decoded(r) for i, r in sub.items()}
        require(len(lib) == len(expanded) and set(lib.values()) == expanded, rank + " expanded distributions")
        for i, policy in lib.items():
            fields(sub[i], rank + " catalogue " + i, n=len(policy), exact=int(policy in exact))
        library[rank] = {i: policy for i, policy in lib.items() if policy in exact}

        def evaluate(family):
            matrix = [[loss(outcomes[d], p) for d in DATES] for p in family]
            return list(map(min, zip(*matrix))), min(map(mean, matrix))

        for kind, family, size, value in zip(("exact", "expanded"), (exact, expanded), sizes, minima):
            label = rank + " " + kind
            require(len(family) == size, label + " count of distributions")
            daily_min, constant = evaluate(family)
            printed(mean(daily_min), value, label + " daily hindsight")
            printed(constant, best, label + " fixed distribution")
            fields(edges[rank, kind], label, lower=mean(daily_min), fixed=constant,
                   count=size, not_represented=0)
            if kind == "exact":
                fields(signs[rank], rank, count=size, best_individual=mean(daily_min), best_constant=constant)
                floors[rank] = dict(zip(DATES, daily_min))
        if rank == "two":
            daily_min, constant = evaluate(positive)
            require(len(positive) == 6, "nonnegative split distributions")
            printed(mean(daily_min), 24.69, "nonnegative split minimum")
            fields(signs["two_positive"], "nonnegative split", count=6,
                   best_individual=mean(daily_min), best_constant=constant)
    return features, floors, library


def compare_fits(t, outcomes, floors, library):
    # Fig. 6a uses row order, not a date join. Test alignment before indexing.
    daily = t.sampling("water_score/frontier_daily", **PRIMARY)
    for model in MODELS:
        require(tuple(r["date"] for r in daily if r["model"] == model) == DATES, model + " date order")
    daily = index(daily, "model date")
    summary = index(t.sampling("water_score/frontier_summary", **PRIMARY), "model")
    decisions = index(t.sampling("depth/actions", k="2"), "model date")
    scores = index(t.sampling("depth/dates"), "model date")
    phases = index(t.sampling("depth/phases"), "model phase")
    tags = index(t.sampling("quantization/membership", **REFERENCE), "model date")
    require(set(daily) == set(tags) == set(scores) == set(decisions) == set(product(MODELS, DATES)),
            "primary action coverage")
    regrets, electric, choices = {}, {}, {}
    for model, value in zip(MODELS, (76.34, 76.34, 45.57, 45.48)):
        rank = "one" if model in ("B", "K") else "two"
        for d in DATES:
            key = model, d
            label = model + " " + d
            action = actions([scores[key][c] for c in PORTS])
            choices[key] = action
            require(action == decoded(decisions[key]) == library[rank][tags[key]["id"]]
                    and tags[key]["exact"] == "1" and tags[key]["rank"] == rank, label + " action")
            require(daily[key]["target"] == tomorrow(d), label + " next date")
            if rank == "one":
                require(action == TIED, label + " six equiprobable pairs")
            if model == "Z":
                require(action == (((4, 5),) if tomorrow(d) == "2002-08-04" else UPPER), label + " Z pair")
                close(loss(outcomes[d], action), loss(outcomes[d], UPPER), label + " Z vs upper")
                if action != UPPER:
                    close(loss(outcomes[d], action), max(outcomes[d]), label + " zero increase in either pair")
            regret = regrets[key] = loss(outcomes[d], action)
            electric[key] = num(scores[key]["mdae"])
            oracle, floor = max(outcomes[d]), floors[rank][d]
            fields(daily[key], label, oracle=oracle, utility=oracle-regret, regret=regret,
                   floor=floor, selection=regret-floor, floor_B=floors["one"][d], floor_Z=floors["two"][d])
        total = mean(regrets[model, d] for d in DATES)
        floor = mean(floors[rank].values())
        oracle = mean(map(max, outcomes.values()))
        fields(summary[model], model, n=15, oracle=oracle, utility=oracle-total,
               regret=total, floor=floor, selection=total-floor)
        printed(total, value, model + " shortfall")
        if model in ("K", "Z"):
            printed(total-floor, {"K": 6.08, "Z": 39.42}[model], model + " excess")
            for phase, dates, want in (("all", DATES, {"K": 2.0962, "Z": 2.0195}),
                                       ("near", DATES[:3], {"K": 1.9980, "Z": 2.2600})):
                v = mean(electric[model, d] for d in dates)
                fields(phases[model, phase], model + " " + phase, n_dates=len(dates), mdae=v)
                printed(v, want[model], model + " " + phase + " MdAE", 4)
    delta = {tomorrow(d): regrets["K", d] - regrets["Z", d] for d in DATES}
    printed(mean(delta.values()), 30.78, "K minus Z")
    require([d for d, v in delta.items() if v > EPS] == [f"2002-07-{i}" for i in range(20, 25)]
            and sum(v < -EPS for v in delta.values()) == 4 and abs(median(delta.values())) < EPS,
            "Z vs K: 5/6/4 and target dates")
    require(sum(sorted(delta.values())[:-3]) > 0 and
            sum(v for d, v in delta.items() if not "2002-07-20" <= d <= "2002-07-23") < 0,
            "three-date and July 20-23 deletions")
    require(sum(delta[tomorrow(d)] * (electric["K", d] - electric["Z", d]) < -EPS for d in DATES) == 5,
            "five electrical/water order reversals")
    return choices, regrets


def comparators(t, current, outcomes):
    # The best of 78 fixed pairs is a different comparator from either
    # the upper-only ranking or the best fixed distribution in a model class.
    avg = {p: mean(loss(y, (p,)) for y in outcomes.values()) for p in PAIRS}
    best = tuple(p for p, v in avg.items() if abs(v - min(avg.values())) < EPS)
    require(best == ((3, 5),) and best[0] in TIED and best != UPPER, "unique hindsight pair")
    fixed = index(t.sampling("water_score/fixed", **PRIMARY), "variant")["primary"]
    require(fixed["ports"] == "mls_BKT+mls_O", "hindsight depths")
    fields(fixed, "best fixed", n_tied=1, regret=avg[best[0]])
    baseline = index(t.sampling("electrical/dates"), "model date")
    summary = index(t.sampling("water_score/summary", **PRIMARY), "model")
    daily = index(t.sampling("water_score/daily", **PRIMARY), "model decision")
    for m, value in {"B": 76.34, "K": 76.34, "F": 75.41, "centre": 95.00, "background": 126.28,
                     "persistence": 31.93, "uniform": 145.58, "best_fixed": 30.50}.items():
        losses = []
        for d in DATES:
            if m == "persistence":
                policy = actions(current[d])
            elif m == "uniform":
                policy = PAIRS
            elif m == "best_fixed":
                policy = best
            elif m == "centre":
                policy = actions([-abs(z-14.60) for z in DEPTHS])
            else:
                policy = actions([baseline[m, d][p] for p in PORTS])
            if m in ("B", "K"):
                require(policy == TIED, m + " original pool")
            v = loss(outcomes[d], policy)
            fields(daily[m, d], m + " " + d, n_sets=len(policy), oracle=max(outcomes[d]),
                   regret=v, utility=max(outcomes[d])-v)
            losses.append(v)
        fields(summary[m], m, dates=15, regret=mean(losses))
        printed(mean(losses), value, m + " comparator")
    return avg


def equal_inclusion(t, outcomes, avg):
    rows = index(t.sampling("completions/fixed"), "rule a")
    require(len(rows) == 9, "six single pairs and three complementary mixtures")
    bounds = t.sampling("completions/bounds")
    require(len(bounds) == 16, "inclusion-bound grid")
    fixed = [avg[p] for p in TIED]
    uniform, z = mean(fixed), avg[UPPER[0]]
    def name(pair):
        return "+".join(f"{DEPTHS[i]:.2f}" for i in pair)
    for p in TIED:
        close(rows["pair", name(p)]["shortfall"], avg[p], "pair " + name(p))
    # Equal marginal inclusion is equivalent to equal probabilities on
    # complementary pairs. The three two-point mixtures are its vertices.
    complements = [(i, TIED.index(tuple(j for j in range(2, 6) if j not in p)))
                   for i, p in enumerate(TIED) if 2 in p]
    def mixtures(values):
        return [(values[i]+values[j])/2 for i, j in complements]
    for (i, j), v, want in zip(complements, mixtures(fixed), (93.43, 71.95, 63.65)):
        row = rows["complements", name(TIED[i])]
        require(row["b"] == name(TIED[j]), "complement labels")
        close(row["shortfall"], v, "complementary mixture")
        printed(v, want, "complementary mixture")
    per_date = [[loss(y, (p,)) for p in TIED] for y in outcomes.values()]
    # Recover the reported fixed break-even fraction from the unaveraged
    # daily losses, not from rounded figures or a rational fit to a float.
    totals = [sum(Fraction(str(v)) for v in column) for column in zip(*per_date)]
    fair = min(mixtures(totals))
    gap = (fair-totals[TIED.index(UPPER[0])]) / (2*(fair-min(totals)))
    require(gap == Fraction(1085, 3978), "exact break-even inclusion deviation")
    for rule, matrix in (("fixed", [fixed]), ("daily", per_date)):
        fair_lo, fair_hi = (mean(f(mixtures(day)) for day in matrix) for f in (min, max))
        free_lo, free_hi = (mean(f(day) for day in matrix) for f in (min, max))
        printed(fair_lo, 63.65, "equal inclusion " + rule)
        require(free_lo < z < fair_lo < uniform, "pair, Z, equal inclusion, uniform order")
        deviation = (fair_lo-z) / (2*(fair_lo-free_lo))
        printed(deviation, 0.273 if rule == "fixed" else 0.249, rule + " break-even", 3)
        expected = sorted([0, 0.05, 0.10, 0.20, 0.25, deviation, 0.40, 0.50])
        group = sorted(subset(bounds, rule=rule), key=lambda r: num(r["deviation"]))
        require(len(group) == len(expected), rule + " deviation count")
        for r, d in zip(group, expected):
            fields(r, rule, deviation=d, uniform=uniform, Z=z, lower=fair_lo+2*d*(free_lo-fair_lo),
                   upper=fair_hi+2*d*(free_hi-fair_hi))


def resolution(t, features, choices, regrets, outcomes):
    dates = index(t.sampling("resolution/dates"), "width readout model date")
    all_weights = t.sampling("resolution/features")
    prefix = "width readout model k precision"
    acts = index(t.sampling("resolution/actions"), prefix + " date")
    daily = index(t.sampling("resolution/daily"), prefix + " date")
    scores = index(t.sampling("resolution/scores"), prefix)
    block = {"4": (2.0962, 76.34, 100.92), "2": (2.0931, 143.26, 986.00), "1": (2.0909, 144.85, 989.67)}
    wins = ties = 0
    for width, mode in product(block, ("block", "point")):
        ref = width == "4" and mode == "block"
        weights = subset(all_weights, width=width, readout=mode)
        require(tuple(num(r["depth_m"]) for r in weights) == DEPTHS, "grid depth order")
        if ref:
            for r, f in zip(weights, features):
                fields(r, "reference weights", top=f["z1"], bottom=f["z2"], unsplit=f["unsplit"])
        upper = [r["top"] for r in weights]
        require(actions(upper) == (UPPER if ref else ((1, 2),)), "support-specific upper pair")
        for k, prec in [(1, "8"), (2, "8"), (4, "8")] + ([(2, "raw")] if ref else []):
            losses = {}
            for model in ("upper", "Z", "K", "B", "ZK"):
                key = width, mode, model, str(k), prec
                label = " ".join(key)
                values, errors = [], []
                for d in DATES:
                    if model == "upper":
                        vector = upper
                    else:
                        r = dates[width, mode, model, d]
                        vector = [num(r[p]) for p in PORTS]
                        errors.append(num(r["mdae"]))
                    policy = actions(vector, k, raw=prec == "raw")
                    require(policy == decoded(acts[key + (d,)]), label + " decision " + d)
                    v = loss(outcomes[d], policy)
                    values.append(v)
                    if prec == "8":
                        if model == "upper":
                            losses[d] = v
                        fields(daily[key + (d,)], label + " " + d, regret=v, upper=losses[d])
                        if model == "Z":
                            require(v >= losses[d]-EPS, label + " Z beats upper " + d)
                            if v > losses[d]+EPS:
                                require(k == 4, label + " upper win outside k=4")
                                wins += 1
                            else:
                                ties += 1
                        if ref and k == 2 and model != "upper":
                            require(policy == choices[model, d], label + " cross-protocol decision")
                            close(v, regrets[model, d], label + " cross-protocol shortfall")
                        if mode == "block" and model == "K" and k == 2 and d == "2002-07-21":
                            require((vector[4]-vector[-1]) * (1 if ref else -1) > 0, label + " sign change")
                            printed(v, block[width][2], label + " July 22 shortfall")
                row = scores[key]
                close(row["regret"], mean(values), label + " mean")
                if errors:
                    close(row["mdae"], mean(errors), label + " MdAE")
                if mode == "block" and model == "K" and k == 2:
                    printed(mean(errors), block[width][0], label + " MdAE", 4)
                    printed(mean(values), 141.30 if prec == "raw" else block[width][1], label + " shortfall")
    require((ties, wins) == (251, 19), "upper vs Z: 270 comparisons")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("analysis", type=Path, help="replay output root, study folder, or analysis q1")
    parser.add_argument("--field-only", action="store_true", help="check only the field and deletion results")
    args = parser.parse_args()
    stage = "input"
    try:
        t = Tables(args.analysis)
        stage = "Fig. 2 / field"
        field(t)
        stage = "Fig. 3 / deletions"
        coverage(t)
        if args.field_only:
            print("PASS (field only): 13 field periods; 591 distant configurations. Sampling NOT tested.")
            return 0
        stage = "water profiles"
        current, outcomes = water(t)
        stage = "Fig. 5 / distributions"
        features, floors, library = geometry(t, outcomes)
        stage = "Fig. 6 / K vs Z"
        choices, regrets = compare_fits(t, outcomes, floors, library)
        stage = "Fig. 6 / comparators"
        avg = comparators(t, current, outcomes)
        stage = "equal inclusion"
        equal_inclusion(t, outcomes, avg)
        stage = "support sensitivity"
        resolution(t, features, choices, regrets, outcomes)
    except (OSError, BadZipFile, csv.Error, ArithmeticError, LookupError, TypeError, ValueError, SyntaxError) as exc:
        print(f"FAIL [{stage}]: {exc}", file=sys.stderr)
        return 1
    print("PASS: Figs. 2-3: 13 field periods; 591 distant configurations. "
          "Fig. 5: 78 pairs, 21 points; 3/11 exact and 9/29 expanded distributions.")
    print("Fig. 6: K uniform ties 76.34; equal-inclusion minimum 63.65; Z = fixed upper 45.57 "
          "(15 outcome ties, 14 identical pairs); hindsight best pair 30.50. "
          "Upper vs Z across grids: 251 ties, 19 wins, 0 losses.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
