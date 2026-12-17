#!/usr/bin/env python3
"""Offline Cape Cod fixed-depth and update sensitivity analysis. Python 3.11+."""
import argparse
import csv
import hashlib
import io
import json
import sys
from datetime import date, timedelta
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
from statistics import mean, median

BASE = Path(__file__).resolve().parent
REF = BASE / "reference"
MODELS = ("K", "Z", "ZK")
PAIRS = tuple(combinations(range(13), 2))
GEOMETRY = "sampling/electrical/geometry.csv"
PROFILES = "sampling/depth/profiles.csv"
ACTIONS = "sampling/depth/actions.csv"
WATER = "external_na/derived/water.csv"
ENDPOINT = "audit_sampling/endpoint/results/daily.csv"
FRONTIER = "sampling/water_score/frontier_daily.csv"
FIXED = "sampling/water_score/fixed.csv"
DAILY = "sampling/water_score/daily.csv"
INPUTS = (GEOMETRY, PROFILES, ACTIONS, WATER, ENDPOINT, FRONTIER, FIXED, DAILY)
RESULTS = ("checks.json", "pairs.csv", "singles.csv", "omissions.csv", "stops.csv", "timing.csv",
           "normalized.json", "pairs_relative.csv")


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def json_bytes(data):
    return (json.dumps(data, indent=2, allow_nan=False) + "\n").encode()


def csv_bytes(rows):
    out = io.StringIO(newline="")
    writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return out.getvalue().encode()


def records(data):
    return list(csv.DictReader(io.StringIO(data.decode("utf-8-sig"), newline="")))


def six(x):
    return round(float(x), 6)


def nine(x):
    return f"{float(x):.9f}"


def top_pairs(group, ports):
    """All two-port maxima after rounding each mean profile component to 8 places."""
    z = [round(mean(Q(r[p]) for r in group) * 10**8) for p in ports]
    scores = {(i, j): z[i] + z[j] for i, j in PAIRS}
    best = max(scores.values())
    return tuple(pair for pair in PAIRS if scores[pair] == best)


def electrical(read):
    geometry = read(GEOMETRY)
    ports = [r["channel"] for r in geometry]
    depths = [r["depth_m"] for r in geometry]
    require(len(set(ports)) == len(set(depths)) == len(geometry) == 13, "port support")
    profiles = [r for r in read(PROFILES) if r["model"] in MODELS]
    actions = [r for r in read(ACTIONS) if r["k"] == "2" and r["model"] in MODELS]
    dates = sorted({r["date"] for r in actions})
    by_key = {(r["model"], r["date"]): r for r in actions}
    require(len(dates) == 15 and len(actions) == len(by_key) == 45, "date/model coverage")
    survey_ids = {(r["survey"], r["date"]) for r in profiles}
    require(len(survey_ids) == 30 and len(profiles) == 90, "profile coverage")
    laws, matches, repeated = {}, {}, {}
    for m in MODELS:
        assigned = {(r["survey"], r["date"]) for r in profiles if r["model"] == m}
        require(assigned == survey_ids, "unmatched survey identifiers")
        laws[m], all_profiles, multi_profiles = [], [], []
        for t in dates:
            action = by_key[m, t]
            group = [r for r in profiles if (r["model"], r["date"]) == (m, t)]
            require(len(group) == int(action["n_surveys"]) > 0, "profile count")
            law = top_pairs(group, ports)
            archived = tuple(tuple(pair) for pair in json.loads(action["sets"]))
            require(law == archived and len(law) == int(action["n_sets"]), "pair distribution")
            laws[m].append(law)
            if t != dates[0]:
                matched = [top_pairs([r], ports) == law for r in group]
                all_profiles.extend(matched)
                if len(group) > 1:
                    multi_profiles.extend(matched)
        matches[m] = [sum(all_profiles), len(all_profiles)]
        repeated[m] = [sum(multi_profiles), len(multi_profiles)]
    return ports, depths, dates, laws, matches, repeated


def responses(read, ports, targets):
    water = read(WATER)

    def observations(start, end):
        rows = [r for r in water if start <= r["nominal_datetime"][:10] <= end]
        return [[Q(r[p]) for r in rows if r[p].strip()] for p in ports]

    pre = observations("2002-07-11", "2002-07-15")
    require(all(len(x) == 5 for x in pre), "pooled pre-release counts")
    baseline = list(map(median, pre))
    values = []
    for t in targets:
        obs = observations(t, t)
        require(all(5 <= len(x) <= 13 for x in obs), "incomplete target: " + t)
        values.append([max(Q(0), median(x) - b) for x, b in zip(obs, baseline, strict=True)])
    return values


def crosscheck(read, dates, targets, peaks, laws, current, upper, winners, ports):
    """Match core fractions exactly, and core floating-point summaries to 1e-9."""
    exact = [r for r in read(ENDPOINT) if r["model"] in (*MODELS, "upper")]
    frontier = [r for r in read(FRONTIER) if r["variant"] == "primary" and r["model"] in MODELS]
    require(len(exact) == 60 and len(frontier) == 45, "core row counts")
    a = {(r["model"], r["decision"]): r for r in exact}
    b = {(r["model"], r["date"]): r for r in frontier}
    for j, t in enumerate(dates):
        for m in (*MODELS, "upper"):
            law = (upper,) if m == "upper" else laws[m][j]
            score = current[m][j]
            row = a[m, t]
            require(row["target"] == targets[j] and int(row["n_pairs"]) == len(law)
                    and int(row["same_upper_action"]) == (law == (upper,)), "core action " + t)
            expected = (peaks[j], peaks[j] - score, score)
            require(tuple(Q(row["max_" + key]) for key in ("oracle", "utility", "regret"))
                    == expected, "core exact score " + m + " " + t)
            if m != "upper":
                row = b[m, t]
                require(row["target"] == targets[j] and row["k"] == "2"
                        and all(abs(Q(row[k]) - v) <= Q(1, 10**9) for k, v in
                                zip(("oracle", "utility", "regret"), expected, strict=True)),
                        "core frontier score " + m + " " + t)
    fixed = {r["variant"]: r for r in read(FIXED)}
    daily = {(r["variant"], r["decision"]): r for r in read(DAILY) if r["model"] == "best_fixed"}
    for variant, (indices, losses) in winners.items():
        row = fixed[variant]
        require(row["ports"] == "+".join(ports[i] for i in indices) and row["n_tied"] == "1"
                and Q(row["regret"]) == mean(losses), "core fixed winner: " + variant)
        for j, t in enumerate(dates):
            row = daily[variant, t]
            require(row["target"] == targets[j] and Q(row["regret"]) == losses[j],
                    "core fixed score: " + variant + " " + t)


def frontier_tables(dates, laws, score, current):
    """Keep each stopping distribution, not an individual draw, on later decisions."""
    stops, timing = [], []
    n = len(dates)
    for m in MODELS:
        for i, t in enumerate(dates[:-1]):
            later = range(i + 1, n)
            delta = [score(laws[m][i], j) - current[m][j] for j in later]
            full = sum(delta) / n
            stops.append(dict(model=m, last_update=t, subsequent_targets=len(later),
                              update_wins=sum(x > 0 for x in delta), ties=delta.count(0),
                              update_losses=sum(x < 0 for x in delta),
                              subsequent_mean_gain=six(mean(delta)), common15_mean_gain=six(full),
                              common15_mean_gain_exact=str(full),
                              different_choice_laws=sum(laws[m][i] != laws[m][j] for j in later)))
        # The timing comparison uses only the 14 targets with a preceding decision.
        later = range(1, n)
        row = dict(model=m, n_dates=len(later), current=nine(mean(current[m][1:])),
                   previous=None, first=None)
        for label, index in (("previous", lambda j: j - 1), ("first", lambda j: 0)):
            comparator = [score(laws[m][index(j)], j) for j in later]
            delta = [x - y for x, y in zip(comparator, current[m][1:], strict=True)]
            dropped = [(sum(delta) - x) / (len(delta) - 1) for x in delta]
            row[label] = nine(mean(comparator))
            row[label + "_minus_current"] = nine(mean(delta))
            row[label + "_changed"] = sum(laws[m][index(j)] != laws[m][j] for j in later)
            row[label + "_current_lower"] = sum(x > 0 for x in delta)
            row[label + "_equal"] = delta.count(0)
            row[label + "_current_higher"] = sum(x < 0 for x in delta)
            row[label + "_drop1_min"] = nine(min(dropped))
            row[label + "_drop1_max"] = nine(max(dropped))
        timing.append(row)
    return stops, timing


def ranked_pairs(ranks, anchor):
    return csv_bytes([dict(rank=i, contains_anchor=int(anchor in p), mean_shortfall=nine(x))
                      for i, (x, p) in enumerate(ranks, 1)])


def sensitivities(depths, dates, targets, peaks, single, pair, anchor, laws, current, score):
    """Change the loss, not the actions. Keep the absolute-loss anchor for grouping."""
    n = len(dates)
    days = range(n)
    require(all(peak > 0 for peak in peaks), "undefined relative shortfall")

    def relative(losses):
        return mean(losses[j] / peaks[j] for j in days)

    singles = sorted((relative(values), p[0]) for p, values in single.items())
    ranks = sorted((relative(values), p) for p, values in pair.items())
    z = relative(current["Z"])
    inside = [x for x, p in ranks if anchor in p]
    outside = [x for x, p in ranks if anchor not in p]
    comparisons = {}
    for m in MODELS:
        updated = relative(current[m])
        first = mean(score(laws[m][0], j) / peaks[j] for j in days)
        gains, ties = [], []
        for i in range(n - 1):
            delta = [(score(laws[m][i], j) - current[m][j]) / peaks[j] for j in range(i + 1, n)]
            gains.append(sum(delta) / n)
            ties.append(delta.count(0))
        require(first - updated == gains[0], "relative first-stop identity")
        comparisons[m] = dict(
            updated_percent=six(100 * updated), first_frozen_percent=six(100 * first),
            subsequent_ties_by_stop=ties,
            all_subsequent_scores_tied=sum(count == n - i - 1 for i, count in enumerate(ties)),
            common15_gain_percentage_points=[six(100 * gain) for gain in gains])

    # One absolute-scale deletion, including a fresh ranking of single ports.
    omit = targets.index("2002-07-23")

    def kept(losses):
        return (sum(losses) - losses[omit]) / (n - 1)

    best, port = min((kept(values), p[0]) for p, values in single.items())
    best_out, best_pair = min((kept(x), p) for p, x in pair.items() if anchor not in p)
    worst_in = max(kept(x) for p, x in pair.items() if anchor in p)
    deleted = dict(omitted_target=targets[omit], remaining_targets=n - 1, units="microSiemens/cm",
                   best_single_depth_m=depths[port], best_single_mean=six(best),
                   worst_with_anchor_mean=six(worst_in),
                   best_without_anchor_depths_m=[depths[k] for k in best_pair],
                   best_without_anchor_mean=six(best_out), gap=six(best_out - worst_in))
    summary = dict(
        targets_with_positive_maximum=n, absolute_anchor_m=depths[anchor],
        best_single_depth_m=depths[singles[0][1]], best_single_percent=six(100 * singles[0][0]),
        best_pair_depths_m=[depths[i] for i in ranks[0][1]],
        with_anchor_count_min_max_percent=[len(inside), six(100 * min(inside)), six(100 * max(inside))],
        without_anchor_count_min_max_percent=[len(outside), six(100 * min(outside)), six(100 * max(outside))],
        fixed_pair_counts_better_equal_worse_than_Z=[sum(x < z for x, p in ranks),
                                                    sum(x == z for x, p in ranks),
                                                    sum(x > z for x, p in ranks)],
        last_updates=dates[:-1], comparisons=comparisons, absolute_scale_omission=deleted)
    return {"normalized.json": json_bytes(summary), "pairs_relative.csv": ranked_pairs(ranks, anchor)}


def compute(q1, pins):
    hashes = {}

    def read(name):
        path = q1 / name
        require(path.resolve().is_relative_to(q1), "input path leaves study: " + name)
        data = path.read_bytes()
        hashes[name] = sha(data)
        require(hashes[name] == pins[name], "core input fingerprint: " + name)
        return records(data)

    ports, depths, dates, laws, matches, repeated = electrical(read)
    # All selection distributions have been reconstructed before accessing water.
    targets = [(date.fromisoformat(t) + timedelta(days=1)).isoformat() for t in dates]
    days = range(len(dates))
    water = responses(read, ports, targets)
    peaks = list(map(max, water))
    single = {(i,): [peaks[j] - water[j][i] for j in days] for i in range(13)}
    pair = {(u, v): [min(single[u,][j], single[v,][j]) for j in days] for u, v in PAIRS}

    def score(distribution, j):
        return mean(pair[p][j] for p in distribution)

    current = {m: [score(laws[m][j], j) for j in days] for m in MODELS}
    singles = sorted((mean(values), p[0]) for p, values in single.items())
    ranks = sorted((mean(values), p) for p, values in pair.items())
    anchor = singles[0][1]
    extra = depths.index("10.85")
    upper = (extra, anchor)
    require(depths[anchor] == "12.77" and singles[0][0] < singles[1][0], "single-depth leader")
    current["upper"] = pair[upper]
    require(current["Z"] == current["upper"], "Z vs upper daily score")
    winner = ranks[0][1]
    winners = {"primary": (winner, pair[winner]), "budget1": ((anchor,), single[anchor,])}
    crosscheck(read, dates, targets, peaks, laws, current, upper, winners, ports)
    require(set(hashes) == set(INPUTS), "missing input checks")

    with_anchor = [x for x, p in ranks if anchor in p]
    without_anchor = [x for x, p in ranks if anchor not in p]
    gap = min(without_anchor) - max(with_anchor)
    margins = []
    for j in days:
        remaining = {p: (sum(values) - values[j]) / (len(days) - 1) for p, values in pair.items()}
        margins.append(min(x for p, x in remaining.items() if anchor not in p)
                       - max(x for p, x in remaining.items() if anchor in p))
    added = [single[anchor,][j] - pair[upper][j] for j in days]
    upper_mean = mean(current["upper"])
    stops, timing = frontier_tables(dates, laws, score, current)
    summary = dict(
        units="microSiemens/cm",
        scope="One sampler and one release. Retrospective sensitivity, not independent replicates or prospective stopping advice.",
        single_survey_check_scope="Matched individual vs date-mean action distributions, excluding first date",
        matching_surveys_vs_total=matches, matching_surveys_on_multi_profile_dates=repeated,
        observed_means={m: six(mean(current[m])) for m in MODELS},
        fixed_pair_counts_better_equal_worse_than_Z=[
            sum(x < upper_mean for x, p in ranks), sum(x == upper_mean for x, p in ranks),
            sum(x > upper_mean for x, p in ranks)],
        single_depth_ranking=[[depths[i], six(x)] for x, i in singles],
        paired_with_best_single=[len(with_anchor), six(min(with_anchor)), six(max(with_anchor))],
        paired_without_best_single=[len(without_anchor), six(min(without_anchor)), six(max(without_anchor))],
        gap=six(gap), omit_one_gap_range=[six(min(margins)), six(max(margins))],
        omit_one_strict_separation=sum(x > 0 for x in margins),
        extra_port_10_85_over_12_77=dict(mean_gain=six(mean(added)), days_improved=sum(x > 0 for x in added)),
        strongest_static_pair=[depths[i] for i in winner], strongest_static_pair_shortfall=six(ranks[0][0]),
        stops_with_all_subsequent_scores_tied={
            m: sum(r["ties"] == r["subsequent_targets"] for r in stops if r["model"] == m) for m in MODELS},
        omission_losing_strict_separation=[targets[j] for j in days if margins[j] <= 0],
        target_dates_helped_by_10_85=[targets[j] for j in days if added[j] > 0],
        decisions=dates, targets=targets,
        Z_vs_upper_equal_choices=sum(law == (upper,) for law in laws["Z"]),
        Z_vs_upper_equal_scores=sum(current["Z"][j] == current["upper"][j] for j in days),
        input_hashes=hashes)
    return {
        "checks.json": json_bytes(summary),
        "pairs.csv": ranked_pairs(ranks, anchor),
        "singles.csv": csv_bytes([dict(rank=i, depth_m=depths[k], mean_shortfall=nine(x))
                                  for i, (x, k) in enumerate(singles, 1)]),
        "omissions.csv": csv_bytes([dict(omitted_target=targets[j], remaining_targets=len(days) - 1,
                                         separation_gap=nine(x), strict=int(x > 0))
                                    for j, x in enumerate(margins)]),
        "stops.csv": csv_bytes(stops), "timing.csv": csv_bytes(timing),
        **sensitivities(depths, dates, targets, peaks, single, pair, anchor, laws, current, score)}


def inventory(folder):
    result = {}
    for file in sorted(folder.rglob("*")):
        require(not file.is_symlink() and not getattr(file, "is_junction", lambda: False)()
                and file.resolve().is_relative_to(folder), "linked entry: " + file.name)
        if file.is_file():
            result[file.relative_to(folder).as_posix()] = sha(file.read_bytes())
    return result


def verify():
    """Verify the distribution and identities available from the aggregates alone."""
    expected = {"README.md", "reproduce.py", *("reference/" + n for n in RESULTS)}
    files = inventory(BASE)
    manifest = files.pop("MANIFEST.sha256")
    require(set(files) == expected, "distribution file inventory")
    actual = "".join(f"{files[n]}  {n}\n" for n in sorted(files)).encode()
    require(sha(actual) == manifest, "distribution manifest mismatch")
    ref = {name: (REF / name).read_bytes() for name in RESULTS}
    summary = json.loads(ref["checks.json"])
    pins = summary["input_hashes"]
    require(set(pins) == set(INPUTS) and all(len(v) == 64 and int(v, 16) >= 0 for v in pins.values()),
            "study fingerprints")
    pairs, singles, omissions, stops, timing = [records(ref[n]) for n in RESULTS[1:6]]
    relative = records(ref["pairs_relative.csv"])
    normalized = json.loads(ref["normalized.json"])
    require([len(x) for x in (pairs, singles, omissions, stops, timing)] == [78, 13, 15, 42, 3],
            "aggregate table sizes")
    for rows in (pairs, singles, relative):
        values = [Q(r["mean_shortfall"]) for r in rows]
        require(values == sorted(values) and min(values) >= 0
                and all(int(r["rank"]) == i for i, r in enumerate(rows, 1)), "rank sequence")
    require([[r["depth_m"], six(Q(r["mean_shortfall"]))] for r in singles]
            == summary["single_depth_ranking"] and singles[0]["depth_m"] == "12.77", "single-depth ranking")
    for flag, key in (("1", "paired_with_best_single"), ("0", "paired_without_best_single")):
        group = [Q(r["mean_shortfall"]) for r in pairs if r["contains_anchor"] == flag]
        require([len(group), six(min(group)), six(max(group))] == summary[key], "pair class " + key)
    require(summary["gap"] == 18.1 and Q(pairs[12]["mean_shortfall"]) - Q(pairs[11]["mean_shortfall"])
            == Q("18.1"), "pair separation")
    require([r["omitted_target"] for r in omissions] == summary["targets"]
            and all(r["remaining_targets"] == "14" and int(r["strict"]) == (Q(r["separation_gap"]) > 0)
                    for r in omissions)
            and [r["omitted_target"] for r in omissions if r["strict"] == "0"]
            == summary["omission_losing_strict_separation"] == ["2002-07-23"], "leave-one-target-out")
    require(summary["matching_surveys_vs_total"] == {"Z": [28, 28], "ZK": [28, 28], "K": [27, 28]}
            and (summary["Z_vs_upper_equal_choices"], summary["Z_vs_upper_equal_scores"]) == (14, 15),
            "choice and score identities")
    require(len(relative) == len(pairs) and normalized["targets_with_positive_maximum"] == len(omissions)
            and normalized["absolute_anchor_m"] == singles[0]["depth_m"]
            and normalized["last_updates"] == summary["decisions"][:-1], "relative support and dates")
    values = [Q(r["mean_shortfall"]) * 100 for r in relative]
    require(max(values) <= 100 and min(values) >= 0, "relative shortfall out of range")
    for flag, prefix in (("1", "with"), ("0", "without")):
        group = [Q(r["mean_shortfall"]) * 100 for r in relative if r["contains_anchor"] == flag]
        count, lo, hi = normalized[prefix + "_anchor_count_min_max_percent"]
        require(count == len(group) == sum(r["contains_anchor"] == flag for r in pairs)
                and abs(float(min(group)) - lo) < 1e-6 and abs(float(max(group)) - hi) < 1e-6,
                "relative pair class: " + prefix)
    z = normalized["comparisons"]["Z"]["updated_percent"]
    better = sum(float(x) < z - 1e-6 for x in values)
    worse = sum(float(x) > z + 1e-6 for x in values)
    require([better, len(values) - better - worse, worse] == normalized["fixed_pair_counts_better_equal_worse_than_Z"],
            "relative pair ranks vs Z")
    drop = normalized["absolute_scale_omission"]
    removed, = [r for r in omissions if r["omitted_target"] == drop["omitted_target"]]
    require(drop["best_single_depth_m"] == normalized["absolute_anchor_m"]
            and normalized["absolute_anchor_m"] not in drop["best_without_anchor_depths_m"]
            and drop["remaining_targets"] == int(removed["remaining_targets"])
            and abs(drop["best_without_anchor_mean"] - drop["worst_with_anchor_mean"] - drop["gap"]) < 2e-6
            and six(Q(removed["separation_gap"])) == drop["gap"], "absolute deletion comparison")
    for m in MODELS:
        group = [r for r in stops if r["model"] == m]
        require([r["last_update"] for r in group] == summary["decisions"][:-1], "stop coverage: " + m)
        for i, r in enumerate(group):
            after = int(r["subsequent_targets"])
            wins, ties, losses = (int(r[k]) for k in ("update_wins", "ties", "update_losses"))
            exact = Q(r["common15_mean_gain_exact"])
            require(wins + ties + losses == after == 14 - i and min(wins, ties, losses) >= 0
                    and wins + losses <= int(r["different_choice_laws"]) <= after, "stop counts: " + m)
            require(six(exact) == float(r["common15_mean_gain"])
                    and six(exact * 15 / after) == float(r["subsequent_mean_gain"]), "stop denominators")
            changed = m == "ZK" and i < 3
            require((ties == after) == (not changed) and exact == (Q(12997, 90) if changed else 0),
                    "stop scores: " + m)
        item, = [r for r in timing if r["model"] == m]
        require(item["n_dates"] == "14" and abs(Q(item["first_minus_current"]) -
                Q(group[0]["common15_mean_gain_exact"]) * 15 / 14) <= Q(1, 10**9), "first survey contrast")
        rescaled = normalized["comparisons"][m]
        gains = rescaled["common15_gain_percentage_points"]
        require(rescaled["subsequent_ties_by_stop"] == [int(r["ties"]) for r in group]
                and rescaled["all_subsequent_scores_tied"] == summary["stops_with_all_subsequent_scores_tied"][m]
                and len(gains) == len(group)
                and abs(rescaled["first_frozen_percent"] - rescaled["updated_percent"] - gains[0]) < 2e-6
                and all(gains[i] == 0 for i, r in enumerate(group) if r["ties"] == r["subsequent_targets"]),
                "relative stop comparisons: " + m)
    print("PASS offline: 78 pairs, 13 singles, 15 omissions, 42 stops, 3 timing rows")
    print("PASS relative ranks and update contrasts, absolute-scale omission")
    print("MANIFEST.sha256:", manifest)
    return ref, pins, manifest


def compare(actual, expected):
    require(set(actual) == set(expected), "aggregate inventory")
    for name, data in actual.items():
        require(data == expected[name], "aggregate mismatch: " + name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("verify", help="check the package and aggregate identities without study data")
    for name in ("run", "check"):
        child = commands.add_parser(name, help="compute results" if name == "run" else "validate saved results")
        child.add_argument("--q1", type=Path, required=(name == "run"),
                           help="completed core study/q1; optional on check to recompute")
        child.add_argument("--out", type=Path, required=True, help="new directory" if name == "run"
                           else "existing results directory")
    args = parser.parse_args()
    expected, pins, manifest = verify()
    if args.command == "verify":
        return
    out = args.out.resolve()
    run = args.command == "run"
    require(not out.is_relative_to(BASE) and not BASE.is_relative_to(out), "keep results outside package")
    require(not out.exists() if run else out.is_dir(), "run needs a new output; check needs existing results")
    if args.q1 is not None:
        q1 = args.q1.resolve(strict=True)
        core = q1.parent.parent if (q1.parent.parent / "COMPLETE.json").is_file() else q1
        require(not out.is_relative_to(core) and not core.is_relative_to(out), "keep results outside core")
        results = compute(q1, pins)
        compare(results, expected)
        print("PASS recomputed: 8 input digests, 45 electrical distributions and 45 primary daily scores;")
        print("     fixed upper pair and both fixed winners on 15 targets; all", len(RESULTS), "reference files match")
    receipt = json_bytes({"package_manifest_sha256": manifest, "input_sha256": pins,
                          "output_sha256": {n: sha(expected[n]) for n in RESULTS}})
    if run:
        out.mkdir(parents=True, exist_ok=False)
        for name in RESULTS:
            with (out / name).open("xb") as file:
                file.write(results[name])
        with (out / "COMPLETE.json").open("xb") as file:
            file.write(receipt)
    require(set(inventory(out)) == {*RESULTS, "COMPLETE.json"}, "result directory inventory")
    compare({n: (out / n).read_bytes() for n in RESULTS}, expected)
    require((out / "COMPLETE.json").read_bytes() == receipt, "result receipt")
    print("PASS saved summaries and COMPLETE.json")


if __name__ == "__main__":
    try:
        main()
    except (OSError, KeyError, ValueError, TypeError, csv.Error, ZeroDivisionError) as exc:
        print("STOP:", exc, file=sys.stderr)
        sys.exit(1)
