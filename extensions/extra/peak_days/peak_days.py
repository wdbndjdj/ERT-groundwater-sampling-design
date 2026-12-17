"""Summarize the existing July 20-24 Cape Cod contrast; no new model fits.

Pass the study/q1 directory. Reads three CSVs, prints aggregate JSON to stdout.
Python 3.10+, standard library only. All calculations use rational arithmetic
until the final display. No individual sample values are exported.
"""
import argparse
from collections import defaultdict
import csv
from datetime import date, timedelta
from fractions import Fraction as F
from itertools import combinations
import json
from pathlib import Path
from statistics import mean, median


def check(ok, detail):
    if not ok:
        raise ValueError(detail)


def table(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def july(n):
    return date(2002, 7, n)


def number(x):
    return round(float(x), 6)


def analyse(root):
    derived = root / "external_na/derived"
    channels = [(r["channel"], F(r["depth_m"])) for r in table(derived / "water_channels.csv")
                if r["depth_m"]]
    ports = [(c, d) for c, d in channels if 6 <= d <= 30]
    check(len(channels) == 15 and len(ports) == 13 and ports == sorted(ports, key=lambda t: t[1]),
          "unexpected port order")
    depths = [d for _, d in ports]
    a, b, c, e = [depths.index(F(s)) for s in ("10.85", "12.77", "14.61", "16.43")]
    upper = [i for i, d in enumerate(depths) if 7 <= d < F("14.6")]
    lower = [i for i, d in enumerate(depths) if F("14.6") <= d <= F("22.2")]
    check((len(upper), len(lower)) == (4, 5), "delivery interval")
    day_rows = defaultdict(list)
    for row in table(derived / "water.csv"):
        day_rows[date.fromisoformat(row["nominal_datetime"][:10])].append(row)

    def readings(t, port):
        return [F(row[port]) for row in day_rows[t] if row[port].strip()]

    ref = []
    for port, _ in ports:
        samples = [x for d in range(11, 16) for x in readings(july(d), port)]
        check(len(samples) == 5, "reference sample count")
        ref.append(median(samples))

    actions = {}
    for r in table(root / "sampling/depth/actions.csv"):
        if r["model"] in ("K", "Z") and r["k"] == "2":
            t = date.fromisoformat(r["date"]) + timedelta(days=1)
            key = (t, r["model"])
            pairs = [tuple(p) for p in json.loads(r["sets"])]
            check(key not in actions and len(set(pairs)) == len(pairs) == int(r["n_sets"]), key)
            actions[key] = pairs
    dates = sorted({t for t, _ in actions})
    check(dates == [july(17) + timedelta(i) for i in (*range(11), 12, 14, 16, 18)], "target calendar")
    window = [july(i) for i in range(20, 25)]
    signed, positive, capture, gain = {}, {}, {}, {}
    for t in dates:
        check(sorted(actions[t, "K"]) == list(combinations((a, b, c, e), 2)), "K selection")
        check(actions[t, "Z"] == ([(a, b)] if t != dates[-1] else [(c, e)]), "Z selection")
        signed[t] = [median(readings(t, port)) - ref[i] for i, (port, _) in enumerate(ports)]
        positive[t] = [max(F(0), x) for x in signed[t]]
        for model in ("K", "Z"):
            capture[t, model] = mean(max(positive[t][i], positive[t][j]) for i, j in actions[t, model])
        gain[t] = capture[t, "Z"] - capture[t, "K"]

    def summarize(ts):
        def avg(data, group):
            return number(mean(mean(data[t][i] for i in group) for t in ts))
        return dict(targets=len(ts), Z_wins=sum(gain[t] > 0 for t in ts),
                    ties=sum(gain[t] == 0 for t in ts), Z_losses=sum(gain[t] < 0 for t in ts),
                    mean_shortfall_reduction=number(mean(gain[t] for t in ts)),
                    mean_captured_Z=number(mean(capture[t, "Z"] for t in ts)),
                    mean_captured_K=number(mean(capture[t, "K"] for t in ts)),
                    upper_mean_positive=avg(positive, upper), lower_mean_positive=avg(positive, lower),
                    upper_mean_signed=avg(signed, upper), lower_mean_signed=avg(signed, lower))

    # Identify the larger member of Z's pair, not a causal partition of the gain.
    pair_winners, profile_winners = defaultdict(list), defaultdict(list)
    for t in window:
        for indices, groups in (((a, b), pair_winners), (range(len(ports)), profile_winners)):
            winners = [i for i in indices if positive[t][i] == max(positive[t][j] for j in indices)]
            check(len(winners) == 1, "tied window maximum")
            groups[str(float(depths[winners[0]]))].append(t.day)
        leader = max((a, b), key=positive[t].__getitem__)
        check(positive[t][leader] > max(positive[t][c], positive[t][e]), "leader outside selected pair")
        missing = [(i, j) for i, j in actions[t, "K"] if leader not in (i, j)]
        check(len(missing) == 3 and gain[t] == mean(
              positive[t][leader] - max(positive[t][i], positive[t][j]) for i, j in missing) / 2,
              "conditional comparison")
    window_summary = summarize(window)
    window_summary.update(pair_max_July_days=pair_winners, all_13_max_July_days=profile_winners,
                          mean_positive_10_85=number(mean(positive[t][a] for t in window)),
                          mean_positive_12_77=number(mean(positive[t][b] for t in window)),
                          mean_excess_over_12_77=number(mean(capture[t, "Z"]-positive[t][b] for t in window)),
                          days_upper_mean_positive_larger=sum(mean(positive[t][i] for i in upper) >
                                                              mean(positive[t][i] for i in lower) for t in window))

    # Reconcile the separate timing illustration, not part of the scoring rule.
    base, = [r for r in day_rows[july(16)] if r["nominal_datetime"] == "2002-07-16T06:34"]
    complete = [r for r in day_rows[july(19)] if all(r[p].strip() for p, _ in channels)]
    focal = ports[e][0]
    nine = readings(july(19), focal)
    timing = dict(n_16_43=len(nine), n_complete=len(complete),
                  mean_16_43_vs_July16_0634=number(mean(nine)-F(base[focal])),
                  complete_15_port_mean_vs_July16_0634=number(mean(
                      mean(F(r[p])-F(base[p]) for p, _ in channels) for r in complete)),
                  median_16_43_vs_pooled_reference=number(signed[july(19)][e]),
                  Z_captured=number(capture[july(19), "Z"]), K_expected=number(capture[july(19), "K"]))
    return dict(units="microSiemens per centimetre", target_year=2002,
                before=summarize([t for t in dates if t < window[0]]),
                July_20_to_24=window_summary,
                after=summarize([t for t in dates if t > window[-1]]),
                all_15_mean_shortfall_reduction=number(mean(gain.values())), July_19_timing=timing)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study_q1", type=Path)
    print(json.dumps(analyse(parser.parse_args().study_q1), indent=2, allow_nan=False))
