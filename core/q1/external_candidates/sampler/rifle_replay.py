"""Rifle water-only replay (protocol 15). Python 3.10+, standard library.

Data: P. E. Long et al. (2015), PANGAEA, doi:10.1594/PANGAEA.830258,
CC BY 3.0, https://creativecommons.org/licenses/by/3.0/. Derived summaries
only; see README.md and rifle.bib for attribution and transformations.
"""
import argparse
from collections import Counter, defaultdict
import csv
from datetime import date, datetime
from fractions import Fraction as F
from hashlib import sha256
from io import StringIO
import json
from pathlib import Path
import re
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parent
URL = "https://doi.pangaea.de/10.1594/PANGAEA.830258?format=textfile"
SHA = "ca845843cc2e30001eddfc3141aa9dc5ee330ca56ab4ff4fb2d8427f61537aa2"
PROTOCOL_SHA = "d90997aa4ee2328c023381014b77b0cbfdfc8af25dcbd85d5780f38659e897a3"
CACHE = ROOT / "local" / "rifle.tab"
REFERENCE = ROOT / "rifle_reference.json"
START = datetime(2010, 8, 10, 16, 3)
BASE = date(2010, 8, 6)
STOP = date(2010, 11, 20)
WELLS = ("CD-06", "CD-15")
DEPTHS = ("4.04", "4.95", "5.87")
BR = "Br- [mmol/l]"
PAIRS = ((0, 1), (0, 2), (1, 2))
FIXED = ("upper", "outer", "lower")
METHODS = FIXED + ("uniform", "full_previous", "two_only", "frozen_first")
UNIFORM = (F(1, 3),) * 3
SCENARIOS = ("primary", "adjacent_recorded", "timed_60min", "one_calendar_day", "signed")
NUMERIC = re.compile(r"[+-]?(?:\d+\.?\d*|\.\d+)(?:[Ee][+-]?\d+)?\Z")


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def source(path, download):
    if download:
        with urlopen(URL, timeout=60) as response:
            raw = response.read()
    else:
        raw = path.read_bytes()
    actual = sha256(raw).hexdigest()
    require(actual == SHA, f"Wrong source version: {actual}; expected {SHA}. No file replaced.")
    if download:
        path.parent.mkdir(parents=True, exist_ok=True)
        if path.exists():
            require(path.read_bytes() == raw, "Existing cache differs; use --raw with a new location.")
        else:
            with path.open("xb") as f:
                f.write(raw)
    return raw


def load(raw):
    """Read only label, stamp, depth and bromide from the verified archive."""
    grouped = {well: defaultdict(dict) for well in WELLS}
    tab = raw.decode("utf-8").split("*/", 1)[1].strip("\r\n")
    rows = csv.DictReader(StringIO(tab), delimiter="\t")
    for row in rows:
        label = row["Sample label"]
        well, _, suffix = label.rpartition("-")
        if well not in WELLS:
            continue
        stamp = datetime.fromisoformat(row["Date/Time"])
        d = stamp.date()
        if not (d < STOP):
            continue
        require(suffix in ("4", "5", "6"), f"Unmapped port: {label}")
        k = int(suffix) - 4
        require(row["Depth log [m]"] == DEPTHS[k], f"Changed depth for {label}")
        require(k not in grouped[well][d], f"Repeated port: {label} {d}")
        s = row[BR].strip()
        if not s:
            value, status = None, "blank"
        elif NUMERIC.fullmatch(s):
            value, status = F(s), "finite"
        else:
            value, status = None, "censored_or_nonnumeric"
        grouped[well][d][k] = (stamp, value, status)
    return grouped


def complete(obs):
    return len(obs) == 3 and all(x[1] is not None for x in obs.values())


def timed(obs):
    return all(x[0].strftime("%H:%M") != "00:00" for x in obs.values())


def span(obs):
    times = [x[0] for x in obs.values()]
    return int((max(times) - min(times)).total_seconds() / 60) if timed(obs) else None


def histogram(values):
    return {str(x): n for x, n in sorted(Counter(values).items())}


def visits(group):
    pre = [d for d, obs in group.items() if d < START.date() and complete(obs)]
    require(pre == [BASE], "The unique complete pre-release baseline must be 6 August.")
    ref = tuple(group[BASE][k][1] for k in range(3))
    recorded = sorted(d for d in group if START.date() <= d < STOP)
    eligible, dropped, missing = [], [], []
    counts = Counter({"blank": 0, "censored_or_nonnumeric": 0, "absent": 0, "finite": 0})
    for i, d in enumerate(recorded):
        obs = group[d]
        counts.update(x[2] for x in obs.values())
        counts["absent"] += 3 - len(obs)
        if not complete(obs):
            missing.append(d)
            continue
        if d == START.date() and (not timed(obs) or min(x[0] for x in obs.values()) <= START):
            dropped.append(d)
            continue
        signed = tuple(obs[k][1] - ref[k] for k in range(3))
        eligible.append((d, i, span(obs), signed))
    gaps = [(b[0] - a[0]).days for a, b in zip(eligible, eligible[1:])]
    spans = [e[2] for e in eligible if e[2] is not None]
    support = {
        "baseline_date": BASE.isoformat(),
        "baseline_clock_unspecified": not timed(group[BASE]),
        "recorded_visit_days": len(recorded),
        "incomplete_dates": [d.isoformat() for d in missing],
        "window_port_counts": dict(counts),
        "dropped_release_dates": [d.isoformat() for d in dropped],
        "complete_visits": len(eligible),
        "date_range": [eligible[0][0].isoformat(), eligible[-1][0].isoformat()],
        "day_gap_histogram": histogram(gaps),
        "minutes_between_ports_min_max": [min(spans), max(spans)] if spans else None,
        "unspecified_clock_dates": [e[0].isoformat() for e in eligible if e[2] is None],
        "over_60min_dates": [e[0].isoformat() for e in eligible if e[2] is not None and e[2] > 60],
    }
    return eligible, support


def fixed(k):
    return tuple(F(int(i == k)) for i in range(3))


def full(x):
    """Choose the two largest signed increments; average every cutoff tie."""
    sums = [x[i] + x[j] for i, j in PAIRS]
    top = max(sums)
    return tuple(F(int(s == top), sums.count(top)) for s in sums)


def advance(probs, x):
    """One step from the pairs actually selected; each branch sees two values."""
    out = [F(0)] * 3
    for p, (i, j) in zip(probs, PAIRS):
        keep = (i, j) if x[i] == x[j] else (i,) if x[i] > x[j] else (j,)
        for a in keep:
            for k, pair in enumerate(PAIRS):
                if a in pair:
                    out[k] += p / (2 * len(keep))
    require(sum(out) == 1 and min(out) >= 0, "Invalid two-sample distribution")
    return tuple(out)


def loss(probs, signed, clip):
    x = [max(F(0), y) for y in signed] if clip else signed
    return sum(p * (max(x) - max(x[i], x[j])) for p, (i, j) in zip(probs, PAIRS))


def path(eligible):
    """Only the preceding complete profile is visible when a choice is formed."""
    prev_two = UNIFORM
    frozen = full(eligible[0][3])
    for a, b in zip(eligible, eligible[1:]):
        # Filtering never restarts this recursion, even when a score is omitted.
        prev_two = advance(prev_two, a[3])
        choices = {m: fixed(k) for k, m in enumerate(FIXED)}
        choices.update(uniform=UNIFORM, full_previous=full(a[3]), two_only=prev_two, frozen_first=frozen)
        checks = {"primary", "signed"}
        if b[1] == a[1] + 1:
            checks.add("adjacent_recorded")
        if all(e[2] is not None and e[2] <= 60 for e in (a, b)):
            checks.add("timed_60min")
        if (b[0] - a[0]).days == 1:
            checks.add("one_calendar_day")
        yield checks, choices, b[3]


def avg(xs):
    return sum(xs, F(0)) / len(xs) if xs else None


def decimal(x):
    return None if x is None else round(float(x), 10)


def gtl(deltas):
    return [sum(d < 0 for d in deltas), sum(d == 0 for d in deltas), sum(d > 0 for d in deltas)]


def optimal(means):
    if means["upper"] is None:
        return []
    score = min(means[m] for m in FIXED)
    return [m for m in FIXED if means[m] == score]


def summarize(entries, scenario):
    scored = [(c, y) for flags, c, y in entries if scenario in flags]
    losses = [{m: loss(c[m], y, scenario != "signed") for m in METHODS} for c, y in scored]
    means = {m: avg([s[m] for s in losses]) for m in METHODS}
    answer = dict(n=len(scored), best_fixed_with_hindsight=optimal(means), methods={})
    for m in METHODS:
        upper = [s[m] - s["upper"] for s in losses]
        frozen = [s[m] - s["frozen_first"] for s in losses]
        answer["methods"][m] = {
            "mean_shortfall": decimal(means[m]),
            "minus_upper": decimal(avg(upper)),
            "gtl_vs_upper": gtl(upper),
            "minus_frozen": decimal(avg(frozen)),
            "gtl_vs_frozen": gtl(frozen),
            "distributions_different_from_frozen": sum(c[m] != c["frozen_first"] for c, _ in scored),
            "mean_pair_probability": [decimal(avg([c[m][k] for c, _ in scored])) for k in range(3)],
        }
    return answer, means


def replay(raw):
    grouped = load(raw)
    report = {
        "source_doi": "10.1594/PANGAEA.830258",
        "source_sha256": SHA, "protocol_sha256": PROTOCOL_SHA,
        "units": "mmol/L Br-", "pairs_in_order": list(FIXED),
        "positive_shortfall_except_signed": True,
        "support": {}, "scenarios": {},
    }
    paths = {}
    for well in WELLS:
        days, report["support"][well] = visits(grouped[well])
        paths[well] = list(path(days))
    for scenario in SCENARIOS:
        result = report["scenarios"][scenario] = {"by_well": {}}
        means = {}
        for well in WELLS:
            result["by_well"][well], means[well] = summarize(paths[well], scenario)
        if any(means[w]["upper"] is None for w in WELLS):
            result["equal_wells"] = None
            continue
        common = {m: avg([means[w][m] for w in WELLS]) for m in METHODS}
        result["equal_wells"] = {
            "mean_shortfall": {m: decimal(common[m]) for m in METHODS},
            "minus_upper": {m: decimal(common[m] - common["upper"]) for m in METHODS},
            "minus_frozen": {m: decimal(common[m] - common["frozen_first"]) for m in METHODS},
            "best_common_fixed_with_hindsight": optimal(common),
            "best_common_fixed_mean": decimal(min(common[m] for m in FIXED)),
            "best_by_well_fixed_mean": decimal(avg([min(means[w][m] for m in FIXED) for w in WELLS])),
        }
    return report


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--raw", type=Path, default=CACHE, help="Path for the unmodified PANGAEA export")
    cli.add_argument("--download", action="store_true", help="Fetch, validate SHA-256, and cache the exact export")
    cli.add_argument("--check", action="store_true", help="Require equality to the complete aggregate reference")
    cli.add_argument("--out", type=Path, help="Write a new summary, never overwrite the reference or source")
    args = cli.parse_args()
    report = replay(source(args.raw, args.download))
    if args.check:
        require(report == json.loads(REFERENCE.read_text(encoding="utf-8")), "Reference mismatch")
        print("Verified source and aggregate reference.")
    if args.out:
        require(args.out.resolve() not in (REFERENCE.resolve(), args.raw.resolve()), "Choose a separate output path.")
        args.out.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    for name, result in report["scenarios"].items():
        n = [rec["n"] for rec in result["by_well"].values()]
        summary = result["equal_wells"]
        print(name, n, summary["mean_shortfall"] if summary else "not estimable")


if __name__ == "__main__":
    main()
