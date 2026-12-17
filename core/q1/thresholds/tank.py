"""Six-well, next-round tank panel for protocol 16. No refits or observation exports."""
from collections import Counter
import csv
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

Q1 = Path(__file__).resolve().parents[1]
WELLS = ("W3", "W14", "W20", "W25", "W19", "W36")
DEPTHS = ("0.16", "0.26", "0.36")  # metres below surface
FIXED = {"upper": (0, 1), "extremes": (0, 2), "lower": (1, 2)}
RULES = ("K", "F", "repeat_K", "repeat_F", *FIXED, "uniform", "current_water")


def _check(ok, message):
    if not ok:
        raise ValueError("tank: " + message)


def _csv(path):
    with path.open("r", encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def _json(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def _verify(path, expected):
    _check(sha256(path.read_bytes()).hexdigest() == expected, "hash mismatch: " + path.name)


def _water(derived):
    # Preserve the original decimal precision: no floating-point pseudo-thresholds.
    evidence = _json(derived / "audit.json")["outputs"]
    _verify(derived / "fec.csv", evidence["fec.csv"]["sha256"])
    time, cell, ec = {}, {}, {}
    for r in _csv(derived / "fec.csv"):
        w = r["well"]
        if w not in WELLS:
            continue
        i = int(r["round"])
        seconds = Q(r["t_h"]) * 3600
        _check(abs(time.setdefault(i, round(seconds)) - seconds) < Q(1, 100000), "round time")
        xy = (int(20 * Q(r["x_m"]) / Q("4.2926")), int(12 * Q(r["y_m"]) / Q("2.4384")))
        _check(r["kind"] == "well" and cell.setdefault(w, xy) == xy, "well position")
        key = (i, w, DEPTHS.index(r["depth_m"]))
        _check(key not in ec, "duplicate water reading")
        z = Q(r["ec_us_cm"]) if r["ec_us_cm"] else None
        ec[key] = z if z is not None and 300 <= z <= 2000 else None
    _check(len(ec) == 32 * 6 * 3 and time[2] == 0 and len(set(cell.values())) == 6,
           "water panel")
    _check(all(time[i] < time[i + 1] for i in range(1, 32)), "water ordering")
    profiles = {}
    for i in range(2, 33):
        for w in WELLS:
            v = tuple(ec[i, w, j] for j in range(3))
            if None not in v:
                _check(all(10 % a.denominator == 0 for a in v), "water precision")
                profiles[i, w] = v
    _check(all((2, w) in profiles for w in WELLS), "time-zero reference")
    return time, cell, profiles


def _surface(acquisition):
    # Central-shot bin assignment, but require the *last* shot at decision time.
    support = acquisition / "new_support"
    audit = _json(support / "audit.json")
    _check(audit["common_keys"] == 152 and audit["shared_electrodes"] == 0, "surface support")
    _verify(acquisition / "scan_audit.csv", audit["mask_sha256"])
    _verify(support / "held_fields.npz", audit["field_sha256"])
    scans = _csv(acquisition / "scan_audit.csv")
    _check([int(r["scan"]) for r in scans] == list(range(1, 1797)), "scan order")
    rejected = {int(r["scan"]) for r in scans if int(r["quarantine"])}
    _check(rejected == set(range(374, 420)), "retrospective exclusion")
    groups = {b: [] for b in range(1, 26)}
    for r in scans:
        n = int(r["scan"])
        start, mid, last = (int(r[k]) for k in ("first_s", "mid_s", "last_s"))
        if n not in rejected and (0 <= start <= last < 72*3600 or start >= 72*3600):
            groups[1 + mid // 43200].append((n, last))
    _check(sum(map(len, groups.values())) == 1649, "complete scans")
    for row in _csv(acquisition / "time_support.csv"):
        if row["endpoint"].startswith("bin_"):
            g = groups[int(row["endpoint"][4:])]
            _check((len(g), g[0][0], g[-1][0]) ==
                   tuple(int(row[k]) for k in ("scans", "first_scan", "last_scan")), "bin support")
    last = {b: max(t for _, t in g) for b, g in groups.items()}
    with np.load(support / "held_fields.npz", allow_pickle=False) as f:
        _check(f["names"].tolist()[:2] == ["K", "F"], "model order")
        fields = f["fields"][:, :, :2]
    _check(fields.shape == (26, 4, 2, 960) and np.isfinite(fields).all(), "surface fields")
    # Average the four physical fields at each location, not their ranks.
    return last, fields.mean(axis=1).reshape(26, 2, 20, 12, 4)


def _law(scores):
    # Every optimal pair omits a minimum; give tied completions equal probability.
    pairs = [p for p in FIXED.values() if scores[3 - sum(p)] == min(scores)]
    return {p: Q(1, len(pairs)) for p in pairs}


def _shortfall(rows, name):
    return sum(weight * sum(p * (max(y) - max(y[i], y[j]))
                            for (i, j), p in laws[name].items())
               for _, _, weight, y, laws in rows)


def _validate(rows, selected, time, last, reproduced):
    audit = _json(reproduced / "audit.json")
    _verify(Q1 / "protocols/14_tank_decisions.md", audit["protocol_sha256"])
    _check([i for i, _ in selected] == [*range(6, 24), *range(26, 32)], "decision rounds")
    counts = Counter(b for _, b in selected)
    _check(len(rows) == audit["well_transitions"] == 144 and
           len(selected) == audit["transitions"] == 24 and len(counts) == audit["unique_bins"] == 14
           and {str(k): n for k, n in Counter(counts.values()).items()} ==
           audit["transitions_per_bin_histogram"], "matched panel")
    for key, leads in (
        ("round_lead_hours", [time[i+1] - time[i] for i, _ in selected]),
        ("last_electrical_reading_to_target_hours", [time[i+1] - last[b] for i, b in selected]),
    ):
        _check(min(leads) > 0 and [min(leads)/3600, max(leads)/3600] == audit[key], key)
    stats = {r["rule"]: r for r in _csv(reproduced / "summary.csv")
             if (r["panel"], r["weighting"], r["phase"]) == ("primary", "transition", "all")}
    for name in RULES:
        ref = stats[name]
        laws = [v[name] for *_, v in rows]
        _check(all(sum(p.values()) == 1 and all(a > 0 for a in p.values()) for p in laws), name)
        observed = [sum(p == {pair: Q(1)} for p in laws) for pair in FIXED.values()]
        observed.append(sum(len(p) > 1 for p in laws))
        _check(observed == [int(ref[k]) for k in ("upper_only", "extremes_only", "lower_only", "mixed")],
               name + " choice frequencies")
        _check(abs(_shortfall(rows, name) - Q(ref["shortfall"])) < Q(1, 10**10),
               name + " mean shortfall")


def panels(*, tank=None, reproduced=None):
    """Default paths are the unpacked public study and the private tank rerun."""
    tank = Path(tank) if tank is not None else Q1.parent.parent / "tank_private/q1/external_lab/tank"
    run = Path(reproduced) if reproduced is not None else Q1 / "external_candidates/tank_eval/reproduced"
    time, cells, profiles = _water(tank / "derived")
    last, fields = _surface(tank / "acquisition")
    first, selected, rows = {}, [], []
    for i in range(3, 32):
        b = max((b for b, t in last.items() if max(b * 43200, t) <= time[i]), default=0)
        if b < 2 or not all((r, w) in profiles for r in (i, i+1) for w in WELLS):
            continue
        selected.append((i, b))
        for w in WELLS:
            x, y = cells[w]
            policies = {}
            for k, model in enumerate(("K", "F")):
                # Depth blocks 1,2,3, including the base clamped to the last block.
                policies[model] = _law(np.round(fields[b, k, x, y, 1:], 8))
            for model in ("K", "F"):
                policies["repeat_" + model] = first.setdefault((w, model), policies[model]).copy()
            policies.update({name: {pair: Q(1)} for name, pair in FIXED.items()})
            policies["uniform"] = {pair: Q(1, 3) for pair in FIXED.values()}
            # Signed current profile for persistence; positive part only for the target.
            base = profiles[2, w]
            policies["current_water"] = _law(tuple(a-c for a, c in zip(profiles[i, w], base)))
            rises = tuple(max(Q(0), a-c) for a, c in zip(profiles[i+1, w], base))
            rows.append((w, str(i+1), Q(1, 144), rises, policies))
    _validate(rows, selected, time, last, run)
    return {"tank": rows}


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tank", type=Path)
    ap.add_argument("--reproduced", type=Path)
    data = panels(**vars(ap.parse_args()))["tank"]
    print("PASS: 6 wells, 24 transitions, 14 electrical bins, 144 well-targets.")
    for policy in RULES:
        print(policy, "mean shortfall (uS/cm):", _shortfall(data, policy))
