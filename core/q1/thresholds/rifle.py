"""Protocol 16: local, equal-well Rifle inputs from the protocol 15 replay.

Run external_candidates/sampler/rifle_replay.py --download --check first,
or use its verified local cache. Long et al. (2015), PANGAEA.830258,
https://doi.org/10.1594/PANGAEA.830258, CC BY 3.0. Never export visit rows.
"""
from fractions import Fraction as Q
import importlib.util
import json
from pathlib import Path


BASE = Path(__file__).resolve().parents[1] / "external_candidates" / "sampler"
N = {"CD-06": 29, "CD-15": 39}
NAMES = ("upper", "outer", "lower", "uniform", "full_previous", "own_two", "frozen_first")


def _replay():
    spec = importlib.util.spec_from_file_location("rifle_protocol_15", BASE / "rifle_replay.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _rows(mod, well, visits):
    """Use original target dates, signed history and exact marginal laws."""
    for visit, (flags, choices, signed) in zip(visits[1:], mod.path(visits), strict=True):
        if "primary" not in flags or signed != visit[3]:
            raise ValueError("Unmatched Rifle transition")
        policies = {}
        for name in NAMES:
            src = "two_only" if name == "own_two" else name
            probs = choices[src]
            if len(probs) != 3 or any(not isinstance(p, Q) or p < 0 for p in probs) or sum(probs) != 1:
                raise ValueError(f"Invalid Rifle pair law: {name}")
            policies[name] = {e: p for e, p in zip(mod.PAIRS, probs) if p}
        y = tuple(max(Q(0), v) for v in signed)
        yield well, visit[0].isoformat(), Q(1, 2 * N[well]), y, policies


def _verify(rows, ref):
    """Check each loss via the chance of omitting the unique maximum."""
    means = {}
    for group in (*N, "equal_wells"):
        subset = [r for r in rows if group == "equal_wells" or r[0] == group]
        if group in N and len(set(r[1] for r in subset)) != N[group]:
            raise ValueError(f"Rifle date support differs: {group}")
        mass = sum(r[2] for r in subset)
        if mass != (Q(1, 2) if group in N else Q(1)):
            raise ValueError(f"Rifle weight mismatch: {group}")
        means[group] = {}
        for name in NAMES:
            total = Q(0)
            for _, _, wt, y, rules in subset:
                larger, second, _ = sorted(y, reverse=True)
                miss = tuple(i for i in range(3) if i != y.index(larger))
                total += wt * (larger - second) * rules[name].get(miss, Q(0))
            src = "two_only" if name == "own_two" else name
            expected = (ref["equal_wells"]["mean_shortfall"][src] if group == "equal_wells"
                        else ref["by_well"][group]["methods"][src]["mean_shortfall"])
            if round(float(total / mass), 10) != expected:
                raise ValueError(f"Rifle shortfall mismatch: {group}, {name}")
            means[group][name] = total / mass
    return means


def _build():
    mod = _replay()
    ref = json.loads(mod.REFERENCE.read_bytes())["scenarios"]["primary"]
    data = mod.load(mod.source(mod.CACHE, download=False))
    rows = []
    for well in N:
        visits, _ = mod.visits(data[well])
        rows.extend(_rows(mod, well, visits))
    return rows, _verify(rows, ref)


def panels():
    """Return only the Rifle record. Never pool its bromide units with EC."""
    return {"rifle": _build()[0]}


if __name__ == "__main__":
    panel, checked = _build()
    print(f"PASS Rifle: {len(panel)} transitions; 21 shortfalls matched (mmol/L).")
    for well, values in checked.items():
        print(well, {k: round(float(v), 10) for k, v in values.items()})
