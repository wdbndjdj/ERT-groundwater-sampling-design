"""Post hoc Cape Cod check, separate from protocols 16 and 17.

Usage: python -I -B distributed.py PATH/TO/study/q1 [--check summary.csv]
Use a trusted completed reproduction, including thresholds/{cape,envelope,robust}.py.
Only reads the study. Stdout is aggregate CSV; no visit, threshold, or witness is saved.
Water data: K. Singha (2019), HydroShare, doi:10.4211/hs.d2481d34e4414494a24a0be0f14bd3a1,
CC BY-NC 4.0. This check transforms existing electrical rankings and water measurements.
"""
import argparse
import csv
from fractions import Fraction as F
from hashlib import sha256
from io import StringIO
from itertools import product
import json
from pathlib import Path
import sys

sys.dont_write_bytecode = True
import numpy as np

CONTROLS = ("background", "matched", "informed")


def require(ok, why):
    if not ok:
        raise ValueError(why)


def laws(root, cape):
    """Rebuild all 45 probability vectors before opening the water observations."""
    electrical = root / "sampling/electrical"
    checks = json.loads((root / "sampling/water_score/checks.json").read_bytes())
    lock = json.loads((electrical / "lock.json").read_bytes())
    for path, pin in [(electrical / "lock.json", checks["electrical"])] + [
        (electrical / k, lock["files"][k]) for k in ("dates.csv", "geometry.csv")
    ]:
        require(sha256(path.read_bytes()).hexdigest() == pin, "electrical lock")
    g = list(cape.rows("sampling/electrical/geometry.csv"))
    labels = tuple(r["channel"] for r in g)
    require(len(set(labels)) == len(labels) == 13 and
            [int(r["layer"]) for r in g] == [0,0,1,1,2,2,3,3,3,4,4,5,5] and
            all(6 + 4*int(r["layer"]) <= float(r["depth_m"]) < 10 + 4*int(r["layer"]) for r in g),
            "4 m port mapping")
    expected = set(product((d.isoformat() for d in cape.DAYS), CONTROLS))
    chosen = {}
    for r in cape.rows("sampling/electrical/dates.csv"):
        if r["model"] not in CONTROLS:
            continue
        key = r["date"], r["model"]
        require(key not in chosen, "duplicate decision")
        x = np.array([float(r[k]) for k in labels]).round(8)
        require(np.isfinite(x).all(), "invalid score")
        # Maximize the sum of two rounded scores, with no second float rounding.
        exact = [F(str(v)) for v in x]
        sums = [exact[i] + exact[j] for i, j in cape.PAIRS]
        best = max(sums)
        n_tied = sums.count(best)
        chosen[key] = tuple(F(int(y == best), n_tied) for y in sums)
    require(set(chosen) == expected and all(len(v) == 78 and sum(v) == 1 for v in chosen.values()),
            "incomplete electrical laws")
    seen = set()
    for r in cape.rows("sampling/water_score/actions.csv"):
        if r["model"] not in CONTROLS:
            continue
        k = r["decision"], r["model"]
        pairs = [tuple(labels.index(a) for a in p.split("+")) for p in r["ports"].split(";")]
        raw = cape.equiprobable(pairs)
        require(k not in seen and len(raw) == int(r["n_sets"]) and
                chosen[k] == tuple(raw.get(p, F(0)) for p in cape.PAIRS), "archived action mismatch")
        seen.add(k)
    require(seen == expected, "missing actions")
    require(sha256((root / "external_na/derived/water.csv").read_bytes()).hexdigest()
            == checks["water"], "water source mismatch")
    return labels, chosen


def run(root):
    sys.path.insert(0, str(root / "thresholds"))
    import cape, envelope
    require(cape.ROOT == root and envelope.HERE == root / "thresholds", "study imports")
    require(len(cape.PRIMARY) == 13 and not set(CONTROLS).intersection(cape.PRIMARY),
            "unexpected scope of protocol 16")
    labels, chosen = laws(root, cape)
    change = cape.water(labels)
    records = []
    for d in cape.DAYS:
        day = d + cape.DAY
        y = tuple(max(F(0), change(day, i)) for i in cape.PORTS)
        policy = {m: {p:q for p, q in zip(cape.PAIRS, chosen[d.isoformat(),m], strict=True) if q}
                  for m in CONTROLS}
        records.append(("MLS", day.isoformat(), F(1, 15), y, policy))
    s, cap, H, pairs, sites, groups, _ = envelope.tables(records)
    require(len(s) == 49 and s[0] == 0 and tuple(pairs) == cape.PAIRS and len(records) == 15
            and sites == ["MLS"], "Cape threshold panel")
    # Independent strict-exceedance counts and mean shortfalls, before any LP.
    fixed = [[F(sum(max(y[i], y[j]) > z for _,_,_,y,_ in records), 15)
              for z in s] for i,j in pairs]
    require(fixed == groups[0], "fixed-pair counts")
    ref = {r["model"]: F(r["regret"]) for r in cape.rows("sampling/water_score/summary.csv")
           if r["variant"] == "primary" and r["k"] == "2"}
    results, sets = [], []
    for m in CONTROLS:
        terms = [(wt*q, max(y[i],y[j]), max(y)) for _,_,wt,y,law in records
                 for (i,j),q in law[m].items()]
        h = [sum((q for q,a,_ in terms if a > z), F(0)) for z in s]
        loss = sum(q*(v-a) for q,a,v in terms)
        require(h == H[m] and loss == envelope.integral(cap,s)-envelope.integral(h,s)
                and abs(loss-ref[m]) < F(1,10**10), "response or shortfall mismatch")
        pure = {i for i, curve in enumerate(fixed) if all(a >= b for a,b in zip(curve,h,strict=True))}
        sets.append(pure)
        # game short-circuits on a pure witness; otherwise verifies both LP bounds exactly.
        cert, _ = envelope.game(h, groups)
        require(pure == {i for i, in cert["dominators"]}, "pure dominance mismatch")
        gamma = cert["D"]
        one = F(0)  # Including the full calendar forces zero whenever full Gamma is zero.
        if gamma > 0:
            import robust
            dates = [row[1] for row in records]
            gains, scale = robust.daily(records, s, pairs, m)
            proof = robust.solve(gains, scale, pairs, dates, s, m, "any", 1)
            checked = robust.verify_case(records, s, pairs, dates, proof)
            one = F(checked["exact_D"])
            require(0 <= one <= gamma and checked["calendars"] == 16, "one-omission bounds")
        results.append(dict(policy=m, dates=len(records), pairs=len(pairs), thresholds=len(s),
                            mean_shortfall_exact=loss, mean_shortfall_uS_cm=f"{float(loss):.6f}",
                            pure_dominators=len(pure), best_single_cutoff=cert["pure_threshold"],
                            Gamma=gamma, Gamma_up_to_one=one,
                            omission_check="exact_game" if gamma else "implied_by_full"))
    for row in results:
        row["common_pure_dominators"] = len(set.intersection(*sets))
    return results


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("study", type=Path, help="completed study/q1 directory (read-only)")
    p.add_argument("--check", type=Path, help="compare with an aggregate CSV before printing")
    a = p.parse_args()
    rows = run(a.study.resolve(strict=True))
    buf = StringIO()
    writer = csv.DictWriter(buf, fieldnames=tuple(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    if a.check:
        require(a.check.read_text(encoding="utf-8-sig") == buf.getvalue(), "summary differs")
    sys.stdout.write(buf.getvalue())


if __name__ == "__main__":
    main()
