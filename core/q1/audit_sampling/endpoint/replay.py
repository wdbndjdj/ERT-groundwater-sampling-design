"""Retrospective three-utility replay from the 07/09 archived distributions.

Use python -I -B -S replay.py --q1 Q1_PATH --out NEW_DIRECTORY
No model fitting, candidate selection, imports from production code, or network.
daily.csv, a local audit intermediate, is not a public data product.
"""
import argparse
import csv
import hashlib
import json
from collections import Counter, defaultdict
from datetime import date, datetime, timedelta
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from statistics import median

BASE = Path(__file__).resolve().parent
ONE = timedelta(days=1)
J = tuple(range(13))
PAIRS = tuple(combinations(J, 2))
EP = ("max", "mean", "min")
E7 = ("B", "K", "F", "smooth", "background", "informed", "matched")
E9 = ("B", "K", "Z", "ZK")
C7 = ("shallow", "centre", "persistence", "up", "down")
MODELS = ("K", "Z", "ZK", "upper", "persistence", "uniform", "centre", "shallow",
          "B", "F", "smooth", "background", "informed", "matched", "up", "down")
PROTOCOL = "fd3842570812f1e411843a8b400e40f117981ee72ab8f479dae953f8517f9b35"
PINS = {
    "sampling/electrical/lock.json": "0721d1f71b69218e301a73a96e169d6b42a7be3c835a77c36c4ce26b8ce9259f",
    "sampling/depth/lock.json": "fbd636439ec96fc5ac755272318d292ae62c0cfa79930716aea83274b3a100bc",
    "sampling/water_score/actions.csv": "12d0704984de7381d071e1cd0ba5c0137ec6c00738993222d028982443702306",
    "sampling/water_score/daily.csv": "a897aed882f5e794d00cc4ceefde4b82d755c803ec1d4b091076fa1562b29b48",
    "sampling/water_score/frontier_daily.csv": "5022dfc322b6f408513b853755d3f4674e1c3643be9d5334dc21cbdc725570fb",
    "external_na/derived/water.csv": "ef0b4095a509928d4e4a7a8515b5976e3bb737aa2d53690dfd3666c9fc87d266",
}


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    with path.open("r", encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def save(path, table):
    with path.open("x", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(table[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(table)
    require(read(path) == [{k: str(v) for k, v in row.items()} for row in table],
            "CSV readback: " + path.name)


def dump(path, obj):
    with path.open("x", encoding="utf-8", newline="") as f:
        f.write(json.dumps(obj, indent=2, sort_keys=True) + "\n")
    require(json.loads(path.read_text(encoding="utf-8")) == obj, "JSON readback")


def pin(q):
    require(sha(BASE/"PROTOCOL.md") == PROTOCOL ==
            (BASE/"PROTOCOL.sha256").read_text().split()[0], "Record hash")
    pins = dict(PINS)
    for stage, names in (("electrical", ("geometry.csv", "dates.csv")),
                         ("depth", ("features.csv", "dates.csv", "actions.csv"))):
        key = "sampling/" + stage + "/lock.json"
        require(sha(q/key) == pins[key], key)
        lock = json.loads((q/key).read_text(encoding="utf-8"))
        for name in names:
            pins["sampling/" + stage + "/" + name] = lock["files"][name]
    for k, digest in pins.items():
        require(sha(q/k) == digest, "Input does not match record: " + k)
    return pins


def canonical(pairs, n):
    law = tuple(sorted(tuple(sorted(pair)) for pair in pairs))
    require(len(set(law)) == len(law) == n > 0 and set(law) <= set(PAIRS), "Invalid action")
    return law


def top(scores):
    # A pair is a legal tie completion iff it attains the two largest scores'
    # sum. Scores here are integer multiples of 1e-8; no tie is broken.
    s = [round(float(x)*10**8) for x in scores]
    require(len(s) == 13, "Rank vector")
    cutoff = sum(sorted(s)[-2:])
    return tuple((a, b) for a, b in PAIRS if s[a]+s[b] == cutoff)


def digest(days, actions):
    obj = [[str(d), m, actions[d,m]] for d in days for m in MODELS]
    return hashlib.sha256(json.dumps(obj, separators=(",", ":")).encode()).hexdigest()


def freeze(q):
    """Construct actions without loading the water values or outcome tables."""
    loc = q/"sampling"
    geo = read(loc/"electrical/geometry.csv")
    features = read(loc/"depth/features.csv")
    ports = [r["channel"] for r in geo]
    z = [F(r["depth_m"]) for r in geo]
    require(len(set(ports)) == len(ports) == 13 and z == sorted(set(z)), "Geometry")
    require(ports == [r["port"] for r in features] and z == [F(r["depth_m"]) for r in features],
            "Feature indexing")
    v = [F(r["vertical"]) for r in geo]
    require(v == [F(r["unsplit"]) for r in features], "Vertical features differ")
    static = {"shallow": top(-x for x in z), "centre": top(-abs(x-F("14.60")) for x in z),
              "up": top(v), "down": top(-x for x in v),
              "upper": top(r["z1"] for r in features), "uniform": PAIRS}
    expected = [date(2002,7,16)+timedelta(days=t) for t in (*range(11),12,14,16,18)]
    actions = {}
    for stage, models in (("electrical", E7), ("depth", E9)):
        seen = set()
        for r in read(loc/stage/"dates.csv"):
            d, m = date.fromisoformat(r["date"]), r["model"]
            require((d,m) not in seen and d == expected[0]+timedelta(days=int(r["day"])),
                    "Duplicated or mistimed profile")
            seen.add((d,m))
            s = top(r[p] for p in ports)
            if (d,m) in actions:
                require(m in ("B","K") and s == actions[d,m], "B/K cross-stage action")
            actions[d,m] = s
        require(seen == {(d,m) for d in expected for m in models}, "Profile coverage")
    for d in expected:
        for m, law in static.items():
            actions[d,m] = law
    for stage, key, filename, models in (("07", "decision", "water_score/actions.csv", E7+C7),
                                          ("09", "date", "depth/actions.csv", E9)):
        seen = set()
        for r in read(loc/filename):
            if stage == "09" and r["k"] != "2":
                continue
            d, m = date.fromisoformat(r[key]), r["model"]
            require((d,m) not in seen, "Duplicated archived action")
            seen.add((d,m))
            pairs = ([[ports.index(p) for p in pair.split("+")] for pair in r["ports"].split(";")]
                     if stage == "07" else json.loads(r["sets"]))
            stored = canonical(pairs, int(r["n_sets"]))
            if m != "persistence":
                require(stored == actions[d,m], "Archived order mismatch: " + m + " " + str(d))
            actions[d,m] = stored
        require(seen == {(d,m) for d in expected for m in models}, "Archive coverage")
    require(set(actions) == {(d,m) for d in expected for m in MODELS}, "Action matrix")
    return expected, ports, z, actions


def observe(q, days, ports, actions):
    rows = defaultdict(list)
    for r in read(q/"external_na/derived/water.csv"):
        d = datetime.fromisoformat(r["nominal_datetime"]).date()
        rows[d].append(r)
    pre = [r for day, obs in rows.items() if date(2002,7,11) <= day <= date(2002,7,15) for r in obs]
    def med(group, p):
        obs = [F(r[p]) for r in group if r[p].strip()]
        require(obs, "No finite value for port-day")
        return median(obs)
    calibration = [med(pre,p) for p in ports]
    def changes(d):
        return tuple(med(rows[d],p)-b for p,b in zip(ports,calibration,strict=True))
    for d in days:
        require(top(changes(d)) == actions[d,"persistence"], "Not day-d signed persistence")
    return {d: tuple(max(F(0),x) for x in changes(d+ONE)) for d in days}


def avg(xs):
    values = list(xs)
    return sum(values, F(0))/len(values)


def ident(triplet):
    require(triplet[0]+triplet[2] == 2*triplet[1], "Order-statistic identity")


def evaluate(days, actions, responses):
    utilities, optimum, result = {}, {}, {}
    for d in days:
        x = responses[d]
        for a,b in PAIRS:
            u = (max(x[a],x[b]), (x[a]+x[b])/2, min(x[a],x[b]))
            ident(u)
            utilities[d,(a,b)] = u
        o = tuple(max(utilities[d,p][j] for p in PAIRS) for j in range(3))
        a,b = sorted(x, reverse=True)[:2]
        require(o == (a,(a+b)/2,b), "Oracle construction")
        ident(o)
        optimum[d] = o
        for m in MODELS:
            law = actions[d,m]
            means = tuple(avg(utilities[d,p][j] for p in law) for j in range(3))
            loss = tuple(o[j]-means[j] for j in range(3))
            matches = tuple(avg(utilities[d,p][j] == o[j] for p in law) for j in range(3))
            ident(means)
            ident(loss)
            require(min(loss) >= 0 and means[0] >= means[1] >= means[2] >= 0, "Utility range")
            if m == "uniform":
                require(means[1] == avg(x), "Uniform design mean")
            result[d,m] = (means, loss, matches)
    return utilities, optimum, result


def crosscheck(q, days, actions, optimum, result):
    counts = {}
    errors = []
    for file, key, models in (("daily.csv", "decision", E7+C7+("uniform",)),
                               ("frontier_daily.csv", "date", E9)):
        seen = set()
        for r in read(q/"sampling/water_score"/file):
            if r["variant"] != "primary" or r["model"] not in models:
                continue
            d, m = date.fromisoformat(r[key]), r["model"]
            require((d,m) not in seen and r["k"] == "2" and r["target"] == str(d+ONE), "Pairing")
            seen.add((d,m))
            if "n_sets" in r:
                require(int(r["n_sets"]) == len(actions[d,m]), "Primary support size")
            obs = [optimum[d][0]]+[v[0] for v in result[d,m]]
            errors.extend(abs(float(u)-float(r[k])) for u,k in
                          zip(obs, ("oracle","utility","regret","equal_best"),strict=True))
        require(seen == {(d,m) for d in days for m in models}, "Primary coverage")
        counts[file] = len(seen)
    require(max(errors) < 1e-9, "Primary replay")
    return {"rows": counts, "n_cells": len(errors), "max_abs_error": max(errors)}


def fmt(x):
    return format(float(x), ".12g")


def report(out, days, z, actions, utilities, optimum, result):
    summary, eq, daily = [], [], []
    def label(pair):
        return "+".join(format(float(z[i]),".2f") for i in pair)
    for m in MODELS:
        rows = [result[d,m] for d in days]
        laws = [actions[d,m] for d in days]
        n = len(set(laws))
        kind = ("changing" if n > 1 else "fixed_pair" if len(laws[0]) == 1 else "fixed_lottery")
        fixed = dict(model=m, policy_type=kind, distributions=n,
                     min_support=min(map(len,laws)), max_support=max(map(len,laws)),
                     days_upper_action=sum(actions[d,m] == actions[d,"upper"] for d in days),
                     same_policy=";".join(mm for mm in MODELS if mm != m and
                                          all(actions[d,m] == actions[d,mm] for d in days)))
        scores = dict(model=m, n_days=len(days))
        all_eq = set(PAIRS)
        for j, e in enumerate(EP):
            scores[e+"_utility"] = fmt(avg(r[0][j] for r in rows))
            scores[e+"_regret"] = fmt(avg(r[1][j] for r in rows))
            scores[e+"_hit"] = fmt(avg(r[2][j] for r in rows))
            eqs = {p for p in PAIRS if all(utilities[d,p][j] == result[d,m][0][j] for d in days)}
            fixed[e+"_n_fixed_series"] = len(eqs)
            fixed[e+"_fixed_m"] = ";".join(map(label,sorted(eqs)))
            all_eq &= eqs
            delta = [result[d,m][0][j]-result[d,"upper"][0][j] for d in days]
            fixed[e+"_vs_upper_win"] = sum(v > 0 for v in delta)
            fixed[e+"_vs_upper_tie"] = sum(v == 0 for v in delta)
            fixed[e+"_vs_upper_loss"] = sum(v < 0 for v in delta)
        fixed["all_n_fixed_series"] = len(all_eq)
        fixed["all_fixed_m"] = ";".join(map(label,sorted(all_eq)))
        summary.append(scores)
        eq.append(fixed)
        for d in days:
            item = dict(decision=d,target=d+ONE,model=m,n_pairs=len(actions[d,m]),
                        same_upper_action=int(actions[d,m] == actions[d,"upper"]))
            for j,e in enumerate(EP):
                item[e+"_oracle"] = str(optimum[d][j])
                for name,v in zip(("utility","regret","hit"),result[d,m],strict=True):
                    item[e+"_"+name] = str(v[j])
            daily.append(item)
    save(out/"summary.csv",summary)
    save(out/"fixed_equivalence.csv",eq)
    save(out/"daily.csv",daily)
    return {e: {"mean_oracle": fmt(avg(optimum[d][j] for d in days)),
                "exact_mean": str(avg(optimum[d][j] for d in days)),
                "positive_targets": sum(optimum[d][j] > 0 for d in days)}
            for j,e in enumerate(EP)}


def run(q, out):
    pins = pin(q)
    days, ports, z, actions = freeze(q)
    out.mkdir(parents=True,exist_ok=False)
    seal = dict(protocol=PROTOCOL, actions_sha256=digest(days,actions), days=len(days),
                policies=len(MODELS), date_policy_pairs=len(actions), input_sha256=pins)
    dump(out/"action_seal.json",seal)
    responses = observe(q,days,ports,actions)
    utilities, optimum, result = evaluate(days,actions,responses)
    primary = crosscheck(q,days,actions,optimum,result)
    oracles = report(out,days,z,actions,utilities,optimum,result)
    require(digest(days,actions) == seal["actions_sha256"] and pin(q) == pins, "Input drift")
    record = dict(primary=primary, oracles=oracles, n_distinct_pairs=len(PAIRS),
                  n_date_pairs=len(utilities), n_policy_dates=len(result), all_targets_lag_days=1,
                  n_dates_per_model=len(days), gaps={str(k):v for k,v in
                    Counter((b-a).days for a,b in zip(days,days[1:])).items()},
                  actions_sha256=seal["actions_sha256"], all_identity_checks="exact",
                  all_uniform_means_equal_profile_means=True, legal_archived_actions=True,
                  signed_persistence_matches=True, cross_stage_B_K_matches=len(days)*2,
                  sha256={f.name:sha(f) for f in sorted(out.iterdir())})
    dump(out/"checks.json",record)
    print(json.dumps(record,sort_keys=True))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--q1",type=Path,default=BASE.parents[1])
    parser.add_argument("--out",type=Path,required=True)
    arg = parser.parse_args()
    run(arg.q1.resolve(),arg.out.resolve())
