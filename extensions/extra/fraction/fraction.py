"""Post hoc Cape Cod shortfall sensitivity; standard library, no refitting.

python -I -B fraction.py PATH/TO/study/q1 [--check summary.csv]
Reads a completed study tree. Only aggregate CSV is printed; no study files
are created or modified. Fractions are means of daily ratios, not ratios of
means. In the CSV, Z comparisons are shown on Z rows only. A reversal means
Z has smaller absolute loss whereas K misses the smaller fraction.
Water: K. Singha (2019), HydroShare, doi:10.4211/hs.d2481d34e4414494a24a0be0f14bd3a1,
CC BY-NC 4.0 (https://creativecommons.org/licenses/by-nc/4.0/). Derived analysis.
"""
from collections import defaultdict
from datetime import date, timedelta
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
from statistics import median
import argparse
import csv
import io
import json
import sys

DAY = timedelta(days=1)
DATES = tuple(date(2002, 7, 16) + DAY*i for i in (*range(11), 12, 14, 16, 18))
SUPPORTS = tuple(product(("4","2","1"), ("block","point")))
MODELS = ("K","Z","upper")
DIGITS = ("8","4")
PAIRS = tuple(combinations(range(13), 2))
EPS = Q(1, 10**10)  # For comparisons with previously generated floating summaries only.


def require(ok, message):
    if not ok:
        raise ValueError(message)


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f)


def winners(x):
    """All maximizers, equiprobable. Do not break ties by port number."""
    best = sum(sorted(x)[-2:])
    return frozenset((i,j) for i,j in PAIRS if x[i]+x[j] == best)


def actions(folder, labels, depths):
    audit = json.loads((folder/"checks.json").read_bytes())
    lock = json.loads((folder/"lock.json").read_bytes())
    for name, pin in (("lock.json", audit["lock"]),
                      *((n, lock["files"][n]) for n in ("features.csv","dates.csv")),
                      *audit["generated"].items()):
        require(sha256((folder/name).read_bytes()).hexdigest() == pin, "resolution lock: "+name)
    features = defaultdict(list)
    for r in rows(folder/"features.csv"):
        features[r["width"],r["readout"]].append((Q(r["depth_m"]),float(r["top"])))
    scores = {}
    for w,mode in SUPPORTS:
        pts = features[w,mode]
        require(tuple(t[0] for t in pts) == depths, "port order")
        for d in DATES:
            scores[w,mode,"upper",d] = tuple(t[1] for t in pts)
    for r in rows(folder/"dates.csv"):
        if r["model"] in ("K","Z"):
            key = r["width"],r["readout"],r["model"],date.fromisoformat(r["date"])
            require(key not in scores, "duplicate electrical score")
            scores[key] = tuple(float(r[l]) for l in labels)
    expected = {(w,mode,m,d) for (w,mode),m,d in product(SUPPORTS,MODELS,DATES)}
    require(set(scores) == expected, "score coverage")
    laws = {}
    for r in rows(folder/"actions.csv"):
        m, p = r["model"], r["precision"]
        if r["k"] != "2" or m not in MODELS or p not in DIGITS:
            continue
        key = r["width"],r["readout"],m,date.fromisoformat(r["date"])
        # Rebuild the rounded score order on the scaled integer grid.
        law = winners([round(a*10**int(p)) for a in scores[key]])
        archived = json.loads(r["sets"])
        require(law and len(archived) == len(law) and set(map(tuple,archived)) == law
                and (p,*key) not in laws, "pair-law mismatch")
        laws[(p,*key)] = law
    require(set(laws) == {(p,*k) for p,k in product(DIGITS,expected)}, "action coverage")
    return laws


def water(root, labels):
    samples = defaultdict(list)
    path = root/"external_na/derived/water.csv"
    check = json.loads((root/"sampling/water_score/checks.json").read_bytes())
    require(sha256(path.read_bytes()).hexdigest() == check["water"], "water source")
    for r in rows(path):
        d = date.fromisoformat(r["nominal_datetime"][:10])
        for i,label in enumerate(labels):
            if r[label].strip():
                samples[d,i].append(Q(r[label]))
    pre = [[v for j in range(11,16) for v in samples[date(2002,7,j),i]] for i in range(13)]
    require(all(len(x) == 5 for x in pre), "pre-release coverage")
    base = tuple(map(median,pre))
    def signed(d):
        return tuple(median(samples[d,i])-b for i,b in enumerate(base))
    # Persistence uses the full SIGNED profile at the decision date.
    persistence = {d:winners(signed(d)) for d in DATES}
    outcomes = {d:tuple(max(Q(0),x) for x in signed(d+DAY)) for d in DATES}
    require(all(max(y)>0 for y in outcomes.values()), "undefined fractional shortfall")
    return persistence, outcomes


def loss(y, law):
    return max(y) - sum(max(y[i],y[j]) for i,j in law)/len(law)


def crosscheck(root, labels, y, losses, persistence, previous):
    folder = root/"sampling/water_score"
    seen = set()
    for r in rows(folder/"actions.csv"):
        if r["model"] == "persistence":
            d = date.fromisoformat(r["decision"])
            pairs = [tuple(labels.index(a) for a in v.split("+")) for v in r["ports"].split(";")]
            require(d not in seen and set(pairs) == persistence[d] and
                    len(pairs) == len(persistence[d]) == int(r["n_sets"]), "persistence law")
            seen.add(d)
    require(seen == set(DATES), "persistence coverage")
    for name,col,subset in (("daily","decision",("K","persistence")),
                            ("frontier_daily","date",("K","Z"))):
        seen = set()
        for r in rows(folder/(name+".csv")):
            m = r["model"]
            if r["variant"] != "primary" or r["k"] != "2" or m not in subset:
                continue
            d = date.fromisoformat(r[col])
            expected = previous[d] if m == "persistence" else losses["8","4","block",m,d]
            require((d,m) not in seen and date.fromisoformat(r["target"]) == d+DAY and
                    Q(r["oracle"]) == max(y[d]) and abs(Q(r["regret"])-expected) < EPS and
                    abs(Q(r["utility"])+expected-max(y[d])) < EPS, "water score: "+name)
            seen.add((d,m))
        require(seen == set(product(DATES,subset)), "incomplete water scores")
    folder = root/"sampling/resolution"
    seen = set()
    for r in rows(folder/"daily.csv"):
        if r["k"] != "2" or r["precision"] != "8" or r["model"] not in MODELS:
            continue
        w,t,d = r["width"],r["readout"],date.fromisoformat(r["date"])
        key = "8",w,t,r["model"],d
        require(key not in seen and abs(losses[key]-Q(r["regret"])) < EPS and
                abs(losses["8",w,t,"upper",d]-Q(r["upper"])) < EPS, "resolution daily")
        seen.add(key)
    require(seen == {k for k in losses if k[0] == "8"}, "daily support coverage")


def mean(x):
    x = tuple(x)
    require(len(x) == len(DATES), "not 15 dates")
    return sum(x,Q(0))/len(x)


def summarize(root):
    g = list(rows(root/"sampling/electrical/geometry.csv"))
    labels = tuple(r["channel"] for r in g)
    depths = tuple(Q(r["depth_m"]) for r in g)
    require(len(set(labels)) == len(g) == 13 and depths == tuple(sorted(set(depths))) and
            depths[0] == Q("7.26") and depths[-1] == Q("29.23"), "eligible ports")
    folder = root/"sampling/resolution"
    laws = actions(folder,labels,depths)
    persistence, y = water(root,labels)
    losses = {k:loss(y[k[-1]],law) for k,law in laws.items()}
    previous = {d:loss(y[d],persistence[d]) for d in DATES}
    crosscheck(root,labels,y,losses,persistence,previous)
    ref = {(r["precision"],r["width"],r["readout"],r["model"]):r for r in rows(folder/"scores.csv")
           if r["k"] == "2" and r["precision"] in DIGITS and r["model"] in MODELS}
    require(len(ref) == 36, "summary support coverage")
    output = []
    def add(p,w,mode,m,series):
        a = mean(series.values())
        f = mean(series[d]/max(y[d]) for d in DATES)
        output.append(dict(precision=p,width_m=w,readout=mode,model=m,n_dates=len(DATES),
                           mean_shortfall_uS_cm=f"{float(a):.9f}",mean_fraction_missed=f"{float(f):.9f}",
                           K_Z_reversal="",same_pair_law="",different_law_both_zero="",
                           Z_wins="",Z_ties="",Z_losses=""))
        return a,f
    for p,(w,t) in product(DIGITS,SUPPORTS):
        require(len({laws[p,w,t,"upper",d] for d in DATES}) == 1, "changing fixed rule")
        metrics = {}
        for m in MODELS:
            metrics[m] = add(p,w,t,m,{d:losses[p,w,t,m,d] for d in DATES})
            require(abs(metrics[m][0]-Q(ref[p,w,t,m]["regret"])) < EPS,"mean mismatch")
            if m == "Z":
                zrow = output[-1]
        same = zero = 0
        diffs = []
        for d in DATES:
            z,u = (p,w,t,"Z",d),(p,w,t,"upper",d)
            equal = laws[z] == laws[u]
            same += equal
            zero += not equal and losses[z] == losses[u] == max(y[d])
            diffs.append(losses[u]-losses[z])
        counts = tuple(sum(((x>0)-(x<0)) == k for x in diffs) for k in (1,0,-1))
        require(counts == tuple(int(ref[p,w,t,"Z"][k]) for k in
                ("better_than_upper","tied_with_upper","worse_than_upper")), "Z versus upper")
        reversal = metrics["Z"][0]<metrics["K"][0] and metrics["K"][1]<metrics["Z"][1]
        zrow.update(K_Z_reversal=int(reversal),same_pair_law=same,different_law_both_zero=zero,
                    Z_wins=counts[0],Z_ties=counts[1],Z_losses=counts[2])
    add("NA","NA","water","persistence",previous)
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study",type=Path,help="read-only completed study/q1 directory")
    parser.add_argument("--check",type=Path,help="verify aggregate reference CSV")
    args = parser.parse_args()
    result = summarize(args.study.resolve(strict=True))
    buf = io.StringIO()
    writer = csv.DictWriter(buf,fieldnames=tuple(result[0]),lineterminator="\n")
    writer.writeheader()
    writer.writerows(result)
    if args.check:
        require(args.check.read_text(encoding="utf-8-sig") == buf.getvalue(), "summary differs")
    sys.stdout.write(buf.getvalue())


if __name__ == "__main__":
    main()
