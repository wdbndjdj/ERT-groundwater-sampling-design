"""Re-evaluate the frozen within-well decision. Writes aggregate results only."""
from __future__ import annotations
import argparse
from collections import Counter
import csv
import hashlib
import json
import os
from pathlib import Path
import sys

for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"
sys.dont_write_bytecode = True
import numpy as np
from electric import DEPTH, LOCK, check, digest, initialize, read

HERE = Path(__file__).resolve().parent
PAIRS = ("upper", "extremes", "lower")
DECISIONS = np.arange(3,32)


def water(tank, names):
    clock = {}
    ec = np.full((33,44,3), np.nan)
    seen = set()
    for r in read(tank / "derived/fec.csv"):
        if r["kind"] != "well":
            continue
        i = int(r["round"])
        t = float(r["t_h"])*3600
        clock.setdefault(i, round(t))
        check(abs(clock[i]-t)<1e-5, "inconsistent round clock")
        k = (i, names.index(r["well"]), DEPTH.index(float(r["depth_m"])))
        check(k not in seen, "duplicate handheld key")
        seen.add(k)
        if r["ec_us_cm"] and 300 <= float(r["ec_us_cm"]) <= 2000:
            ec[k] = float(r["ec_us_cm"])
    check(len(seen)==44*32*3 and clock[2]==0 and np.isfinite(ec[2]).all(), "time-zero panel")
    sec = np.array([0]+[clock[i] for i in range(1,33)])
    check(np.min(np.diff(sec[1:]))>0, "round order")
    return sec, ec


def choice(score):
    # A pair is optimal iff the omitted port has the minimum rounded score.
    s = np.round(score, 8)
    check(np.isfinite(s).all(), "missing rank")
    keep = (s == s.min(axis=-1, keepdims=True))[...,::-1]
    return keep / keep.sum(axis=-1, keepdims=True)


def reward(delta):
    rise = np.maximum(delta, 0)
    capture = np.maximum(rise[..., [0,0,1]], rise[..., [1,2,2]])
    return rise.max(axis=-1, keepdims=True)-capture


def check_math():
    # Independent enumeration, including cut-off and all-way ties.
    from itertools import product, combinations
    for v in product((-1.,0.,1.),repeat=3):
        sums = np.array([sum(v[j] for j in p) for p in combinations(range(3),2)])
        win = sums == sums.max()
        check(np.allclose(choice(np.array(v)),win/win.sum()), "tie identity")
        for y in ((-3.,-1.,-4.),(2.,-1.,6.),(4.,2.,1.),(1.,8.,4.)):
            brute = np.array([max(0.,*y)-max(0., y[i], y[j]) for i,j in combinations(range(3),2)])
            check(np.array_equal(reward(np.array(y)),brute), "payoff identity")


def report(scope, valid, bins, codes, delta, scores, water_rule=True, weighting="transition",
           phase="all"):
    t, w = np.nonzero(valid)
    check(len(t)>0, "empty panel")
    b = bins[t]
    per_well = np.unique(w)
    first = {j:np.flatnonzero(w==j)[0] for j in per_well}
    start = np.array([first[j] for j in w])
    previous = np.arange(len(t))
    for j in per_well:
        ix = np.flatnonzero(w==j)
        previous[ix[1:]] = ix[:-1]
    pairloss = reward(delta[codes[t]+1,w])
    check(np.isfinite(pairloss).all(), "missing target EC")
    mixed = np.broadcast_to([1/3]*3, pairloss.shape)
    rules = {name:choice(x[t,w]) for name,x in scores.items()}
    for name in list(scores):
        rules["repeat_"+name] = rules[name][start]
    for i,name in enumerate(PAIRS):
        rules[name] = np.broadcast_to(np.eye(3)[i], pairloss.shape)
    rules["uniform"] = mixed
    if water_rule:
        rules["current_water"] = choice(delta[codes[t],w])
    use = np.ones(len(t),bool)
    if phase=="injection":
        use = b<=6
    if phase=="washout":
        use = b>6
    if weighting=="first_per_bin":
        first_by_bin = {x:t[b==x].min() for x in np.unique(b)}
        use &= np.array([i==first_by_bin[x] for i,x in zip(t,b,strict=True)])
    weights = np.zeros(len(t))
    if weighting=="well":
        for j in np.unique(w[use]):
            ix = use & (w==j)
            weights[ix] = 1/ix.sum()
    else:
        for i in np.unique(t[use]):
            ix = use & (t==i)
            weights[ix] = 1/ix.sum()
        if weighting=="bin":
            for x in np.unique(b[use]):
                ix = use & (b==x)
                weights[ix] /= weights[ix].sum()
    weights /= weights.sum()
    check(np.isfinite(weights).all() and abs(weights.sum()-1)<1e-12, "weights")
    best = int(np.argmin(weights @ pairloss))
    rules["fixed_pooled"] = np.broadcast_to(np.eye(3)[best], pairloss.shape)
    separately = np.empty_like(pairloss)
    for j in per_well:
        ix = w==j
        separately[ix] = np.eye(3)[np.argmin(weights[ix] @ pairloss[ix])]
    rules["fixed_per_well"] = separately
    summary = []
    count = lambda y: int(np.sum(use & y))
    differ = lambda x,y: np.max(np.abs(x-y),axis=1)>1.e-12
    upper = pairloss[:,0]
    for name, p in rules.items():
        check(np.allclose(p.sum(1),1) and np.all(p>=0), "pair probability")
        loss = (p*pairloss).sum(1)
        first_loss = (p[start]*pairloss).sum(1)
        prev_loss = (p[previous]*pairloss).sum(1)
        check(np.allclose(loss, np.max(np.maximum(delta[codes[t]+1,w],0),axis=-1) -
              ((np.max(np.maximum(delta[codes[t]+1,w],0),axis=-1)[:,None]-pairloss)*p).sum(1)),
              "expected reward")
        summary.append(dict(panel=scope,weighting=weighting,phase=phase,rule=name,
            transitions=len(np.unique(t[use])),electrical_bins=len(np.unique(b[use])),
            wells=len(np.unique(w[use])),well_transitions=int(use.sum()),
            shortfall=float(weights @ loss),gain_over_upper=float(weights @ (upper-loss)),
            different_from_upper=count(differ(p,rules["upper"])),
            better_than_upper=count(loss<upper-1e-9),worse_than_upper=count(loss>upper+1e-9),
            changed_from_first=count(differ(p,p[start])),
            payoff_changed_from_first=count(abs(loss-first_loss)>1e-9),
            changed_from_previous=count(differ(p,p[previous])),
            payoff_changed_from_previous=count(abs(loss-prev_loss)>1e-9),
            upper_only=count(p[:,0]==1),extremes_only=count(p[:,1]==1),lower_only=count(p[:,2]==1),
            mixed=count(p.max(1)<1),unique_distributions=len(np.unique(p[use],axis=0)),
            pooled_best=PAIRS[best] if name=="fixed_pooled" else ""))
    check(abs(summary[-2]["shortfall"]-min(r["shortfall"] for r in summary if r["rule"] in PAIRS))<1e-9
          and summary[-1]["shortfall"]<=summary[-2]["shortfall"]+1e-9, "hindsight bound")
    return summary


def compare(rows,reference):
    old = read(reference/"summary.csv")
    check(len(old)==len(rows),"reference row count")
    gap = 0.
    for x,y in zip(old,rows,strict=True):
        check(list(x)==list(y),"reference columns")
        for k in x:
            if k in ("shortfall","gain_over_upper"):
                gap = max(gap,abs(float(x[k])-float(y[k])))
            else:
                check(x[k]==str(y[k]),"reference mismatch: "+str((x["panel"],x["rule"],k)))
    check(gap<1e-7, "aggregate difference")
    print("Verified",len(rows),"rows; maximum absolute difference",gap)


def main(tank,out,reference):
    protocol = HERE.parents[1]/"protocols/14_tank_decisions.md"
    check(digest(protocol)==LOCK,"protocol SHA-256")
    check(not out.exists() and not out.is_relative_to(tank),"use a fresh output outside the tank directory")
    check_math()
    names, cutoff, last, archived, refit, gz = initialize(tank)
    time, ec = water(tank,names)
    codes = DECISIONS
    bins = np.array([max([0]+[b for b,end in cutoff.items() if end<=time[i]]) for i in codes])
    ready = bins>=2
    complete = np.isfinite(ec).all(axis=2)
    both = complete[codes] & complete[codes+1]
    def panel(n, condition):
        v = np.zeros(both.shape,bool)
        v[:,:n] = (ready & condition[:,:n].all(1))[:,None]
        return v
    primary = panel(6,both)
    p = primary.any(1)
    check(np.array_equal(codes[p],np.r_[6:24,26:32]) and len(set(bins[p]))==14,
          "matched panel or bin count")
    check(all(last[b] <= time[i] < time[i+1] and b*43200 <= time[i]
              for i,b in zip(codes[ready],bins[ready],strict=True)), "clock")
    # Pass bin IDs only. Neither water values nor EC ranks reach the refit.
    current, diagnostics = refit(bins[p])
    check(len(diagnostics["refit_bins"])==12 and diagnostics["reused_bins"]==[2,3],"refit coverage")
    def arrays(d):
        return {name:np.stack([d[b][k] if b in d else np.full((44,3),np.nan) for b in bins])
                for k,name in enumerate(("K","F"))}
    scores = arrays(archived)
    contemporaneous = arrays(current)
    ranks = np.stack([choice(d[m][p,:6]) for d in [scores,contemporaneous] for m in ["K","F"]])
    # Seal rounded pair distributions before any target increments are formed.
    seal = hashlib.sha256(np.rint(6*ranks).astype("u1").tobytes()).hexdigest()
    delta = ec - ec[2]
    losses = reward(delta[codes[p]+1,:6])
    diagnostics["change_from_primary"] = {}
    for j,name in enumerate(("K","F")):
        shift = ranks[j+2]-ranks[j]
        changed = np.max(abs(shift),axis=-1) > 1e-12
        change_in_loss = np.sum(shift * losses,axis=-1)
        diagnostics["change_from_primary"][name] = dict(
            well_transitions=int(changed.size),distributions=int(changed.sum()),
            expected_payoffs=int((abs(change_in_loss)>1e-9).sum()))
    rows = []
    def add(label,mask,fields=scores,**kw):
        rows.extend(report(label,mask,bins,codes,delta,fields,**kw))
    for label,fields in [("primary",scores),("baseline_and_bin",contemporaneous)]:
        for weighting in ("transition","bin","first_per_bin"):
            add(label,primary,fields,weighting=weighting)
        for phase in ("injection","washout"):
            add(label,primary,fields,phase=phase)
    add("target_complete",panel(6,complete[codes+1]),water_rule=False)
    own = both & ready[:,None]
    six = own.copy()
    six[:,6:] = False
    for label,mask in (("six_available",six),("all_available",own)):
        for weighting in ("transition","well"):
            add(label,mask,weighting=weighting)
    add("all_complete",panel(44,both))
    add("all_target_complete",panel(44,complete[codes+1]),water_rule=False)
    lead = (time[codes[p]+1]-time[codes[p]])/3600
    last_lead = np.array([(time[i+1]-last[b])/3600 for i,b in zip(codes[p],bins[p],strict=True)])
    diag = dict(protocol_sha256=LOCK, decision_sha256=seal,
        transitions=int(p.sum()), well_transitions=int(primary.sum()), unique_bins=len(set(bins[p])),
        transitions_per_bin_histogram=dict(sorted(Counter(Counter(bins[p].tolist()).values()).items())),
        round_lead_hours=[float(lead.min()),float(lead.max())],
        last_electrical_reading_to_target_hours=[float(last_lead.min()),float(last_lead.max())],
        depth_weights=gz[1:].tolist(), signed_surface_keys=152,
        prefix_matches_archive_bins_2_through_25=True, surface_refit=diagnostics,
        checks="No embedded measurements, no future-bin response, no bridged rounds. Retrospective mask.")
    if reference is not None:
        compare(rows,reference)
    encoded = json.dumps(diag,indent=2,allow_nan=False)+"\n"
    out.mkdir(parents=True)
    with (out/"summary.csv").open("w",encoding="utf8",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    (out/"audit.json").write_text(encoded,encoding="utf8")
    compare(rows,out)
    print(json.dumps(diag,indent=2))
    print("PASS; aggregate outputs:",out)


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tank",type=Path,required=True,help="complete private q1/external_lab/tank")
    ap.add_argument("--out",type=Path,required=True,help="new aggregate directory")
    ap.add_argument("--reference",type=Path,help="directory of reference summary.csv")
    args=ap.parse_args()
    main(args.tank.resolve(),args.out.resolve(),args.reference.resolve() if args.reference else None)

