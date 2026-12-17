#!/usr/bin/env python3
"""Outcome-blind geometry splits and clock audit for USDA 28849928 v1.

Run from any directory: python split_audit.py [--check].
Input values allowed: electrode IDs, survey date/time, real coordinates. No V/I,
resistivity, reciprocal mismatch, trajectory or inversion result enters a split.
Reads full raw bytes ONLY for file identity hashes; no fitting on outcomes.
"""
import argparse
import csv
import hashlib
import io
import json
from collections import Counter, defaultdict
from datetime import datetime
from pathlib import Path
from statistics import mean
from functools import lru_cache

import numpy as np

ROOT = Path(__file__).resolve().parent
RAW = ROOT / "data" / "raw"
OUT = ROOT / "split_audit"
FOLDS = tuple(range(1, 6))
SALT = b"ert-stage2-v1:four-electrode-set:"
COORDS = "ERI Electrode position.csv"


def require(cond, reason):
    if not cond:
        raise ValueError(reason)


def sha(b):
    return hashlib.sha256(b).hexdigest()


def dip(d):
    return f"{d[0]}-{d[1]}"


def key(e):
    return "|".join(map(dip, e))


def quad(e):
    return tuple(sorted(e[0] + e[1]))


@lru_cache(maxsize=None)
def stamp(s):
    return datetime.strptime(s, "%m/%d/%Y %H:%M")


def read_survey(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        records = (r for r in csv.reader(f) if r and any(x.strip() for x in r))
        head = [x.strip() for x in next(records)]
        cols = [head.index(f"Spa.{i}") for i in range(1, 5)]
        date_col = head.index("Date") if "Date" in head else None
        order, stamps, inferred = [], [], []
        for j, r in enumerate(records, 1):
            x = tuple(int(r[i]) for i in cols)
            require(len(set(x)) == 4 and min(x) >= 1 and max(x) <= 96,
                    f"{path.name}: invalid electrodes row {j}")
            order.append(x)
            if date_col is not None:
                s = r[date_col].strip()
                if " " not in s:
                    inferred.append(j)
                    s += " 00:00"
                stamps.append(stamp(s))
    epoch = path.stem
    require(epoch != "t15" or not stamps, "unexpected t15 clock")
    require(epoch == "t15" or (stamps and stamps == sorted(stamps)), "bad/missing clock")
    if inferred:
        require(epoch == "t05" and len(inferred) == 3, "unrecognised date-only values")
        first, last = min(inferred) - 1, max(inferred) - 1
        require(first > 0 and last+1 < len(stamps)
                and stamps[first-1] < stamps[first] == stamps[last] <= stamps[last+1]
                and (stamps[last+1]-stamps[first-1]).total_seconds() <= 120,
                "midnight not bracketed: do not infer time")
    return order, stamps, inferred


def index_order(order):
    bykey = defaultdict(lambda: {"F": [], "R": []})
    rows = []
    for row_id, (a, b, m, n) in enumerate(order, 1):
        p, q = tuple(sorted((a,b))), tuple(sorted((m,n)))
        e = tuple(sorted((p,q)))
        direction = "F" if p < q else "R"
        bykey[e][direction].append(row_id)
        rows.append((e, direction, (1 if a < b else -1)*(1 if m < n else -1)))
    return bykey, rows


def components(edges):
    adj = defaultdict(set)
    for a,b in edges:
        adj[a].add(b)
        adj[b].add(a)
    comp = {}
    for root in sorted(adj):
        if root in comp:
            continue
        stack = [root]
        while stack:
            v = stack.pop()
            if v in comp:
                continue
            comp[v] = root
            stack.extend(adj[v] - comp.keys())
    return comp


def make_splits(bykey, xy):
    # Strict: connect even the 84 one-sided keys; do not let them bridge folds.
    comp = components(bykey)
    edges_by_comp = defaultdict(list)
    edges_by_quad = defaultdict(list)
    paired = {e for e, z in bykey.items() if z["F"] and z["R"]}
    for e in sorted(bykey):
        a,b = e
        require(comp[a] == comp[b], "component edge cut")
        edges_by_comp[comp[a]].append(e)
        edges_by_quad[quad(e)].append(e)
    loads = {root: sum(e in paired for e in es) for root, es in edges_by_comp.items()}
    assignment, size = {}, {f: 0 for f in FOLDS}
    for root in sorted(loads, key=lambda x: (-loads[x], x)):
        fold = min(FOLDS, key=lambda f: (size[f], f))
        assignment[root] = fold
        size[fold] += loads[root]
    strict = {e: assignment[comp[e[0]]] for e in bykey}
    # Spatial: first coordinate PC of electrode locations. Deterministic positive
    # east orientation. Keep alternate connections of an electrode set together.
    X = xy - xy.mean(axis=0)
    values, vectors = np.linalg.eigh(X.T @ X)
    require(values[1] > values[0] and abs(vectors[0,1]) > 1e-10, "ambiguous PC1")
    axis = vectors[:,1] * np.sign(vectors[0,1])
    coords = {q: round(float(np.mean(X[np.array(q)-1] @ axis)), 8) for q in edges_by_quad}
    def bands(qs):
        # Equal-frequency bands over distinct 4-electrode sets, not response rows.
        return {e: 1+(5*i)//len(qs) for i,q in enumerate(qs) for e in edges_by_quad[q]}
    spatial = bands(sorted(edges_by_quad, key=lambda q: (coords[q], q)))
    hashed = bands(sorted(edges_by_quad, key=lambda q: (
        sha(SALT + "-".join(map(str, q)).encode("ascii")), q)))
    splits = {"strict_fold": strict, "spatial_fold": spatial, "group_fold": hashed}
    return splits, comp, paired, axis, coords


def summarize(splits, bykey, paired):
    def nodes(es):
        return {x for e in es for x in e}
    def elecs(es):
        return {x for e in es for x in quad(e)}
    for name, split in splits.items():
        require(set(split) == set(bykey) and set(split.values()) == set(FOLDS), "fold coverage")
        for f in FOLDS:
            test = {e for e in bykey if split[e] == f}
            train = set(bykey) - test
            test_d, train_d = nodes(test), nodes(train)
            common = test_d & train_d
            common_q = {quad(e) for e in train} & {quad(e) for e in test}
            require(not common_q and not (train & test), "configuration leakage")
            if name == "strict_fold":
                require(not common, "dipole leakage in strict split")
            z = test & paired
            yield dict(scheme=name,fold=f,train_pairs=len(train & paired),test_pairs=len(z),
                       test_simple=sum(len(bykey[e]["F"])==len(bykey[e]["R"])==1 for e in z),
                       simple_R_before_F=sum(len(bykey[e]["F"])==len(bykey[e]["R"])==1
                                             and bykey[e]["R"][0]<bykey[e]["F"][0] for e in z),
                       test_multiple=sum(len(bykey[e]["F"])+len(bykey[e]["R"])>2 for e in z),
                       test_unpaired=len(test-paired),test_keys=len(test),train_keys=len(train),
                       test_rows_per_epoch=sum(len(v) for e in test for v in bykey[e].values()),
                       shared_pair_keys=len(train & test),shared_electrode_sets=len(common_q),
                       shared_dipoles=len(common),shared_individual_electrodes=len(elecs(test)&elecs(train)),
                       paired_test_both_dipoles_in_train=sum(a in train_d and b in train_d for a,b in z),
                       paired_test_any_dipole_in_train=sum(a in train_d or b in train_d for a,b in z),
                       purge_keys=0)


def test_guards(splits,bykey,paired):
    # In-memory adversarial controls. Never alter the released manifest.
    groups,rows=index_order([(1,2,3,4),(3,4,1,2),(2,1,4,3),(3,4,2,1),(1,2,4,3)])
    require(len(groups)==1 and [d for _,d,_ in rows]==["F","R","F","R","F"]
            and [s for _,_,s in rows]==[1,1,1,-1,-1],"canonicalisation self-test")
    require(abs(sum(1/(2*len(groups[e][d])) for e,d,_ in rows)-1)<1e-10,
            "directional mass self-test")
    held=splits["strict_fold"].copy()
    e=((1,2),(3,4))
    held[e]=held[e]%5+1
    try:
        list(summarize({"strict_fold":held},bykey,paired))
    except ValueError as exc:
        require(str(exc)=="dipole leakage in strict split","unexpected split error")
    else:
        raise ValueError("deliberately leaking split accepted")


def data_tables():
    epochs, clock, paths = [], {}, []
    for i in range(1,16):
        t = f"t{i:02d}"
        path = RAW / f"{t}.csv"
        paths.append(path)
        order, stamps, inferred = read_survey(path)
        if i == 1:
            ref = order
            bykey, rows = index_order(order)
        require(order == ref, f"not the same survey sequence: {t}; rebuild template")
        dt = []
        if stamps:
            times = np.array([(x-stamps[0]).total_seconds()/60 for x in stamps])
            for e in sorted(bykey):
                z = bykey[e]
                if z["F"] and z["R"]:
                    dt.append(mean(times[j-1] for j in z["R"])-mean(times[j-1] for j in z["F"]))
            if 1 <= i <= 13:
                clock[t] = np.array(dt) / times[-1]
        epochs.append(dict(epoch=t,row_count=len(order),same_order_as_t01=1,
                           order_sha256=sha(bytes(v for abmn in order for v in abmn)),
                           n_distinct_minutes=len(set(stamps)),duration_min=int(times[-1]) if stamps else "",
                           inferred_midnight_rows=len(inferred),
                           R_later=sum(x>0 for x in dt) if dt else "",
                           R_earlier=sum(x<0 for x in dt) if dt else "",
                           tied_mean_times=dt.count(0) if dt else "",
                           source_sha256=sha(path.read_bytes())))
    require(len(ref)==5174 and len(bykey)==2535, "v1 layout changed")
    xy = np.loadtxt(RAW/COORDS, delimiter=",", skiprows=1, usecols=(0,1))
    require(xy.shape==(96,2) and len(set(map(tuple,xy)))==96, "unexpected coordinates")
    splits, comp, paired, axis, coords = make_splits(bykey,xy)
    require(len(paired)==2451 and len(set(comp.values()))==9, "unexpected topology")
    strict = splits["strict_fold"]
    pair_rows,roles,rr = [],[],[]
    for e in sorted(bykey):
        nf,nr = (len(bykey[e][d]) for d in ("F","R"))
        pair_rows.append(dict(pair_key=key(e),**{n:c[e] for n,c in splits.items()},
                    component=dip(comp[e[0]]),n_F=nf,n_R=nr,
                    pair_class="unpaired" if not nf*nr else ("simple" if nf==nr==1 else "multiple"),
                    pc1_center_m=f"{coords[quad(e)]:.8f}"))
        roles.append(dict(pair_key=key(e),**{f"fold_{f}":"test" if strict[e]==f else "train" for f in FOLDS}))
    for i,((e,d,sgn),(a,b,m,n)) in enumerate(zip(rows,ref),1):
        denom=2*len(bykey[e][d])
        rr.append(dict(row_id=i,a=a,b=b,m=m,n=n,pair_key=key(e),direction=d,polarity=sgn,
                       strict_fold=strict[e],row_mass_if_all_valid=f"1/{denom}" if e in paired else "0"))
    summary = list(summarize(splits,bykey,paired))
    test_guards(splits,bykey,paired)
    for name in splits:
        z=[r for r in summary if r["scheme"]==name]
        require(sum(r["test_rows_per_epoch"] for r in z)==len(ref)
                and sum(r["test_pairs"] for r in z)==len(paired), "out-of-fold count")
    audit={"dataset":"10.15482/USDA.ADC/28849928.v1","files":len(paths),"template_rows":len(ref),
        "oriented_quadruples":len(set(ref)),"distinct_unordered_electrode_sets":len(coords),
        "unique_current_dipoles":len({tuple(sorted(r[:2])) for r in ref}),
        "unique_potential_dipoles":len({tuple(sorted(r[2:])) for r in ref}),
        "unique_dipoles":len(comp),"distinct_pair_keys":len(bykey),"two_way_keys":len(paired),
        "pair_classes":dict(Counter(r["pair_class"] for r in pair_rows)),
        "component_count":len(set(comp.values())),"paired_topology_components":len(set(components(paired).values())),
        "two_way_keys_per_component":dict(sorted(Counter(dip(comp[e[0]]) for e in paired).items())),
        "geometry":COORDS,"geometry_sha256":sha((RAW/COORDS).read_bytes()),
        "pc1_east_north":[round(float(x),10) for x in axis],"group_salt":SALT.decode(),
        "test_coverage_each_scheme":1.0,"strict_shared_dipoles_every_fold":0,
        "same_time_order_13_epochs":len({tuple(np.sign(v)) for v in clock.values()})==1}
    return {"pair_folds.csv":pair_rows,"strict_roles.csv":roles,"rows.csv":rr,
            "fold_summary.csv":summary,"epoch_audit.csv":epochs,"audit.json":audit,
            "clock_design.csv":clock_design(clock,sorted(paired),strict)}


def clock_design(clock, edges, strict):
    """Diagnostic only, no data or design adaptation. F/R time is direction mean.

    Test a spatially uniform, per-scan unit log change. The response z is
    (time_R-time_F)/scan_span. Fit a transmitter dipole contrast plus intercept
    separately in each scan. This is *not* the actual inversion Jacobian.
    """
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import splu
    output=[]
    for held in (0,)+FOLDS:
        ix=[i for i,e in enumerate(edges) if strict[e]!=held]
        train=[edges[i] for i in ix]
        comp=components(train)
        # One anchor per connected component removes each additive gauge.
        col={v:j for j,v in enumerate(sorted(set(comp)-set(comp.values())))}
        triplets=[(i,col[v],s) for i,e in enumerate(train)
                  for v,s in zip(e,(-1.,1.)) if v in col]
        ii,jj,vals=zip(*triplets)
        B=coo_matrix((vals,(ii,jj)),shape=(len(train),len(col))).tocsc()
        Z=np.column_stack([clock[t][ix] for t in sorted(clock) if t!='t01'])
        lap=splu((B.T@B).tocsc())
        Y=np.column_stack([np.ones(len(ix)),Z])
        r=Y-B@lap.solve(B.T@Y)
        u=r[:,[0]]
        require(float((u.T@u).item())>1e-10,"intercept aliased")
        residual=r[:,1:]-u@((u.T@r[:,1:])/(u.T@u))
        require(np.max(np.abs(B.T@residual)) < 1e-7 and
                np.max(np.abs(residual.sum(axis=0)))<1e-7,"projection residual")
        def n(A):
            return np.sqrt((A*A).sum())
        def fmt(x):
            return f"{float(x):.8f}"
        R=Z-Z.mean(axis=1,keepdims=True)
        R-=R.mean(axis=0,keepdims=True)
        eig=np.linalg.eigvalsh(Z.T@Z)
        output.append(dict(held_strict_fold=held,train_pairs=len(train),epochs=Z.shape[1],
                      current_dipole_contrast_rank=len(col),
                      order_sign_switches=int(np.any(np.sign(Z)!=np.sign(Z[:,[0]]),axis=1).sum()),
                      first_uncentered_singular_energy=fmt(eig[-1]/eig.sum()),
                      fraction_norm_after_pair_and_epoch_FE=fmt(n(R)/n(Z)),
                      fraction_norm_after_epoch_dipole_contrasts_and_offset=fmt(n(residual)/n(Z)),
                      fraction_norm_after_free_linear_clock_drift="0.00000000"))
    return output


def check_join(rows):
    """Optional full independent cross-check of derived key, polarity and order."""
    source=ROOT/"data"/"derived"/"observations.csv"
    seen=set()
    epochs={f"t{i:02d}" for i in range(1,16)}
    with source.open(encoding="utf-8-sig",newline="") as f:
        for z in csv.DictReader(f):
            j=int(z["row_id"])
            require(1<=j<=len(rows),"invalid row ID")
            t=z["epoch"]
            require((t,j) not in seen and t in epochs,
                    "duplicate or unknown epoch/row")
            seen.add((t,j))
            ref=rows[j-1]
            for name in ("pair_key","polarity","direction","a","b","m","n"):
                require(z[name]==str(ref[name]),f"{t} row {j}: {name} differs")
    require(len(seen)==len(rows)*15,"incomplete derived inventory")
    print("JOIN OK",len(seen),"rows, 15 epochs")


def serialize(tables):
    outputs={}
    for name, table in tables.items():
        if name.endswith(".csv"):
            f=io.StringIO(newline="")
            w=csv.DictWriter(f, fieldnames=list(table[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(table)
            b=f.getvalue().encode("utf-8")
        else:
            b=(json.dumps(table,sort_keys=True,indent=2,ensure_ascii=False)+"\n").encode("utf-8")
        outputs[name]=b
    hashes="".join(f"{sha(outputs[n])}  {n}\n" for n in sorted(outputs))
    outputs["SHA256SUMS.txt"]=hashes.encode()
    return outputs


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check",action="store_true",help="compare regenerated bytes; do not modify files")
    parser.add_argument("--check-join",action="store_true",help="also verify ertio.py row identities")
    args=parser.parse_args()
    tables=data_tables()
    if args.check_join:
        check_join(tables["rows.csv"])
    out=serialize(tables)
    if not args.check:
        OUT.mkdir(exist_ok=True)
        for n,b in out.items():
            (OUT/n).write_bytes(b)
    for n,b in out.items():
        require((OUT/n).read_bytes()==b, f"mismatch: {n}")
    print("CHECK OK" if args.check else "WRITE + REOPEN OK", len(out), "files")
    print("strict test pairs:",[x["test_pairs"] for x in tables["fold_summary.csv"] if x["scheme"]=="strict_fold"])
    print("SHA256 pair_folds.csv",sha(out["pair_folds.csv"]))


if __name__=="__main__":
    main()

