"""Score a single, independently generated MP depth-score grid against locked bromide labels.

Standard library only. Positive polarity: HIGHER scores predict detections and higher
bromide concentration. Labels, aggregations and comparisons are never fitted to input.
"""
from __future__ import annotations

import argparse
import csv
from hashlib import sha256
from io import StringIO
from itertools import combinations, product
import json
import math
from pathlib import Path
from statistics import fmean

HERE = Path(__file__).resolve().parent
LOCK_SHA = "7e14bda6cbc3dd61aee8b1ebb9189905974b58f3ea386ec5fe4e0920937bf7e7"
SITES = tuple(f"MP{i}" for i in range(1,16))
DEPTHS = (0.91,1.22,1.52,1.83,2.13,2.44,2.74,3.05)
MAPPINGS = ("map","xy","agreed")
CONFLICT = {"MP4","MP6"}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def normalized(path):
    return path.read_bytes().replace(b"\r\n",b"\n")


def parse(content):
    q = csv.DictReader(StringIO(content.decode("utf-8-sig"), newline=""))
    rows = list(q)
    return q.fieldnames,rows


def targets(folder):
    lock_bytes = normalized(folder/"chem_lock.json")
    require(sha256(lock_bytes).hexdigest() == LOCK_SHA, "Unrecognized chemistry lock")
    lock = json.loads(lock_bytes)
    require(tuple(lock["depths_m"])==DEPTHS, "Depth mismatch")
    tables = {}
    for k in ("chem_targets.csv","tracer_rows.csv"):
        source = normalized(folder/k)
        require(sha256(source).hexdigest()==lock["sha256"][k],"Changed target bytes: "+k)
        tables[k] = parse(source)[1]
    grid = {r["mp_id"]:r for r in tables["chem_targets.csv"]}
    require(tuple(grid)==SITES,"MP order")
    labels = {m:{s:int(r["detected_"+m]) for s,r in grid.items() if r["detected_"+m]!=""}
              for m in MAPPINGS}
    positive = {(r["raw_id"],float(r["depth_m"])):float(r["raw_mg_L"])
                for r in tables["tracer_rows.csv"] if r["status"]=="reported_positive"}
    require(len(positive)==20 and min(positive.values())>lock["mdl_mg_L"],"Positive observations")
    return grid,labels,positive


def read_grid(content):
    header,rows = parse(content)
    require(header==["mp_id","depth_m","score"],"Expected exactly mp_id,depth_m,score")
    z = {}
    for i,r in enumerate(rows,2):
        require(None not in r and None not in r.values(),f"Bad CSV width at row {i}")
        s = r["mp_id"].strip()
        d,v = float(r["depth_m"]),float(r["score"])
        require(s in SITES and d in DEPTHS, f"Unknown site or depth at row {i}: {s}, {d}")
        require(math.isfinite(v),f"Non-finite score at row {i}")
        require((s,d) not in z,f"Duplicate site-depth: {s}, {d}")
        z[s,d] = v
    missing = sorted(set(product(SITES,DEPTHS))-set(z))
    require(not missing, f"Expected all 120 scores; missing {len(missing)}: {missing[:5]}")
    return z


def baseline(grid):
    # Horizontal distance from archived injection coordinate, never from a fitted anomaly.
    return {(s,d):-float(grid[s]["distance_to_injection_m"]) for s,d in product(SITES,DEPTHS)}


def win(a,b):
    return 1.0 if a>b else 0.0 if a<b else 0.5


def reduce_grid(z,aggregation):
    f = {"mean":fmean,"max":max}[aggregation]
    result = {s:f(z[s,d] for d in DEPTHS) for s in SITES}
    require(all(math.isfinite(v) for v in result.values()),"Non-finite aggregate")
    return result


def compare(y,values,grid):
    return [(h,n,win(values[h],values[n]),grid[h]["row_to_ditch"]==grid[n]["row_to_ditch"])
            for h in SITES if y.get(h)==1 for n in SITES if y.get(n)==0]


def overview(pairs):
    within = [q[2] for q in pairs if q[3]]
    all_pairs = [q[2] for q in pairs]
    return dict(within_wins=within.count(1),within_ties=within.count(0.5),within_n=len(within),
                within_credit=sum(within),within_score=fmean(within),global_wins=all_pairs.count(1),
                global_ties=all_pairs.count(0.5),global_n=len(all_pairs),global_auc=fmean(all_pairs))


def row_assignments(y,grid):
    # Keep the actual number of detections in each row. Do not permute depth samples.
    groups = [[s for s in SITES if s in y and int(grid[s]["row_to_ditch"])==row] for row in range(1,6)]
    choices = [tuple(combinations(g,sum(y[s] for s in g))) for g in groups]
    for selection in product(*choices):
        hits = set().union(*selection)
        yield {s:int(s in hits) for s in y}


def permutations(y,v,ref,grid,key):
    rows = []
    for tags in row_assignments(y,grid):
        a,b = overview(compare(tags,v,grid)),overview(compare(tags,ref,grid))
        rows.append(dict(**key,observed=int(y==tags),detected=";".join(s for s in SITES if tags.get(s)==1),
                         within_score=a["within_score"],distance_within=b["within_score"],
                         within_difference=a["within_score"]-b["within_score"],
                         global_auc=a["global_auc"],distance_auc=b["global_auc"]))
    obs, = [r for r in rows if r["observed"]]
    nge = sum(r["within_score"]>=obs["within_score"] for r in rows)
    diff_ge = sum(r["within_difference"]>=obs["within_difference"] for r in rows)
    stats = dict(conditional_ge=nge,conditional_n=len(rows),conditional_fraction=nge/len(rows),
                 conditional_min_possible=1/len(rows),conditional_difference_ge=diff_ge,
                 conditional_difference_fraction=diff_ge/len(rows))
    return rows,stats


def positive_comparisons(z,positive,mapping):
    # Auxiliary: only pairs at the same tabulated depth with two unambiguously positive
    # concentration values. The disputed profile may be moved as a whole, never split.
    rows = []
    for depth in DEPTHS:
        obs = {s:c for (s,d),c in positive.items() if d==depth and not(mapping=="agreed" and s=="MP6")}
        for i,j in combinations(obs,2):
            if obs[i]==obs[j]:
                continue
            hi,lo = (i,j) if obs[i]>obs[j] else (j,i)
            def resolve(s):
                return "MP4" if mapping=="xy" and s=="MP6" else s
            h,l = resolve(hi),resolve(lo)
            rows.append(dict(mapping=mapping,depth_m=f"{depth:.2f}",higher_raw_id=hi,lower_raw_id=lo,
                             higher_mp=h,lower_mp=l,higher_mg_L=obs[hi],lower_mg_L=obs[lo],
                             uses_conflict=int("MP6" in (hi,lo)),
                             separated_6pct_scenario=int(0.94*obs[hi]>1.06*obs[lo]),
                             score_at_higher=z[h,depth],score_at_lower=z[l,depth],
                             concordance=win(z[h,depth],z[l,depth])))
    return rows


def compute(grid,labels,positive,z):
    tables = {k:[] for k in ("summary","station_scores","pairs","assignments","bounds",
                              "count_only","positive_pairs","positive_summary")}
    reference = baseline(grid)
    for agg in ("mean","max"):
        v,ref = reduce_grid(z,agg),reduce_grid(reference,agg)
        for s in SITES:
            tables["station_scores"].append(dict(aggregation=agg,mp_id=s,score=v[s],distance_score=ref[s],
                                                  row_to_ditch=grid[s]["row_to_ditch"]))
        for mapping,y in labels.items():
            key = dict(aggregation=agg,mapping=mapping)
            pair = compare(y,v,grid)
            ctrl = compare(y,ref,grid)
            a,b = overview(pair),overview(ctrl)
            perms,stats = permutations(y,v,ref,grid,key)
            require((len(pair),a["within_n"],len(perms))==((36,2,3) if mapping=="agreed" else (50,4,9)),
                    "Unexpected counts")
            tables["summary"].append(dict(**key,**a,distance_within=b["within_score"],
                                          distance_auc=b["global_auc"],within_difference=a["within_score"]-b["within_score"],
                                          auc_difference=a["global_auc"]-b["global_auc"],**stats))
            tables["assignments"].extend(perms)
            for (h,n,c,same),(_,_,bc,_) in zip(pair,ctrl):
                tables["pairs"].append(dict(**key,detected=h,nondetected=n,detected_row=grid[h]["row_to_ditch"],
                                             nondetected_row=grid[n]["row_to_ditch"],same_row=int(same),
                                             detected_score=v[h],nondetected_score=v[n],credit=c,distance_credit=bc))
        # Stronger sensitivity than swapping MP4 and MP6: keep 4 unambiguous detections
        # and only the published overall 5/15 count. The row counts now need not hold.
        fixed = {s for s in SITES if grid[s]["positive_archive_only"]=="1"}
        require(len(fixed)==4, "Unconflicted positive count")
        for extra in SITES:
            if extra in fixed:
                continue
            y = {s:int(s in fixed or s==extra) for s in SITES}
            pairs = compare(y,v,grid)
            dist = compare(y,ref,grid)
            score,ctr = fmean(q[2] for q in pairs),fmean(q[2] for q in dist)
            tables["count_only"].append(dict(aggregation=agg,fifth_detection=extra,global_auc=score,
                                              distance_auc=ctr,auc_difference=score-ctr))
        for source,metrics in (("summary",("within_score","within_difference","global_auc","auc_difference")),
                               ("count_only",("global_auc","auc_difference"))):
            rows = [r for r in tables[source] if r["aggregation"]==agg and r.get("mapping")!="agreed"]
            for metric in metrics:
                seq = [r[metric] for r in rows]
                tables["bounds"].append(dict(aggregation=agg,scenario="two_mappings" if source=="summary" else "count_only",
                                             configurations=len(rows),metric=metric,minimum=min(seq),maximum=max(seq)))
    for m in MAPPINGS:
        co = positive_comparisons(z,positive,m)
        tables["positive_pairs"].extend(co)
        for subset in ("all_positive","6pct_scenario"):
            selected = [r for r in co if subset=="all_positive" or r["separated_6pct_scenario"]]
            w = [r["concordance"] for r in selected]
            tables["positive_summary"].append(dict(mapping=m,subset=subset,wins=w.count(1),
                                                    ties=w.count(0.5),n=len(w),concordance=fmean(w)))
    return tables


def write(tables,out,mode,source_sha):
    out.mkdir(parents=True,exist_ok=True)
    hashes = {}
    for k,rows in tables.items():
        stream = StringIO(newline="")
        w = csv.DictWriter(stream,list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
        data = stream.getvalue().encode()
        file = out/(k+".csv")
        file.write_bytes(data)
        require(file.read_bytes()==data, "File round trip failed")
        hashes[file.name]=sha256(data).hexdigest()
    audit = dict(mode=mode,score_input_sha256=source_sha,chemistry_lock_sha256=LOCK_SHA,
                 scoring_code_sha256=sha256(normalized(Path(__file__))).hexdigest(),sha256=hashes)
    dest = out/"run.json"
    dest.write_bytes((json.dumps(audit,indent=2,sort_keys=True)+"\n").encode())
    require(json.loads(dest.read_bytes())==audit,"Metadata round trip failed")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    inputs = p.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--scores",type=Path,help="One complete data-independent prediction grid (120 rows)")
    inputs.add_argument("--distance-only",action="store_true",help="Use negative horizontal injection distance, no model")
    p.add_argument("--targets",type=Path,default=HERE/"tables",help="Directory with locked chemical labels")
    p.add_argument("--out",type=Path,required=True,help="Per-variant output directory")
    a = p.parse_args()
    grid,labels,pos = targets(a.targets)
    if a.scores:
        content = a.scores.read_bytes()
        z,mode,h = read_grid(content),"external_score",sha256(content).hexdigest()
    else:
        z,mode,h = baseline(grid),"negative_horizontal_distance",None
    tables = compute(grid,labels,pos,z)
    require(a.out.resolve()!=a.targets.resolve(), "Keep predictions separate from the target directory")
    write(tables,a.out,mode,h)
    for r in tables["summary"]:
        print("{aggregation:4} {mapping:6} within {within_credit:.1f}/{within_n}  AUC {global_auc:.4f}  "
              "conditional >= {conditional_ge}/{conditional_n}".format(**r))


if __name__=="__main__":
    main()
