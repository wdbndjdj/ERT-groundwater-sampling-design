"""Chemical-only sensitivity to unavailable baseline samples, without fitting a concentration model.

The only claim without assumptions about background Br is that no paired time difference
can be computed. The optional 0.18 mg/L and 6% scenarios are not reported field bounds.
"""
from __future__ import annotations

import argparse
import csv
from decimal import Decimal as D
from io import StringIO
from itertools import combinations
from pathlib import Path

from score_chemistry import HERE, DEPTHS, targets

B = D("0.18")  # hypothetical background upper bound, not an observed background
F = D("0.06")  # sensitivity scenario, not a sample-specific accuracy guarantee


def table_bytes(rows):
    f = StringIO(newline="")
    w = csv.DictWriter(f,list(rows[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    return f.getvalue().encode("utf-8")


def compute(root):
    _,_,positives = targets(root)
    tabs = {"reported_values":[],"order_robustness":[]}
    for depth in DEPTHS:
        subset = {s:D(str(c)) for (s,d),c in positives.items() if d==depth}
        for s,y in subset.items():
            tabs["reported_values"].append(dict(raw_id=s,depth_m=f"{depth:.2f}",id_conflict=int(s=="MP6"),
                reported_mg_L=y,paired_background_mg_L="",paired_change_mg_L="",
                upper_change_if_y_post_and_baseline_nonnegative=y,lower_change_if_y_post_and_baseline_nonnegative="-Inf",
                scenario_bg_at_most_MDL_lower=y-B,scenario_bg_at_most_MDL_upper=y,
                scenario_bg_at_most_MDL_and_6pct_lower=y*(1-F)-B,scenario_bg_at_most_MDL_and_6pct_upper=y*(1+F)))
        for i,j in combinations(subset,2):
            hi,lo = (i,j) if subset[i]>subset[j] else (j,i)
            x,y = subset[hi],subset[lo]
            gap = x-y
            lower = x*(1-F)-y*(1+F)
            tabs["order_robustness"].append(dict(depth_m=f"{depth:.2f}",higher_id=hi,lower_id=lo,
                uses_conflict=int("MP6" in (hi,lo)),higher_mg_L=x,lower_mg_L=y,
                background_range_to_tie_mg_L=gap,gap_lower_if_bg_range_at_most_MDL=gap-B,
                gap_lower_if_6pct=lower,gap_lower_if_6pct_and_bg_range_at_most_MDL=lower-B,
                positive_if_6pct_and_bg_range_at_most_MDL=int(lower>B)))
    return tabs


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--targets",type=Path,default=HERE/"tables")
    p.add_argument("--out",type=Path,default=HERE/"bounds")
    p.add_argument("--check",action="store_true")
    a = p.parse_args()
    results = compute(a.targets)
    if not a.check:
        a.out.mkdir(parents=True,exist_ok=True)
    for name,rows in results.items():
        data = table_bytes(rows)
        dest = a.out / (name+".csv")
        if not a.check:
            dest.write_bytes(data)
        if dest.read_bytes().replace(b"\r\n",b"\n")!=data:
            raise ValueError(f"Changed table: {dest}")
    for complete in (False,True):
        rows = [r for r in results["order_robustness"] if complete or not r["uses_conflict"]]
        print("including conflict" if complete else "excluding conflict",
              "pairs",len(rows),"minimum gap",min(r["background_range_to_tie_mg_L"] for r in rows),
              "mg/L; gap stays positive under both hypothetical perturbations:",
              sum(r["positive_if_6pct_and_bg_range_at_most_MDL"] for r in rows))
