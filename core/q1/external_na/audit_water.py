"""Validate Cape Cod water results independently, with no electrical data or model.
Only Python's standard library is needed. Assertions must be enabled.
"""
from argparse import ArgumentParser
from datetime import datetime
from hashlib import sha256
from pathlib import Path
from statistics import fmean, median
import csv
import json
import math

ROOT=Path(__file__).resolve().parent
ZERO=datetime(2002,7,16,8,8)


def load(path):
    with path.open(encoding="utf-8",newline="") as stream:
        return list(csv.DictReader(stream))


def near(s, val):
    return s=="" if val is None else math.isclose(float(s), val, rel_tol=0, abs_tol=1e-7)


def verify(source, result):
    ledger=json.loads((result/"water_audit.json").read_text(encoding="utf-8"))
    assert set(ledger["source_sha256"])=={"water.csv","water_channels.csv"}
    for directory,hashes in ((source,ledger["source_sha256"]),(result,ledger["output_sha256"])):
        for name,digest in hashes.items():
            assert Path(name).name==name
            assert sha256((directory/name).read_bytes()).hexdigest()==digest
    w=load(source/"water.csv")
    ch=load(source/"water_channels.csv")
    ports=[r["channel"] for r in ch if r["depth_m"]]
    assert len(ports)==15
    when=[datetime.fromisoformat(v["nominal_datetime"]) for v in w]
    h=[(v-ZERO).total_seconds()/3600 for v in when]
    assert h==sorted(set(h)) and len(h)==231
    assert all(near(r["elapsed_h"],t) for r,t in zip(w,h))
    assert all(near(r["workbook_hours"],t) for t,r in zip(h,w) if t>=0)
    assert all(not r["workbook_hours"] for t,r in zip(h,w) if t<0)
    assert w[8]["workbook_days"]=="0.0" and near(w[8]["elapsed_h"],-94/60)
    y={k:[float(r[k]) if r[k] else None for r in w] for k in ports+["OUTLET"]}
    m=list(zip(*(y[k] for k in ports)))
    y["mean15"]=[fmean(v) if None not in v else None for v in m]
    y["mean14"]=[fmean(v[:-1]) if None not in v[:-1] else None for v in m]
    y["median15"]=[median(v) if None not in v else None for v in m]
    y["trim15"]=[fmean(sorted(v)[1:-1]) if None not in v else None for v in m]
    pre={k:[v for v,t in zip(vals,h) if v is not None and t<0] for k,vals in y.items()}
    summary=load(result/"baseline_coverage.csv")
    assert len(summary)==len(y)==20
    refs={}
    for row in summary:
        k=row["channel"]
        seen=[(ix,v) for ix,v in enumerate(y[k]) if v is not None]
        refs[k]={"last_pre":pre[k][-1],"median_pre24h":median(v for ix,v in seen if -24<=h[ix]<0),
                 "median_pre":median(pre[k]),"max_pre":max(pre[k])}
        assert all(near(row[n],level) for n,level in refs[k].items())
        assert len(pre[k])==(1 if k=="OUTLET" else 8)
        assert int(row["n_post"])==len(seen)-len(pre[k])
    calendar=load(result/"daily.csv")
    assert len(calendar)==28*20
    for day in calendar:
        daykey=day["date"]
        k=day["channel"]
        vs=[v for t,v in zip(when,y[k]) if t.date().isoformat()==daykey and
            (t<ZERO)==(day["phase"]=="pre") and v is not None]
        assert len(vs)==int(day["n_valid"])
        assert near(day["mean_uScm"],fmean(vs) if vs else None)
        assert near(day["median_uScm"],median(vs) if vs else None)
        assert near(day["mean_change_vs_last"],fmean(vs)-pre[k][-1] if vs else None)
    markers=load(result/"crossings.csv")
    assert len(markers)==20*4*8*3
    unique=set()
    for marker in markers:
        k=marker["channel"]
        name=marker["reference"]
        rise=int(marker["rise_uScm"])
        run=int(marker["required"])
        unique.add((k,name,rise,run))
        threshold=refs[k][name]+rise
        s=y[k]
        # Direct window scan, not the stacked run-length code used in production.
        ix=next((i for i in range(9,len(h)-run+1)
                 if None not in s[i:i+run] and min(s[i:i+run])>=threshold
                 and max(h[q+1]-h[q] for q in range(i,i+run-1))<=4),None)
        assert near(marker["eligible_first_h"],h[ix] if ix is not None else None)
        assert near(marker["confirmed_h"],h[ix+run-1] if ix is not None else None)
        if ix is None:
            assert marker["status"]=="not_detected"
        else:
            last=max((i for i in range(ix) if s[i] is not None and s[i]<threshold),default=-1)
            first=min(i for i in range(last+1,ix+1) if s[i] is not None)
            assert near(marker["first_above_h"],h[first])
            assert near(marker["last_below_h"],h[last] if last>=0 else None)
    assert len(unique)==len(markers)
    focus=[r for r in markers if r["channel"]=="mls_O"]
    assert len(focus)==96 and all(69.3<float(r["eligible_first_h"])<71.1 for r in focus)
    grid=load(result/"first_mls.csv")
    assert len(grid)==96
    for row in grid:
        hits=[(float(r["eligible_first_h"]),r["channel"]) for r in markers if r["channel"] in ports
              and r["eligible_first_h"] and all(r[f]==row[f] for f in ("reference","rise_uScm","required"))]
        assert int(row["n_ports_detected"])==len(hits)
        if not hits:continue
        t=min(x for x,k in hits)
        assert near(row["first_eligible_h"],t)
        assert set(row["earliest_ports"].split(";"))=={k for x,k in hits if x==t}
    assert sum(r["earliest_ports"]=="mls_O" and int(r["rise_uScm"])>=30 for r in grid)==36
    for row in load(result/"peaks.csv"):
        k=row["channel"]
        eligible=[(v,t) for t,v in zip(h,y[k]) if t>=0 and v is not None]
        peak=max(x for x,t in eligible)
        assert near(row["raw_uScm"],peak)
        assert near(row["raw_first_h"],min(t for v,t in eligible if v==peak))
        win=[(sorted(y[k][i:i+3])[1],h[i+1]) for i in range(9,len(h)-2)
             if None not in y[k][i:i+3] and h[i+1]-h[i]<=4 and h[i+2]-h[i+1]<=4]
        v=max(entry[0] for entry in win)
        assert near(row["median3_uScm"],v)
        assert near(row["median3_first_h"],min(t for a,t in win if a==v))
        assert near(row["median3_last_h"],max(t for a,t in win if a==v))
    print("PASS: two water sources, 231 times, 15 MLS depths and outlet; age and reference values checked.")
    print("PASS: 560 daily rows, 1920 threshold/window combinations, 96 across-port summaries and 20 peak summaries.")


if __name__=="__main__":
    if not __debug__: raise RuntimeError("Do not run with -O")
    p=ArgumentParser(description=__doc__)
    p.add_argument("--derived",type=Path,default=ROOT/"derived")
    p.add_argument("--output",type=Path,default=ROOT/"water_analysis")
    a=p.parse_args()
    verify(a.derived,a.output)
