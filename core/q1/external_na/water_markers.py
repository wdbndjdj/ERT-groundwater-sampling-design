"""Describe Cape Cod MLS and outlet water measurements without reading ERT values.

The level-crossing grid is a sensitivity analysis, not a calibrated test.
Requires only derived/water.csv and derived/water_channels.csv. All exported
deltas are in microSiemens per cm, times are nominal workbook hours.
"""
from argparse import ArgumentParser
from datetime import datetime, timedelta
from hashlib import sha256
from pathlib import Path
from statistics import fmean, median
import csv
import json

BASE = Path(__file__).resolve().parent
ZERO = datetime(2002,7,16,8,8)
FRAMES = ("last_pre", "median_pre24h", "median_pre", "max_pre")
RISES = (5,10,15,20,25,30,40,50)
PERSIST = (2,3,4)
MAX_GAP = 4.0
EXPECTED = {
    "water.csv":"ef0b4095a509928d4e4a7a8515b5976e3bb737aa2d53690dfd3666c9fc87d266",
    "water_channels.csv":"40cd202727345803cbb84a449ede5d0579bb7a426bbfe85e2c5e2283bcd92c56",
}


def source_rows(path):
    # The two water tables are the only inputs. Never open an electrical data file.
    if sha256(path.read_bytes()).hexdigest()!=EXPECTED[path.name]:
        raise ValueError(f"Unexpected water input {path.name}")
    with path.open(encoding="utf-8",newline="") as f:
        return list(csv.DictReader(f))


def valid(values):
    return [v for v in values if v is not None]


def safe(func, values):
    y=valid(values)
    return func(y) if y else None


def change(x, ref):
    return x-ref if x is not None else None


def csv_output(folder, stem, items):
    assert items
    path=folder/(stem+".csv")
    def cell(x):
        return round(x,8) if isinstance(x,float) else x
    with path.open("w",encoding="utf-8",newline="") as f:
        out=csv.DictWriter(f,fieldnames=list(items[0]),lineterminator="\n")
        out.writeheader()
        for row in items:
            out.writerow({k:cell(x) for k,x in row.items()})
    return sha256(path.read_bytes()).hexdigest()


def reference_stats(channel, y, dates, hours, pivot):
    pre=[(t,x) for t,x in zip(hours[:pivot],y[:pivot]) if x is not None]
    post=[(t,x) for t,x in zip(hours[pivot:],y[pivot:]) if x is not None]
    v=[x for t,x in pre]
    day=[x for t,x in pre if t>=-24]
    central=median(v)
    baseline=dict(zip(FRAMES,(v[-1],median(day),central,max(v))))
    post_gaps=[t_next-t for (t,x),(t_next,x_next) in zip(post,post[1:])]
    rec=dict(channel=channel,n_pre=len(v),n_pre24h=len(day),min_pre=min(v),max_pre_observed=max(v),
             pre_mad=median(abs(x-central) for x in v),pre24_range=max(day)-min(day),
             last_pre_h=pre[-1][0],n_post=len(post),missing_post=len(y)-pivot-len(post),
             first_post_h=post[0][0],last_post_h=post[-1][0],max_post_gap_h=max(post_gaps),
             n_post_gaps_gt4h=sum(d>MAX_GAP for d in post_gaps),
             distinct_post_dates=len({d.date() for d,x in zip(dates[pivot:],y[pivot:]) if x is not None}),
             **baseline)
    return baseline,rec


def exceedance(y, hours, pivot, cutoff, required):
    """Find first confirmed sequence. Threshold equality counts as above.

    Return (last_observed_below, next_observed_above] separately from the
    qualifying run itself. When starts are separated by a long gap, these
    need not coincide. No interpolation and no skipped samples within a run.
    """
    above = [v is not None and v>=cutoff for v in y]
    run = 0
    start=stop=None
    for i in range(pivot,len(y)):
        if not above[i]:
            run=0
            continue
        run = run+1 if run and hours[i]-hours[i-1]<=MAX_GAP else 1
        if run==required:
            start,stop=i-required+1,i
            break
    result=dict(status="not_detected",last_below_h=None,first_above_h=None,bracket_h=None,
                eligible_first_h=None,confirmed_h=None,missing_between=None,
                gap_to_confirmation_gt4h=None,pre_existing_above=None)
    if start is None:
        return result
    lo=next((i for i in range(start-1,-1,-1) if y[i] is not None and not above[i]),None)
    first=next(i for i in range((lo+1) if lo is not None else 0,start+1) if above[i])
    result.update(status="bracketed" if lo is not None and first>=pivot else "ambiguous_pre",
                  first_above_h=hours[first],eligible_first_h=hours[start],confirmed_h=hours[stop],
                  pre_existing_above=int(first<pivot))
    if lo is not None:
        result.update(last_below_h=hours[lo],bracket_h=hours[first]-hours[lo],
                      missing_between=sum(v is None for v in y[lo+1:stop+1]),
                      gap_to_confirmation_gt4h=int(any(hours[i]-hours[i-1]>MAX_GAP for i in range(lo+1,stop+1))))
    return result


def event_grid(series, headers, refs, hours, pivot, ports):
    hits=[]
    cross=[]
    for method in FRAMES:
        for inc in RISES:
            for n in PERSIST:
                candidates=[]
                for name,y in series.items():
                    ref = refs[name][method]
                    event = exceedance(y,hours,pivot,ref+inc,n)
                    hits.append(dict(channel=name,depth_m=headers.get(name),reference=method,
                                     reference_uScm=ref,rise_uScm=inc,required=n,**event))
                    if name in ports and event["eligible_first_h"] is not None:
                        candidates.append((event["eligible_first_h"],name))
                earliest=min((t for t,k in candidates),default=None)
                selected=[name for t,name in candidates if t==earliest]
                cross.append(dict(reference=method,rise_uScm=inc,required=n,
                                  n_ports_detected=len(candidates),first_eligible_h=earliest,
                                  earliest_ports=";".join(selected),
                                  earliest_depths_m=";".join(str(headers[name]) for name in selected)))
    return hits,cross


def peak_stats(channel, y, hours, pivot, days, ref):
    points=[(i,v) for i,v in enumerate(y) if i>=pivot and v is not None]
    med3=[]
    for j in range(pivot+1,len(y)-1):
        if None in y[j-1:j+2]: continue
        if max(hours[j]-hours[j-1],hours[j+1]-hours[j])>MAX_GAP: continue
        med3.append((j,median(y[j-1:j+2])))
    record=dict(channel=channel,last_pre=ref)
    for tag,s in (("raw",points),("median3",med3)):
        top=max(v for i,v in s)
        cases=[i for i,v in s if v==top]
        record.update({tag+"_uScm":top,tag+"_change":top-ref,tag+"_first_h":hours[cases[0]],
                       tag+"_last_h":hours[cases[-1]],tag+"_n_ties":len(cases),
                       tag+"_n_eligible":len(s)})
    daily=[r for r in days if r["channel"]==channel and r["phase"]=="post" and r["n_valid"]>=3]
    daily_peak = max(r["median_uScm"] for r in daily)
    record.update(raw_minus_smoothed=record["raw_uScm"]-record["median3_uScm"],
                  daily_median_peak_uScm=daily_peak,
                  daily_median_peak_dates=";".join(r["date"] for r in daily if r["median_uScm"]==daily_peak))
    return record


def by_day(series, depth, refs, dates, hours):
    days=[]
    date=dates[0].date()
    while date<=dates[-1].date():
        for phase in ("pre","post"):
            if (phase=="pre" and date>ZERO.date()) or (phase=="post" and date<ZERO.date()):
                continue
            ii=[i for i,v in enumerate(dates) if v.date()==date and (v<ZERO)==(phase=="pre")]
            for channel,y in series.items():
                jj=[i for i in ii if y[i] is not None]
                vs=[y[i] for i in jj]
                avg=safe(fmean,vs)
                med=safe(median,vs)
                last=refs[channel]["last_pre"]
                days.append(dict(date=date.isoformat(),phase=phase,channel=channel,depth_m=depth.get(channel),
                                 n_rows=len(ii),n_valid=len(vs),first_valid_h=hours[jj[0]] if jj else None,
                                 last_valid_h=hours[jj[-1]] if jj else None,mean_uScm=avg,median_uScm=med,
                                 min_uScm=safe(min,vs),max_uScm=safe(max,vs),
                                 mean_change_vs_last=change(avg,last),median_change_vs_last=change(med,last),
                                 mean_change_vs_pre24median=change(avg,refs[channel]["median_pre24h"]),
                                 mean_change_vs_allpremedian=change(avg,refs[channel]["median_pre"])))
        date+=timedelta(days=1)
    return days


def sample_gaps(ys,dates,hours,pivot):
    rows=[]
    for channel,y in ys.items():
        ix=[k for k,v in enumerate(y) if v is not None]
        for i,j in zip(ix,ix[1:]):
            duration=hours[j]-hours[i]
            if duration<=MAX_GAP and j==i+1 and not (i<pivot<=j):
                continue
            rows.append(dict(channel=channel,phase="pre" if j<pivot else ("post" if i>=pivot else "spans_zero"),
                             start=dates[i].isoformat(timespec="minutes"),end=dates[j].isoformat(timespec="minutes"),
                             start_h=hours[i],end_h=hours[j],gap_h=duration,missing_rows=j-i-1))
    return rows


def run(inputs, dest):
    rows=source_rows(inputs/"water.csv")
    ch=source_rows(inputs/"water_channels.csv")
    names=[entry["channel"] for entry in ch]
    ports=names[:15]
    assert names[15:]==["OUTLET","E","F"] and len(rows)==231
    depth={e["channel"]:float(e["depth_m"]) for e in ch[:15]}
    dates=[datetime.fromisoformat(row["nominal_datetime"]) for row in rows]
    hours=[(x-ZERO).total_seconds()/3600 for x in dates]
    assert all(float(row["elapsed_h"])==h for row,h in zip(rows,hours))
    assert all(a<b for a,b in zip(dates,dates[1:]))
    pivot=next(i for i,t in enumerate(hours) if t>=0)
    assert pivot==9 and all(x>=0 for x in hours[pivot:])
    series={n:[float(row[n]) if row[n] else None for row in rows] for n in names[:16]}
    # Equal-port averages across the same set of depths at a common sample time.
    profiles=[]
    for i,row in enumerate(rows):
        v=[series[n][i] for n in ports]
        profiles.append(dict(source_row=int(row["source_row"]),timestamp=row["nominal_datetime"],
                             elapsed_h=hours[i],n_depths=len(valid(v)),
                             mean15=fmean(v) if None not in v else None,
                             mean14=fmean(v[:14]) if None not in v[:14] else None,
                             median15=median(v) if None not in v else None,
                             trim15=fmean(sorted(v)[1:-1]) if None not in v else None))
    for name in ("mean15","mean14","median15","trim15"):
        series[name]=[p[name] for p in profiles]
    refs={}
    summary=[]
    for name,y in series.items():
        b,stats=reference_stats(name,y,dates,hours,pivot)
        refs[name]=b
        summary.append(dict(depth_m=depth.get(name),**stats))
    for row in profiles:
        for n in ("mean15","mean14","median15","trim15"):
            row[n+"_change_vs_last"]=change(row[n],refs[n]["last_pre"])
    bydate=by_day(series,depth,refs,dates,hours)
    events,first=event_grid(series,depth,refs,hours,pivot,ports)
    peaks=[dict(depth_m=depth.get(n),**peak_stats(n,y,hours,pivot,bydate,refs[n]["last_pre"]))
           for n,y in series.items()]
    gaps=sample_gaps(series,dates,hours,pivot)
    assert all(x["n_pre"]==8 for x in summary[:15]) and summary[15]["n_pre"]==1
    assert sum(row["mean15"] is not None for row in profiles[pivot:])==217
    assert len(events)==len(series)*len(FRAMES)*len(RISES)*len(PERSIST)
    dest.mkdir(parents=True,exist_ok=True)
    files={"baseline_coverage":summary,"profiles":profiles,"daily":bydate,"crossings":events,
           "first_mls":first,"peaks":peaks,"sampling_gaps":gaps}
    report={"source_sha256":EXPECTED,"clock_origin":ZERO.isoformat(timespec="minutes"),
            "rise_thresholds_uScm":RISES,"reference_methods":FRAMES,"run_lengths":PERSIST,
            "max_within_run_gap_h":MAX_GAP,"water_rows":len(rows),"n_pre_times":pivot,
            "post_complete_profiles":sum(row["mean15"] is not None for row in profiles[pivot:]),
            "output_sha256":{n+".csv":csv_output(dest,n,v) for n,v in files.items()}}
    (dest/"water_audit.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print("Water records:",len(rows),"; pre:",pivot,"; post:",len(rows)-pivot)
    print("Complete post-injection profiles:",report["post_complete_profiles"])
    for n in ("mls_O","mls_BUT","mean15","OUTLET"):
        h=[r for r in events if r["channel"]==n and r["required"]==3 and r["reference"]=="last_pre"]
        p=next(r for r in peaks if r["channel"]==n)
        print(n,"raw peak / first h",round(p["raw_uScm"],2),round(p["raw_first_h"],2),
              "median3 peak / first h",round(p["median3_uScm"],2),round(p["median3_first_h"],2),
              "daily median peak date(s)",p["daily_median_peak_dates"])
        print("3-sample qualifying starts:",[(r["rise_uScm"],round(r["eligible_first_h"],2)
                                            if r["eligible_first_h"] is not None else None) for r in h])
    return report


if __name__=="__main__":
    if not __debug__: raise RuntimeError("Do not run with -O")
    p=ArgumentParser(description=__doc__)
    p.add_argument("--derived",type=Path,default=BASE/"derived")
    p.add_argument("--output",type=Path,default=BASE/"water_analysis")
    a=p.parse_args()
    run(a.derived,a.output)
