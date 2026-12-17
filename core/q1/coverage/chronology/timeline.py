"""Recheck the seven Maryland windows without reading an electrical response.

Default: audit the compact instrument extract. --raw DIR: also re-read the
archived survey clocks. --original DIR: also check the two public original
hydrological workbooks in that directory (openpyxl). --study DIR: compare
with the earlier hydrology audit; --capture additionally refreshes the extract.
"""
from __future__ import annotations
from collections import Counter
import argparse
import csv
from datetime import datetime as DT, timedelta as TD
from hashlib import sha256
from io import StringIO
from pathlib import Path
from statistics import median

HERE=Path(__file__).resolve().parent
TAGS={3:"injection to near shutoff",4:"injection to after shutoff",
      5:"near shutoff to overnight",9:"during sprinkling",
      10:"across sprinkler shutoff",11:"across sprinkler shutoff",12:"after sprinkling"}
WELLS=["WMD"+str(k) for k in range(1,5)]
TDR=["TDR"+str(k) for k in range(1,4)]
NAMES=[*WELLS,"tdr_workbook","tdr_logger"]
SCAN=lambda e:f"t{e:02d}"


def require(ok,msg):
    if not ok:
        raise ValueError(msg)


def read(path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))


def emit(name,rows,capture):
    buf=StringIO(newline="")
    out=csv.DictWriter(buf,fieldnames=list(rows[0]),lineterminator="\n")
    out.writeheader()
    out.writerows(rows)
    p=HERE/name
    if capture:
        p.write_bytes(buf.getvalue().encode())
    require(p.read_text(encoding="utf-8")==buf.getvalue(),name)


def extract(root,save):
    # Subset already-audited records; no hydro.py, fits or inversions run.
    folders=root/"hydro"
    files=[r for r in read(folders/"sources.csv") if r["name"].startswith(("HOBO","UMES_TDR"))
           or r["name"] in ("3D tl ERI.txt","Hydrological data.txt","WTD_Precip.png","tracer notes.txt")
           or r["name"] in {SCAN(i)+".csv" for i in range(1,14)}]
    require(len(files)==19,"Source inventory")
    emit("provenance.csv",files,save)
    rows=[]
    for r in read(folders/"well_levels.csv"):
        rows.append(dict(station=r["well"],cell="P"+r["source_row"],clock=r["pressure_clock"],
                         logger_clock="",raw_cell="",value=r["level_m_amsl"],flag=r["flag"]))
    for r in read(folders/"tdr_event.csv"):
        if r["depth_cm"]=="5":
            rows.append(dict(station=r["site"],cell=r["source_cell"],clock=r["workbook_clock"],
                             logger_clock=r["logger_clock"],raw_cell=r["raw_sheet_cell"],
                             value=r["vwc_m3_m3"],flag=r["flag"]))
    emit("observations.csv",rows,save)


def source(raw,manifest,prefix):
    name,=[k for k in manifest if k.startswith(prefix)]
    path=raw/name
    require(sha256(path.read_bytes()).hexdigest()==manifest[name]["sha256"],"Raw hash: "+name)
    return path


def scan_windows(raw,manifest,save):
    rows=[]
    if raw:
        for e in range(1,14):
            name=SCAN(e)
            rec=read(source(raw,manifest,name+".csv"))
            vals=[r["Date"].strip() for r in rec]
            bare=[v for v in vals if ":" not in v]
            require(bare==(["6/21/2022"]*3 if e==5 else []),"Date-only rows")
            stamps=[DT.strptime(v,"%m/%d/%Y %H:%M") for v in vals if ":" in v]
            settings=Counter(r["Time"] for r in rec)
            rows.append(dict(scan=name,first=min(stamps).isoformat(),last=max(stamps).isoformat(),
                             rows=len(rec),date_only=len(bare),
                             settings=";".join(f"{k}:{settings[k]}" for k in sorted(settings))))
        emit("scan_clocks.csv",rows,save)
    scans=read(HERE/"scan_clocks.csv")
    require(len(scans)==13 and all(r["rows"]=="5174" for r in scans),"Scan count")
    sets=[{v.split(":")[0] for v in r["settings"].split(";")} for r in scans]
    require([k for k in range(2,13) if len(set.union(*sets[k-2:k+1]))==1]==list(TAGS),"Stable settings")
    return {k:(DT.fromisoformat(r["first"]),DT.fromisoformat(r["last"])) for k,r in enumerate(scans,1)}


def workbook_check(folder,manifest,observations):
    from openpyxl import load_workbook
    for prefix,sites in [("HOBO",WELLS),("UMES_TDR",TDR)]:
        book=load_workbook(source(folder,manifest,prefix),read_only=True,data_only=True)
        try:
            if sites==TDR:
                master=list(book["irrigation_umes_vwc_csv"].iter_rows(max_row=1400,values_only=True))
            for site in sites:
                key=site if site in WELLS else site+"_VWC"
                rows=list(book[key].iter_rows(max_row=1400,values_only=True))
                for r in observations:
                    if r["station"]!=site:
                        continue
                    p=r["cell"]
                    v=rows[int(p[1:])-1]
                    measured=float(r["value"])
                    if site in WELLS:
                        require(p[0]=="P" and v[2]==DT.fromisoformat(r["clock"]) and v[15]==measured,
                                site+" "+p)
                    else:
                        q=r["raw_cell"]
                        m=master[int(q[1:])-1]
                        t=DT(m[3],1,1)+TD(days=m[4]-1,hours=m[5]//100,minutes=m[5]%100)
                        require(p[0]=="B" and v[0]==m[0]==DT.fromisoformat(r["clock"])
                                and v[1]==m[ord(q[0])-65]==measured and t==DT.fromisoformat(r["logger_clock"]),
                                site+" "+p)
        finally:
            book.close()
    print("Both original workbook hashes and 3,054 record values and clocks checked.")


def summarize(windows,obs,offset=0):
    out={}
    for k,(a,b) in windows.items():
        lo=(a+TD(minutes=offset)).isoformat()
        hi=(b+TD(minutes=offset+1)).isoformat()
        row={}
        for site in WELLS:
            points=[r for r in obs if r["station"]==site and lo<=r["clock"]<hi]
            row[site]=median(float(r["value"]) for r in points) if points else None
            if k==8 and not offset:
                expected=(3,6) if site=="WMD4" else (0,5 if site=="WMD1" else 6)
                require((sum(bool(r["flag"]) for r in points),len(points))==expected,site+" flags")
        for clock in ("clock","logger_clock"):
            vals=[median(float(r["value"]) for r in obs if r["station"]==site and lo<=r[clock]<hi)
                  for site in TDR]
            row["tdr_workbook" if clock=="clock" else "tdr_logger"]=median(vals)
        out[k]=row
    return out


def check_prior(study,medians,offsets):
    old=read(study/"hydro/epoch_summary.csv")
    for e,r in enumerate(old,1):
        require(e in medians and r["epoch"]==SCAN(e),"Prior epoch")
        for key,col in zip(NAMES,[s+"_level_m_amsl" for s in WELLS]+
                           ["vwc_5cm_workbook_clock","vwc_5cm_logger_clock"],strict=True):
            require(medians[e][key]==(float(r[col]) if r[col] else None),key+" median")
    require(len(old)==13,"Prior comparison count")
    old=[r for r in read(study/"hydro_link/clock_bounds.csv") if r["base"]=="t08" and r["other"]=="t10"
         and r["site"] in [*WELLS,"TDR_med"]]
    require(len(old)==6,"Prior bound count")
    for r in old:
        k=("tdr_"+r["clock"].split("_")[0]) if r["site"]=="TDR_med" else r["site"]
        values=[d[10][k]-d[8][k] for d in offsets]
        require(min(values)==float(r["min_scenario"]) and max(values)==float(r["max_scenario"]),k+" offsets")
    print("Matched 13 archived hydrological summaries and six offset ranges.")


def main(a):
    if a.study:
        extract(a.study,a.capture)
    manifest={r["name"]:r for r in read(HERE/"provenance.csv")}
    windows=scan_windows(a.raw or (a.study/"data/raw" if a.study else None),manifest,a.capture)
    obs=read(HERE/"observations.csv")
    require(Counter(r["station"] for r in obs)==dict(zip(WELLS+TDR,[474,476,476,476,384,384,384])),
            "Unexpected record count")
    if a.original:
        workbook_check(a.original,manifest,obs)
    med=summarize(windows,obs)
    offsets=[summarize({k:windows[k] for k in (8,10)},obs,m) for m in (-30,0,30)]
    if a.study:
        check_prior(a.study,med,offsets)
    rows=[]
    tex=(HERE/"timeline.tex").read_text(encoding="utf-8")
    for k,phase in TAGS.items():
        x,y=k-1,k+1
        row=dict(label=SCAN(k),phase=phase)
        for prefix,e in [("earlier",x),("later",y)]:
            start,end=windows[e]
            row[prefix]=SCAN(e)
            row[prefix+"_first"]=start.isoformat(timespec="minutes")
            row[prefix+"_last"]=end.isoformat(timespec="minutes")
            require(f"{SCAN(e)}: {start:%d %H:%M}--{end:%H:%M}" in tex,"Table time "+SCAN(e))
        require(phase.capitalize() in tex,"Table phase")
        for key in NAMES:
            u,v=med[x][key],med[y][key]
            row["delta_"+key+("_m" if key in WELLS else "_m3_m3")]=(
                f"{v-u:.6f}" if u is not None and v is not None else "")
        rows.append(row)
    emit("timeline.csv",rows,a.capture)
    print("Seven window records and table stamps checked; no electrical outcomes read.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("raw","study","original"):
        p.add_argument("--"+name,type=Path)
    p.add_argument("--capture",action="store_true")
    cfg=p.parse_args()
    if cfg.capture and not cfg.study:
        p.error("--capture requires --study")
    main(cfg)
