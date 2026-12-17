"""Rebuild the independent UMES bromide labels; no electrical response is read for scoring.

Requires Python >=3.10 and openpyxl. All paths in outputs are relocatable. Chemical
targets are generated without accepting any model scores. See README.md for sources.

Release variant: --sanitized accepts only the two metadata-redacted workbook
digests and the slim catalogue below. The default still expects originals.
"""
from __future__ import annotations
import argparse
import csv
from datetime import datetime
from hashlib import md5, sha256
from io import StringIO
import json
import math
from pathlib import Path
import zipfile

from openpyxl import load_workbook

HERE = Path(__file__).resolve().parent
DOI = "10.15482/USDA.ADC/28849928.v1"
ROSTER = "b716ced0d5ffd89c16f41f5eeadfb9b0db3a3a385aaa7068fb103b0237d40733"
WELLS = "Lysimeter and well locations.xlsx"
BR = "conc_data_by_depth.xlsx"
ELECTRODES = "ERI Electrode position.csv"
MAP = "UMES_sprinkler_site_map_FINAL_11.16.2022.jpg"
SCANS = [f"t{i:02d}.csv" for i in range(1,16)]
SITES = tuple(f"MP{i}" for i in range(1,16))
DEPTHS = (0.91,1.22,1.52,1.83,2.13,2.44,2.74,3.05)
MDL = 0.18
D6 = lambda x: f"{x:.6f}"
ISO = lambda t: t.isoformat(sep=" ", timespec="minutes")
PHASE_IDS = ("MP1","MP2","MP3","MP6","MP9")
SLIM_CATALOGUE = "5935f40d4b0f325b06ad72f239b3459dd62f6c0949864e097cbf56e7f88635f9"
# The first hash in each tuple is the file we actually check in release mode.
# The second is the *archived source reference*, used only to reconstruct the
# original source_manifest.csv in the locked, unchanged analysis.
RELEASE_BOOKS = {
    WELLS: ("0ad113551848da6f571372f3d59593563149c49cc4b6626357a077f47afbb619",
            "6a506967b5e6aa44718059c2b5ac290dcd43b1fe65d86656e01874ef8a16b704"),
    BR: ("331f83902ad2a5498aa4f8152b56bf2d86db28f3338cce4233e08ea92f8e0094",
         "a100b33bb4bbed3d12c4cfe5c137ced71a4be424b411e13dcc504f31cabc19e3"),
}


def check(truth, message):
    if not truth:
        raise ValueError(message)


def csv_bytes(rows):
    buf = StringIO(newline="")
    w = csv.DictWriter(buf, list(rows[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    return buf.getvalue().encode("utf-8")


def verify(raw,sanitized=False):
    catalog = (raw / "article_v1.json").read_bytes()
    if sanitized:
        check(sha256(catalog).hexdigest()==SLIM_CATALOGUE,"Expected the pinned slim v1 catalogue")
        print("SANITIZED RELEASE: verified slim catalogue SHA256 =",SLIM_CATALOGUE)
        print("source_manifest.csv describes original sources. Both XLSX originals are references,"
              " NOT verified as original bytes in this mode.")
    meta = json.loads(catalog)
    folders = meta["folder_structure"]
    roster = sorted((f["id"], f["name"], f["size"], f["computed_md5"], folders[str(f["id"])])
                    for f in meta["files"])
    digest = sha256(json.dumps(roster, ensure_ascii=False, separators=(",", ":")).encode()).hexdigest()
    check(digest == ROSTER and meta["doi"] == DOI and meta["license"]["name"] == "CC0",
          "Expected Ag Data Commons v1 (366-file CC0 inventory)")
    check({f[1] for f in roster if f[-1] == "Tracer data"} ==
          {WELLS, BR, "tracer notes.txt"}, "Unexpected tracer inventory")
    names = {BR,WELLS,ELECTRODES,MAP,"tracer notes.txt","3D tl ERI.txt",*SCANS}
    result = []
    for fid,name,size,h,folder in roster:
        if name not in names:
            continue
        data = (raw / name).read_bytes()
        actual = sha256(data).hexdigest()
        if sanitized and name in RELEASE_BOOKS:
            expected,reference = RELEASE_BOOKS[name]
            check(actual==expected,"Sanitized workbook hash mismatch: " + name)
            print(f"Verified sanitized {name}: {len(data)} bytes, SHA256={actual}; "
                  f"original reference SHA256={reference}")
        else:
            check(len(data) == size and md5(data,usedforsecurity=False).hexdigest() == h,
                  "Source hash mismatch: " + name)
            reference = actual
        result.append(dict(file_id=fid,source=name,folder=folder,bytes=size,md5=h,
                           sha256=reference,url=f"https://ndownloader.figshare.com/files/{fid}"))
    check(len(result) == len(names), "Insufficient or ambiguous inputs")
    return result


def stations(raw):
    with (raw/ELECTRODES).open(encoding="utf-8-sig", newline="") as f:
        elec = {i:complex(float(r["x"]),float(r["y"])) for i,r in enumerate(csv.DictReader(f),1)}
    check(len(set(elec.values())) == len(elec) == 96, "Electrodes")
    offset = complex(min(q.real for q in elec.values()),min(q.imag for q in elec.values()))
    wb = load_workbook(raw / WELLS, read_only=True)
    check(wb.sheetnames == ["TracerWellLocationUMES"], "Station table")
    values = list(wb.active.values)
    wb.close()
    mp = {id_:complex(x,y) for x,y,id_,_ in values[1:]}
    check(len(mp) == len(values)-1 == 23 and set(SITES) <= set(mp), "Station keys")
    rows = []
    for i,s in enumerate((*SITES,"Injection")):
        p = mp[s]
        e = min(elec, key=lambda k: abs(elec[k]-p))
        rows.append(dict(mp_id=s,well_sheet_row=next(j for j,r in enumerate(values,1) if r[2]==s),
                         row_to_ditch=i//3+1 if i<15 else "",column_east_to_west=i%3+1 if i<15 else "",
                         easting_m=p.real,northing_m=p.imag,x_m=D6((p-offset).real),y_m=D6((p-offset).imag),
                         distance_to_injection_m=D6(abs(p-mp["Injection"])),nearest_electrode_id=e,
                         nearest_electrode_horizontal_m=D6(abs(p-elec[e]))))
    return mp,elec,rows


def center(z):
    return sum(z)/len(z)


def fit(pix, geo):
    # North-up is fixed by symbols in both diagrams. One scale, no rotation or shear.
    p,q = center(pix),center(geo)
    scale = sum(((x-p).conjugate()*(y-q)).real for x,y in zip(pix,geo))/sum(abs(x-p)**2 for x in pix)
    return scale,q-scale*p


def register(mp):
    with (HERE / "digitized.csv").open(encoding="utf-8-sig",newline="") as f:
        digitized = list(csv.DictReader(f))
    panel = []
    peak,labels = {},{}
    xy = lambda r: complex(int(r["u_px"]),-int(r["v_px"]))
    target = [mp[s] for s in SITES]
    for fig in ("3.7a","3.2"):
        sel = [r for r in digitized if r["figure"]==fig]
        sym = [r for r in sel if r["marker"]!="injection"]
        red, = [r for r in sel if r["marker"]=="injection"]
        z = [xy(r) for r in sym]
        check(len(sym)==len(target)==15,"Figure count")
        # Unlabelled matching by RMS size and centering; no classified symbols,
        # concentration values or injection position used to infer this permutation.
        ratio = math.sqrt(sum(abs(v-center(target))**2 for v in target)/
                          sum(abs(v-center(z))**2 for v in z))
        first = [center(target) + ratio*(v-center(z)) for v in z]
        matched = [min(SITES,key=lambda s:abs(mp[s]-p)) for p in first]
        check(set(matched)==set(SITES), "Unlabelled shape matching is not bijective")
        g = [mp[s] for s in matched]
        a,b = fit(z,g)
        print(f"Fig {fig}: scale {a:.7f} m/px; "
              f"max fitted MP residual {max(abs(x*a+b-y) for x,y in zip(z,g)):.4f} m; "
              f"injection symbol residual {abs(xy(red)*a+b-mp['Injection']):.4f} m")
        for i,(r,s) in enumerate(zip(sym+[red],matched+["Injection"])):
            approx = a*xy(r)+b
            diff = approx-mp[s]
            if s != "Injection":
                ai,bi = fit(z[:i]+z[i+1:],g[:i]+g[i+1:])
                test = ai*xy(r)+bi
                gap = min(abs(test-mp[k]) for k in SITES if k!=s)-abs(test-mp[s])
                check(gap>0 and abs(test-mp[s])<0.1, "Unstable leave-one-marker-out match")
                if fig=="3.7a":
                    labels[s] = int(r["marker"]=="detected")
                    if labels[s]:
                        peak[s] = (int(r["published_mls"]),r["reported_peak_mg_L"])
            panel.append(dict(figure=fig,u_px=r["u_px"],v_px=r["v_px"],marker=r["marker"],
                              inferred_id=s,published_mls=r["published_mls"],peak_mg_L=r["reported_peak_mg_L"],
                              fit_used=int(s!="Injection"),m_per_pixel=f"{a:.9f}",
                              delta_e_m=D6(diff.real),delta_n_m=D6(diff.imag),residual_m=D6(abs(diff)),
                              loo_error_m=D6(abs(test-mp[s])) if s!="Injection" else "",
                              loo_nearest_margin_m=D6(gap) if s!="Injection" else ""))
    check({s:v[0] for s,v in peak.items()} == dict(zip(PHASE_IDS,range(1,6))),"Figure labels changed")
    return panel,labels,peak


def samples(raw,mp,elec):
    with zipfile.ZipFile(raw / BR) as z:
        check(not any(k.startswith(("xl/externalLinks","xl/comments","xl/pivot")) for k in z.namelist()),
              "Additional concentration metadata to review")
    wb = load_workbook(raw/BR,read_only=True)
    check(wb.sheetnames==["Sheet1"] and wb.active.sheet_state=="visible", "Workbook shape")
    values = list(wb.active.values)
    wb.close()
    check(values[0]==("ID","Easting","Northing","Depth","Concentration") and len(values)==46,
          "Unexpected concentration fields")
    rows,positives = [],{s:{} for s in PHASE_IDS}
    for i,(s,x,y,d,c) in enumerate(values[1:]):
        depth = -float(d)
        check((s,depth)==(PHASE_IDS[i%5],(0.,*DEPTHS)[i//5]),"Row order changed")
        p = complex(x,y)
        nearest = min(SITES,key=lambda q:abs(mp[q]-p))
        e = min(elec,key=lambda q:abs(elec[q]-p))
        check(abs(mp[nearest]-p)<0.001 and nearest==("MP4" if s=="MP6" else s), "Station conflict changed")
        check(c>=0 and (c==0 or (c>MDL and depth>0)), "Concentration range changed")
        if c>MDL:
            positives[s][depth] = float(c)
        status = "exclude_surface" if depth==0 else "unknown_zero" if c==0 else "reported_positive"
        rows.append(dict(workbook_row=i+2,raw_id=s,raw_easting=x,raw_northing=y,raw_depth_m=d,
                         depth_m=f"{abs(depth):.2f}",raw_mg_L=c,status=status,mdl_mg_L=MDL,
                         nearest_station=nearest,nearest_distance_m=D6(abs(mp[nearest]-p)),
                         id_distance_m=D6(abs(mp[s]-p)),id_conflict=int(s!=nearest),
                         raw_nearest_electrode=e,raw_electrode_horizontal_m=D6(abs(p-elec[e])),
                         sample_time="not_in_table",background_mg_L="",event_minus_background_mg_L=""))
    check(sum(len(v) for v in positives.values())==20,"Positive count")
    return rows,positives


def targets(site,labels,peak,positives):
    out,summary = [],[]
    for r in site[:-1]:
        s = r["mp_id"]
        source = "MP6" if s=="MP4" else "" if s=="MP6" else s
        primary,alternate = labels[s],int(source in positives)
        conflict = s in ("MP4","MP6")
        out.append(dict(mp_id=s,row_to_ditch=r["row_to_ditch"],column_east_to_west=r["column_east_to_west"],
                        x_m=r["x_m"],y_m=r["y_m"],distance_to_injection_m=r["distance_to_injection_m"],
                        detected_map=primary,detected_xy=alternate,detected_agreed="" if conflict else primary,
                        raw_profile_map=s if primary else "",raw_profile_xy=source if alternate else "",
                        positive_archive_only=int(s in positives) if not conflict and s in positives else "",
                        marker_mls=peak[s][0] if primary else ""))
        if primary:
            d = positives[s]
            summary.append(dict(mls=peak[s][0],map_mp=s,raw_id=s,xy_mp="MP4" if s=="MP6" else s,
                                n_positive=len(d),depths_m=";".join(f"{k:.2f}" for k in d),
                                fig_peak_mg_L=peak[s][1],sheet_peak_mg_L=max(d.values()),
                                sheet_minus_figure_mg_L=f"{max(d.values())-float(peak[s][1]):.2f}",
                                sheet_peak_depth_m=max(d,key=d.get),paper_peak_depth_m=1.83 if peak[s][0]<3 else 1.22))
    check(sum(r["detected_map"] for r in out)==sum(r["detected_xy"] for r in out)==5,"Map totals")
    return out,summary


def clocks(raw):
    rows = []
    for name in SCANS:
        with (raw/name).open(encoding="utf-8-sig", newline="") as f:
            rec = csv.reader(f)
            names = [k.strip() for k in next(rec)]
            col = names.index("Date") if "Date" in names else None
            stamps = [r[col].strip() if col is not None and col<len(r) else "" for r in rec if r]
        date_only = [t for t in stamps if t and ":" not in t]
        parsed = [datetime.strptime(t,"%m/%d/%Y %H:%M") for t in stamps if ":" in t]
        check(date_only == (["6/21/2022"]*3 if name=="t05.csv" else []), "Unexpected date-only stamps")
        check(len(stamps)==5174 and len(parsed)+len(date_only)==(0 if name=="t15.csv" else 5174), "Scan clock availability")
        rows.append(dict(scan=name[:3],rows=len(stamps),timed=len(parsed),date_only=len(date_only),
                         first=ISO(min(parsed)) if parsed else "",
                         last=ISO(max(parsed)) if parsed else "",
                         june22_am=int(bool(parsed) and all(t.date().isoformat()=="2022-06-22" and t.hour<12 for t in parsed)),
                         synchronized="not_identifiable"))
    return rows


def findraw():
    return next((p/"data"/"raw" for p in HERE.parents if (p/"data"/"raw"/BR).is_file()),
                HERE.parents[1]/"ert_stage2"/"data"/"raw")


def run(raw,out,verify_only=False,sanitized=False):
    files = {"source_manifest.csv":verify(raw,sanitized)}
    mp,e,files["site_grid.csv"] = stations(raw)
    files["figure_alignment.csv"],labels,peaks = register(mp)
    files["tracer_rows.csv"],positive = samples(raw,mp,e)
    files["chem_targets.csv"],files["peak_crosswalk.csv"] = targets(files["site_grid.csv"],labels,peaks,positive)
    files["scan_dates.csv"] = clocks(raw)
    payload = {k:csv_bytes(v) for k,v in files.items()}
    lock = dict(
        data_doi=DOI,thesis_doi="10.7282/t3-6s06-9467",article_doi="10.1016/j.jhydrol.2024.132313",
        digitized_sha256=sha256((HERE/"digitized.csv").read_bytes().replace(b"\r\n",b"\n")).hexdigest(),
        depths_m=DEPTHS,mdl_mg_L=MDL,strict_positive=">0.18",primary_mapping="map",
        alternative_mapping="xy",conflict_pair=["MP4","MP6"],primary_aggregation="mean",
        auxiliary_aggregation="max",primary_rows=[2,3],higher_score_means="greater support for a detection",
        no_model_scores_used=True,sha256={k:sha256(v).hexdigest() for k,v in payload.items()})
    payload["chem_lock.json"] = (json.dumps(lock,sort_keys=True,indent=2)+"\n").encode()
    if not verify_only:
        out.mkdir(parents=True,exist_ok=True)
    for k,b in payload.items():
        if not verify_only:
            (out/k).write_bytes(b)
        check((out/k).read_bytes().replace(b"\r\n",b"\n")==b, "Table mismatch: "+k)
    print("Checked:",len(payload),"files; 15 stations, 5 detected, 10 not detected by report; "
          "20 positive entries, 20 unspecified below-surface zeros; no pre/post pairs")
    print("chem_lock.json SHA256 =",sha256(payload["chem_lock.json"]).hexdigest())


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--raw",type=Path,default=findraw())
    p.add_argument("--out",type=Path,default=HERE/"tables")
    p.add_argument("--check",action="store_true",help="Read-only comparison with regenerated tables")
    p.add_argument("--sanitized",action="store_true",help="Use pinned metadata-redacted release inputs, not original XLSX bytes")
    a=p.parse_args()
    run(a.raw,a.out,a.check,a.sanitized)
