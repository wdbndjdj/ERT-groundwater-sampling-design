"""Lossless, offline import of the published Cape Cod F626 survey extracts.

Usage after running fetch_cape.py: python import_cape.py
Uses only Python 3.10+ standard library. No inversion, modelling, regression
or filtering. Input files must have the checksums recorded in fetch_cape.py.
"""
from argparse import ArgumentParser
from collections import Counter
from datetime import datetime, timedelta
from hashlib import sha256
from pathlib import Path
import csv
import io
import json
import math
import re
from zipfile import ZipFile

from biff8_read import worksheet
from fetch_cape import ROOT, DOI, REQUIRED, FILES, checked_read

if not __debug__:
    raise RuntimeError("Do not use -O: integrity assertions must be enabled.")


def write_csv(dest, header, rows):
    with dest.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def write_json(dest, obj):
    dest.write_text(json.dumps(obj, ensure_ascii=False, indent=2, allow_nan=False)+"\n", encoding="utf-8")


def well(i):
    return (i-1)//24 + 1


def canonical(abmn):
    a,b,m,n = abmn
    return tuple(sorted((tuple(sorted((a,b))), tuple(sorted((m,n))))))


def polarity(abmn):
    a,b,m,n = abmn
    return (1 if a < b else -1)*(1 if m < n else -1)


def geometric_factor(abmn, xyz):
    # Unit resistivity half-space, insulating flat ground. Positive z is depth.
    def g(i,j):
        x,y,z = xyz[i]
        xx,yy,zz = xyz[j]
        return (1/math.dist((x,y,z),(xx,yy,zz)) + 1/math.dist((x,y,z),(xx,yy,-zz)))/(4*math.pi)
    a,b,m,n = abmn
    return g(a,m)-g(a,n)-g(b,m)+g(b,n)


def site_geometry(geo, dest):
    e = geo.read("elecposi.txt").decode("ascii").splitlines()
    assert int(e[0]) == 96 and e[1].split() == ["Elec#", "X","Y","Z"]
    xyz = {int(line.split()[0]): tuple(map(float, line.split()[1:])) for line in e[2:] if line.strip()}
    assert set(xyz) == set(range(1,97)) and len(set(xyz.values())) == 96
    for wid, xy in enumerate(((0,5),(14,5),(7,0),(7,10)),1):
        assert {pos for i,pos in xyz.items() if well(i)==wid} == {(*xy,z) for z in range(7,31)}
    write_csv(dest/"electrodes.csv", ["electrode_id","well_id","x_m","y_m","depth_m"],
              ((i, well(i), *xyz[i]) for i in sorted(xyz)))
    lines = geo.read("irisseq.txt").decode("ascii").splitlines()
    assert lines[0].split() == ["A","B","M","N"]
    return xyz, [tuple(map(int, s.split())) for s in lines[1:] if s.strip()]


def survey_id(member):
    filename = Path(member).name
    if filename.startswith("background"):
        label = filename.removeprefix("background").removesuffix(".xls").replace("-","_")
        dates = tuple("2002-"+d[:2]+"-"+d[2:] for d in label.split("_"))
        return "bg"+label, *dates, None
    day, mon, j = re.fullmatch(r"3Dbatch_(\d+)(July|Aug)_(\d+)\.xls", filename).groups()
    date = datetime(2002, 7 if mon=="July" else 8, int(day))
    return "t"+date.strftime("%m%d")+"_"+j, date.date().isoformat(), date.date().isoformat(), int(j)


def tabulate_geometry(dest, xyz, qs):
    keys = list(map(canonical, qs))
    counts = Counter(keys)
    identifiers = {k: i for i,k in enumerate(sorted(counts),1)}
    assert len(set(qs)) == 6300 and len(identifiers) == 3144
    assert Counter(counts.values()) == {2:2736, 4:360, 6:48}
    assert all(len(set(q)) == 4 and set(q) <= set(xyz) for q in qs)
    geo = [geometric_factor(q,xyz) for q in qs]
    assert all(0 < abs(x) < 1 for x in geo)
    rows, block_rows = [], []
    for start in range(0,7200,1200):
        block = start//1200+1
        sub = qs[start:start+1200]
        by_q = {q:r for r,q in enumerate(sub, start+1)}
        assert len(by_q)==1200
        bw = sorted({well(i) for q in sub for i in q})
        assert len(bw)==2
        block_rows.append((block,*bw,start+1,start+1200))
        for in_block,q in enumerate(sub,1):
            i = start+in_block
            rk = by_q[q[2:]+q[:2]]
            k = keys[i-1]
            wset = "+".join(map(str, sorted({well(j) for j in q})))
            typ = "cross" if "+" in wset else "single"
            orient = 1 if tuple(sorted(q[:2])) == k[0] else -1
            rows.append((i,block,in_block,*q,wset,identifiers[k],polarity(q),orient,
                         rk,min(i,rk),counts[k],typ,*k[0],*k[1],geo[i-1]))
    assert all(rows[row[11]-1][11] == row[0] for row in rows)
    assert len({row[12] for row in rows}) == 3600
    write_csv(dest/"geometry.csv",
              ["row_id","block_id","row_in_block","A","B","M","N","well_set","key_id","polarity",
               "direction","reciprocal_row_id","pair_id","multiplicity","well_type","key_a","key_b",
               "key_m","key_n","halfspace_g_per_m"], rows)
    write_csv(dest/"blocks.csv", ["block_id","well_first","well_second","first_row","last_row"], block_rows)
    return geo


def import_ert(source, geo, dest):
    xyz, protocol = site_geometry(geo,dest)
    files = sorted(n for n in source.namelist() if n.startswith("ER_data_files/")
                   and n.endswith(".xls") and not n.endswith("/alldata.xls"))
    assert len(files)==34
    # The author's composite book is a check on row order, not another survey.
    wide = worksheet(source.read("ER_data_files/alldata.xls"))
    assert len(wide) == 7201 and len(wide[0]) == 31
    composite = {v:[r[j] for r in wide[1:]] for j,v in enumerate(wide[0]) if j>=5}
    qs = [tuple(map(int,row[1:5])) for row in wide[1:]]
    assert len(protocol)==1200 and protocol==qs[:1200]
    g = tabulate_geometry(dest,xyz,qs)
    raw, scans, by_block = {}, [], []
    files.sort(key=lambda nm:survey_id(nm)[0])
    for order,name in enumerate(files,1):
        sid, start, end, rank = survey_id(name)
        binary = source.read(name)
        t = worksheet(binary)
        assert len(t)==7201 and t[0][0]==7200 and len(t[0])==10
        assert all(t[0][j] is None for j in (2,4,5,6,7,8,9))
        header_time, header_note = t[0][1], t[0][3]
        snapshot_stamp = ""
        if header_time:
            day, hh, mm = re.fullmatch(r"\s*\(\s*(\d+)\s+July\s+(\d{2})(\d{2})(?:\s+AC)?\s*\)\s*",header_time).groups()
            d = datetime(2002,7,int(day),int(hh),int(mm))
            assert d.date().isoformat()==start
            snapshot_stamp = d.isoformat(timespec="minutes")
        values = []
        for i,row in enumerate(t[1:]):
            assert row[0] == i%1200+1 == wide[i+1][0] and row[1:9:2] == [1]*4
            assert tuple(row[2:9:2])==qs[i] and math.isfinite(row[-1])
            values.append(row[-1])
        assert sid not in raw
        raw[sid]=values
        matching = [tag for tag,col in composite.items() if col==values]
        assert len(matching)<=1
        cross_tag = matching[0] if matching else None
        if cross_tag is not None:
            assert (cross_tag==15 and sid=="bg0711_0715") or sid=="t07"+str(cross_tag).replace(".","_")
        mismatches = [int(x*y<0) for x,y in zip(values,g)]
        blocks = [values[j:j+1200] for j in range(0,len(values),1200)]
        repeated_blocks = []
        for b,v in enumerate(blocks,1):
            eq = [j for j,other in enumerate(blocks,1) if b!=j and other==v]
            repeated_blocks += [(b,j) for j in eq if b<j]
            by_block.append((sid,b,sum(mismatches[(b-1)*1200:b*1200]),v.count(0),
                             ",".join(map(str,eq))))
        scans.append((sid,order,"background" if sid.startswith("bg") else "monitor",
                      start,end,rank,name,sha256(binary).hexdigest(),cross_tag,
                      len(values),sum(x<0 for x in values),values.count(0),sum(mismatches),
                      ";".join(f"{a}={b}" for a,b in repeated_blocks),
                      header_time,snapshot_stamp,header_note))
    assert len({s[8] for s in scans if s[8] is not None})==len(composite)==26
    assert len(raw)==34 and len({tuple(v) for v in raw.values()})==34
    write_csv(dest/"resistance.csv", ["row_id",*raw], ((i,*r) for i,r in enumerate(zip(*raw.values()),1)))
    write_csv(dest/"surveys.csv",
              ["survey_id","order_index","type","file_date_from","file_date_to","suffix","zip_member",
               "member_sha256","alldata_label","n_rows","n_negative","n_zero","n_sign_mismatch","equal_blocks",
               "B1_verbatim","header_datetime","D1_verbatim"], scans)
    write_csv(dest/"survey_blocks.csv",
              ["survey_id","block_id","n_sign_mismatch","n_zero","same_values_as_block"], by_block)
    with (dest/"resistance.csv").open(encoding="utf-8",newline="") as f:
        records = csv.reader(f)
        assert next(records)==["row_id",*raw]
        for i,row in enumerate(records,1):
            assert int(row[0])==i
            assert [float(v) for v in row[1:]]==[v[i-1] for v in raw.values()]
        assert i==7200
    return {"surveys":len(raw),"monitoring":32,"background":2,"rows_per_survey":7200,
            "resistances":len(raw)*7200,"directed_configurations":len(set(qs)),
            "keys":len(set(map(canonical,qs))),"reciprocal_pairs_per_survey":3600,
            "distinct_dipoles":len({p for q in qs for p in canonical(q)}),
            "composite_columns_matched":len(composite),"n_sign_mismatch":sum(x[12] for x in scans),
            "n_zero":sum(x[11] for x in scans),
            "surveys_with_identical_blocks":[x[0] for x in scans if x[13]],
            "surveys_with_B1_clock":sum(bool(x[15]) for x in scans)}


def import_water(source, dest):
    # Match the chart's units directly; entries in 'data' are specific conductance,
    # not dissolved tracer mass concentrations. Cached Excel formula values only.
    assert source.count("SpC, in uS/cm".encode("utf-16le"))==2
    t = worksheet(source,2)
    assert len(t)==233
    assert t[1][:6]==["MO","DY","HR","MIN","HOURS","DAYS"]
    assert t[1][21:]==["OUTLET","E","F","SAMPLES?"]
    header = [n if j>=21 else "mls_"+n for j,n in enumerate(t[1]) if 6<=j<24]
    assert len(set(header))==18
    write_csv(dest/"water_channels.csv",["channel","source_column","source_label","depth_m","unit"],
              ((hdr,chr(65+j),t[1][j],t[0][j],"uS/cm") for j,hdr in enumerate(header,6)))
    start = datetime(2002,7,16,8,8)
    rows = []
    zeroes = Counter()
    missing = Counter()
    for rownum, rec in enumerate(t[2:],3):
        assert all(int(a)==a for a in rec[:4])
        stamp = datetime(2002,*map(int,rec[:4]))
        if rec[4] is not None:
            zeroes[stamp-timedelta(hours=rec[4])] += 1
            assert abs(rec[4]/24-rec[5]) < 1e-10
        out = []
        for j,r in enumerate(rec[6:24]):
            if r is None or r=="NaN":
                missing[header[j]]+=1
                r=None
            else:
                assert math.isfinite(r)
            out.append(r)
        rows.append((rownum,stamp.isoformat(timespec="minutes"),(stamp-start).total_seconds()/3600,
                     rec[4],rec[5],rec[24],*out))
    assert zeroes==Counter({start:222})
    assert all(r[1]<s[1] for r,s in zip(rows,rows[1:]))
    write_csv(dest/"water.csv",["source_row","nominal_datetime","elapsed_h","workbook_hours",
                                 "workbook_days","sample_id",*header],rows)
    return {"water_times":len(rows),"water_ports":15,"other_water_channels":3,
            "valid_cached_elapsed_times":sum(zeroes.values()),"water_missing_by_column":dict(missing),
            "nominal_zero":start.isoformat(timespec="minutes")}


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--raw",type=Path,default=ROOT/"raw")
    cli.add_argument("--output",type=Path,default=ROOT/"derived")
    args = cli.parse_args()
    dest=args.output
    dest.mkdir(exist_ok=True,parents=True)
    report = {"data_doi":DOI,"input_sha256":{n:FILES[n][2] for n in REQUIRED}}
    with ZipFile(io.BytesIO(checked_read(args.raw/"geometry.zip"))) as geo, \
         ZipFile(io.BytesIO(checked_read(args.raw/"ER_data_files.zip"))) as er:
        assert geo.testzip() is None and er.testzip() is None
        report.update(import_ert(er,geo,dest))
    report.update(import_water(checked_read(args.raw/"MLSdata2002.xls"),dest))
    experiment = json.loads((ROOT/"site_metadata.json").read_text(encoding="utf-8"))
    assert experiment["injection_start_nominal"]==report["nominal_zero"]
    write_json(dest/"experiment.json",experiment)
    export_names = ("electrodes.csv","geometry.csv","blocks.csv","surveys.csv","survey_blocks.csv",
                    "resistance.csv","water.csv","water_channels.csv","experiment.json")
    report["output_sha256"]={n:sha256((dest/n).read_bytes()).hexdigest() for n in export_names}
    write_json(dest/"audit.json",report)
    print(json.dumps(report,indent=2))


if __name__ == "__main__":
    main()
