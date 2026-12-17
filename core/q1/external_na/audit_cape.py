"""Independent checks on exported geometry, survey dates and water clocks.
Run after import_cape.py. Uses CSV/JSON only; no fit or inversion.
"""
import argparse
import csv
import datetime as dt
import hashlib
import json
import math
from pathlib import Path
from collections import Counter, defaultdict

ROOT = Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("Do not run with -O")


def read_rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--derived",type=Path,default=ROOT/"derived")
    d = p.parse_args().derived
    facts = json.loads((d/"audit.json").read_text(encoding="utf-8"))
    for name, digest in facts["output_sha256"].items():
        assert hashlib.sha256((d/name).read_bytes()).hexdigest()==digest, name
    points = read_rows(d/"electrodes.csv")
    coordinates = {int(r["electrode_id"]): tuple(float(r[x]) for x in ("x_m","y_m","depth_m")) for r in points}
    assert len(points)==len(coordinates)==96
    g = read_rows(d/"geometry.csv")
    r = read_rows(d/"resistance.csv")
    s = read_rows(d/"surveys.csv")
    assert len(g)==len(r)==7200 and len(s)==34
    assert all(int(a["row_id"])==int(b["row_id"])==i for i,(a,b) in enumerate(zip(g,r),1))
    q = [tuple(int(row[x]) for x in ("A","B","M","N")) for row in g]
    canonical = defaultdict(list)
    pair_count = Counter()
    for j,rec in enumerate(g):
        i = int(rec["reciprocal_row_id"])-1
        assert q[i]==(q[j][2],q[j][3],q[j][0],q[j][1])
        assert g[i]["key_id"]==rec["key_id"] and g[i]["block_id"]==rec["block_id"]
        assert g[i]["direction"]!=rec["direction"] and g[i]["polarity"]==rec["polarity"]
        assert g[i]["pair_id"]==rec["pair_id"]
        pair_count[int(rec["pair_id"])] += 1
        a,b,m,n = q[j]
        canonical[frozenset((frozenset((a,b)),frozenset((m,n))))].append(j)
        p = int(rec["polarity"])
        assert p*(a-b)*(m-n)>0
        u = int(rec["direction"])
        assert u in (-1,1) and u*(min(m,n)-min(a,b))>0
    assert len(pair_count)==3600 and set(pair_count.values())=={2}
    assert len(canonical)==3144 and len(set(x["key_id"] for x in g))==3144
    per_well = Counter()
    for key, indices in canonical.items():
        assert len({g[j]["key_id"] for j in indices})==1
        assert {int(g[j]["multiplicity"]) for j in indices}=={len(indices)}
        ws = frozenset(coordinates[i][:2] for a in key for i in a)
        per_well[ws] += 1
    assert len(per_well)==10 and all(n==(189 if len(w)==1 else 398) for w,n in per_well.items())
    assert list(r[0])==["row_id"]+[x["survey_id"] for x in s]
    assert [int(x["order_index"]) for x in s]==list(range(1,35))
    for x in s:
        j = x["survey_id"]
        v = [float(b[j]) for b in r]
        assert all(math.isfinite(value) for value in v)
        assert sum(a<0 for a in v)==int(x["n_negative"])
        assert v.count(0)==int(x["n_zero"])
        assert sum(a*float(b["halfspace_g_per_m"])<0 for a,b in zip(v,g))==int(x["n_sign_mismatch"])
        if x["header_datetime"]:
            assert x["header_datetime"].split("T")[0]==x["file_date_from"]==x["file_date_to"]
    assert sum(bool(e["header_datetime"]) for e in s)==15
    assert sum(bool(e["alldata_label"]) for e in s)==26
    assert all(r[i]["t0721_1"]==r[i+1200]["t0721_1"] for i in range(1200))
    assert {e["survey_id"] for e in s if int(e["n_sign_mismatch"])>100}=={"t0721_1","t0723_1"}
    water = read_rows(d/"water.csv")
    channels = read_rows(d/"water_channels.csv")
    assert [e["source_column"] for e in channels]==list("GHIJKLMNOPQRSTUVWX")
    assert channels[6]["channel"]=="mls_O" and float(channels[6]["depth_m"])==16.43
    assert len(water)==231 and len(channels)==18
    t0 = dt.datetime(2002,7,16,8,8)
    n_clock=0
    for i,e in enumerate(water,3):
        assert int(e["source_row"])==i
        stamp = dt.datetime.fromisoformat(e["nominal_datetime"])
        assert stamp-dt.timedelta(hours=float(e["elapsed_h"]))==t0
        if e["workbook_hours"]:
            n_clock+=1
            assert stamp-dt.timedelta(days=float(e["workbook_days"]))==t0
            assert stamp-dt.timedelta(hours=float(e["workbook_hours"]))==t0
    assert n_clock==222
    assert sum(bool(x["OUTLET"]) for x in water)==219
    print("PASS: nine exported files match their digests; 96 electrodes, 7200 rows, 34 surveys, 3144 physical keys.")
    print("PASS: 3600 reciprocal pairs, 15 date-matched survey labels, 26 matching composite columns.")
    print("PASS: 231 water rows, 18 channels, 222 consistent dated hour/day caches.")


if __name__=="__main__":
    main()
