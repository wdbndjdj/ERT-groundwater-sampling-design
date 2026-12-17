"""Optional independent check against the local original workbook; no saved observations."""
import argparse
import csv
import hashlib
from io import BytesIO
from itertools import combinations, permutations
from pathlib import Path
from statistics import mean
import sys
import zipfile
import os
for k in ("MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[k]="1"
sys.dont_write_bytecode=True
import numpy as np
import openpyxl


def get(path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))


def readback(tank,results):
    def require(flag,msg):
        if not flag:
            raise ValueError(msg)
    wells=("W3","W14","W20","W25","W19","W36")
    archive=tank/"3D_tank_well_and_electrode_locations.zip"
    with archive.open("rb") as f:
        require(hashlib.file_digest(f,"sha256").hexdigest()==
                "896feb30a70c912985d317211f7ae4054adc2bf0143fe0ad0f078dbdbe79a554","archive")
    with zipfile.ZipFile(archive) as z:
        source=next(name for name in z.namelist() if "Fluid_Electrical_Conductivity.xlsx" in name)
        sheet=openpyxl.load_workbook(BytesIO(z.read(source)),read_only=True,data_only=True)
        data=list(sheet.active.iter_rows(values_only=True))
        sheet.close()
    at=(8,4,2)
    for k,unit in zip(at,("20 cm above base","10 cm above base","base"),strict=True):
        require(data[0][k].strip()=="EC (uS/cm) "+unit,"EC depth heading")
    selected={row[0]:row for row in data[1:] if row[0] in wells}
    readings={}
    times={}
    for i in range(2,33):
        j=(i-1)*10
        times[i]=round(float(selected[wells[0]][j+1])*3600)
        for w in wells:
            row=selected[w]
            require(row[j]==w and round(row[j+1]*3600)==times[i],"well and time")
            values=[row[j+k] for k in at]
            if all(x is not None and 300<=x<=2000 for x in values):
                readings[i,w]=values
    require(times[2]==0,"baseline time")
    scans=get(tank/"acquisition/scan_audit.csv")
    complete={}
    for row in get(tank/"acquisition/time_support.csv"):
        if not row["endpoint"].startswith("bin_"):
            continue
        b=int(row["endpoint"][4:])
        complete[b]=max(b*12*3600,int(scans[int(row["last_scan"])-1]["last_s"]))
    with np.load(tank/"acquisition/new_support/held_fields.npz",allow_pickle=False) as z:
        fields=z["fields"].reshape(26,4,4,20,12,4)
    cells={r["well"]:(int(float(r["x_m"])*20/4.2926),int(float(r["y_m"])*12/2.4384))
           for r in get(tank/"derived/wells.csv") if r["well"] in wells}
    tuples=list(combinations(range(3),2))
    def weights(v):
        orders=[p for p in permutations(range(3)) if v[p[0]]>=v[p[1]]>=v[p[2]]]
        return tuple(sum(set(pair)==set(p[:2]) for p in orders)/len(orders) for pair in tuples)
    first={}
    records=[]
    for i in range(3,32):
        b=max([0]+[k for k,v in complete.items() if v<=times[i]])
        if b<2 or not all((r,w) in readings for w in wells for r in (2,i,i+1)):
            continue
        for w in wells:
            x,y=cells[w]
            now=[round(value-origin,8) for value,origin in zip(readings[i,w],readings[2,w])]
            next_rise=[max(0.,value-origin) for value,origin in zip(readings[i+1,w],readings[2,w])]
            gaps=[max(next_rise)-max(next_rise[a],next_rise[c]) for a,c in tuples]
            dist=dict(current_water=weights(now), uniform=(1/3,1/3,1/3),
                      upper=(1,0,0),extremes=(0,1,0),lower=(0,0,1))
            for k,label in enumerate(("K","F")):
                scores=[round(sum(float(fields[b,fold,k,x,y,z]) for fold in range(4))/4,8)
                        for z in (1,2,3)]
                dist[label]=weights(scores)
                dist["repeat_"+label]=first.setdefault((w,label),dist[label])
            risk={name:sum(p*g for p,g in zip(prob,gaps)) for name,prob in dist.items()}
            records.append((i,w,b,risk))
    require(len(records)==144 and len(set(v[2] for v in records))==14,"test panel")
    source=get(results/"summary.csv")
    errors=[]
    for row in source:
        if row["panel"]!="primary":
            continue
        keep=[r for r in records if row["phase"]=="all" or
              (r[2]<=6)==(row["phase"]=="injection")]
        bins=sorted(set(x[2] for x in keep))
        if row["weighting"]=="first_per_bin":
            keep=[x for x in keep if x[0]==min(t[0] for t in keep if t[2]==x[2])]
        def average(values,k):
            if row["weighting"]=="bin":
                return mean(mean(r[-1][k] for r in values if r[2]==b) for b in bins)
            return mean(r[-1][k] for r in values)
        if row["rule"].startswith("fixed_"):
            def best(used):
                return min(average(used,k) for k in ("upper","extremes","lower"))
            calc=best(keep) if row["rule"]=="fixed_pooled" else mean(
                best([r for r in keep if r[1]==w]) for w in wells)
        else:
            calc=average(keep,row["rule"])
        errors.append(abs(calc-float(row["shortfall"])))
    require(len(errors)==55 and max(errors)<1e-10,"workbook/aggregate mismatch")
    print("PASS: original workbook and enumeration of admissible orders;",
          len(records),"well-transitions;",len(errors),"means; max |difference| =",max(errors))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--tank",type=Path,required=True)
    p.add_argument("--results",type=Path,required=True)
    opts=p.parse_args()
    readback(opts.tank.resolve(),opts.results.resolve())

