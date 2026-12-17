"""Plot the two precomputed Cape Cod timing contrasts. No raw records required."""
from __future__ import annotations
import argparse
import csv
import hashlib
import io
import json
from fractions import Fraction
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt

HERE = Path(__file__).resolve().parent
LAGS = (0, 6, 12, 18, 24, 36, 48)
WATER = ("latest_day", "latest_sample")
MODELS = ("K", "Z", "ZK", "F", "Smooth")
ELEC = ("current", "previous", "first")
SHA_WATER = "053205210587f8a7bcfa03931bd3dcdeb475c26fd4c56cb77f060c88e2a366ce"
SHA_ELEC = "c7aac100a149b6ff97598b9f28dfbc46bed4c15c64c87e92e352591332e6b4ef"
WIDTH_MM, HEIGHT_MM = 160, 77
XMAX = 250
COLS = ("#006EAA", "#B74B0C", "#00745D")
SYMS = ("o", "s", "^")
INK, GRAY = "#172631", "#384B57"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def rows(path, key, expected_hash):
    payload = path.read_bytes()
    digest = hashlib.sha256(payload).hexdigest()
    require(digest == expected_hash, f"{path.name}: SHA-256 differs from the verified aggregate")
    data = list(csv.DictReader(io.StringIO(payload.decode("utf-8-sig")), strict=True))
    index = {r[key]: r for r in data}
    require(len(index) == len(data), f"duplicate {key}")
    return index, digest


def read_data(a, b):
    water, aw = rows(a, "policy", SHA_WATER)
    electric, be = rows(b, "model", SHA_ELEC)
    left = []
    missing = []
    for lag in LAGS:
        points = []
        for policy in WATER:
            name = f"{policy}_lag{lag}"
            rec = water.get(name)
            if rec is None:
                missing.append(name)
                points.append(None)
                continue
            require(int(rec["scores"]) == 15, "unexpected water denominator")
            points.append(Fraction(rec["mean_shortfall_exact"]))
        left.append(points)
    require(missing == ["latest_sample_lag18", "latest_sample_lag36"], "unexpected missing cells")
    require(set(electric) == set(MODELS), "unexpected model roster")
    right = []
    for model in MODELS:
        rec = electric[model]
        require(int(rec["n_dates"]) == 14, "unexpected electrical denominator")
        right.append([Fraction(rec[k]) for k in ELEC])
    for row in left + right:
        require(all(v is None or 0 <= v <= XMAX for v in row), "out-of-scale input")
    return (left, right), {
        "water": {"sha256": aw, "aggregate_rows": len(water), "target_dates": 15,
                  "lags_h": list(LAGS), "series": list(WATER), "absent_not_interpolated": missing},
        "electrical": {"sha256": be, "aggregate_rows": len(electric), "common_dates": 14,
                       "models": list(MODELS), "series": list(ELEC)},
    }


def label(v):
    return "–" if v is None else f"{float(v):.2f}"


def plot(panel_data, out, preview):
    mpl.rcdefaults()
    mpl.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 8.25,
        "pdf.fonttype": 42, "pdf.use14corefonts": False,
        "text.usetex": False, "axes.unicode_minus": True,
        "pdf.compression": 6, "savefig.facecolor": "white",
    })
    w, h = WIDTH_MM * 72 / 25.4, HEIGHT_MM * 72 / 25.4
    fig = plt.figure(figsize=(w/72, h/72), dpi=144, facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0,w), ylim=(h,0))
    ax.axis("off")
    notes = []

    def txt(x,y,s,sz=8.25,al="center",weight="normal",colour=INK):
        notes.append(ax.text(x,y,s,ha=al,va="center",fontsize=sz,fontweight=weight,
                             color=colour,linespacing=1.05,zorder=5))
    def line(x,y,u,v,colour="#DCE2E5",lw=.45):
        ax.plot([x,u],[y,v],color=colour,linewidth=lw,solid_capstyle="butt",zorder=1)
    def point(x,y,i):
        ax.plot(x,y,marker=SYMS[i],markersize=(5.1,4.7,5.6)[i],
                markerfacecolor=COLS[i],markeredgecolor="white",markeredgewidth=.35,
                linestyle="none",zorder=4)

    top, bot = 51.0, 199.0
    for k, matrix in enumerate(panel_data):
        if k == 0:
            x0,x1,lo,hi = 2.5,202.7,23.2,118.2
            xp = (144.6,184.1)
            keys = ("Latest\ndate", "Single\nprofile")
            title, n, stub = "Water profiles", "15 dates", "Lag\n(h)"
            names = [str(v) for v in LAGS]
            dy = (-3.2,3.2)
        else:
            x0,x1,lo,hi = 215.0,w-2.5,251.0,346.0
            xp = (369.0,402.3,435.3)
            keys = ("Current", "Prior", "First")
            title,n,stub = "Electrical surveys","14 shared dates","Model"
            names = MODELS
            dy = (-6.1,0.0,6.1)
        txt(x0,8.5,"ab"[k],10.5,"left","bold")
        txt(x0+11.2,8.5,title,9.7,"left","bold")
        txt(x1,8.5,n,8.5,"right","bold",GRAY)
        line(x0,18,x1,18,"#6B7F89",.65)
        txt((x0+lo-3)/2,34.0,stub,8)
        txt((lo+hi)/2,34.0,"Mean shortfall\n(µS cm⁻¹)",8.4)
        for i,(xx,key) in enumerate(zip(xp,keys)):
            point(xx,24.8,i)
            txt(xx,39.4 if k==0 else 36.8,key,8.05,weight="normal")
        span=(bot-top)/len(matrix)
        for r in range(len(matrix)+1):
            yy=top+span*r
            edge=r in (0,len(matrix))
            line(x0,yy,x1,yy,"#97A8B0" if edge else "#DAE1E4",.58 if edge else .42)
        for t in range(0,XMAX+1,50):
            xx = lo+(hi-lo)*t/XMAX
            line(xx,top,xx,bot,"#9DADB5" if t==0 else "#D8E1E6",.55 if t==0 else .38)
            line(xx,bot,xx,bot+2.5,"#768791",.55)
            if t%100 == 0 or t==XMAX:
                txt(xx,bot+9,str(t),8,colour=GRAY)
        for r,(name,values) in enumerate(zip(names,matrix)):
            yy = top+span*(r+.5)
            txt((x0+lo-3)/2,yy,name,8.4 if k else 8.55)
            for i,(value,xx) in enumerate(zip(values,xp)):
                if value is None:
                    txt(xx,yy,label(value),8.2,colour=GRAY)
                    continue
                point(lo+(hi-lo)*float(value)/XMAX,yy+dy[i],i)
                txt(xx+13.2,yy,label(value),8.05,"right")
    fig.canvas.draw()
    renderer=fig.canvas.get_renderer()
    boxes=[(obj.get_text(),obj.get_window_extent(renderer)) for obj in notes]
    for i,(name,box) in enumerate(boxes):
        require(box.x0>0 and box.y0>0 and box.x1<fig.bbox.x1 and box.y1<fig.bbox.y1,
                f"clipped text: {name}")
        for other,bb in boxes[i+1:]:
            require(not box.overlaps(bb), f"overlapping labels: {name}; {other}")
    fig.savefig(out,format="pdf",metadata={
        "Creator": "Matplotlib", "CreationDate":None, "ModDate":None,
        "Title": "Cape Cod sampling: timing of water profiles and electrical surveys",
    })
    if preview is not None:
        fig.savefig(preview,dpi=260,format="png")
    plt.close(fig)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--water",type=Path,default=HERE/"chronology2.csv")
    p.add_argument("--electrical",type=Path,default=HERE/"summary.csv")
    p.add_argument("--out",type=Path,default=HERE/"clock_comparison.pdf")
    p.add_argument("--preview",type=Path,help="Optional PNG, separate from the vector PDF.")
    p.add_argument("--report",type=Path,help="Optional machine-readable input and result audit.")
    args=p.parse_args()
    outputs=[f.resolve() for f in (args.out,args.preview,args.report) if f is not None]
    require(len(set(outputs))==len(outputs) and not set(outputs).intersection(
        {args.water.resolve(),args.electrical.resolve()}), "input/output path collision")
    values,report=read_data(args.water,args.electrical)
    plot(values,args.out,args.preview)
    report["pdf"]={"sha256":hashlib.sha256(args.out.read_bytes()).hexdigest(),
                   "dimensions_mm":[WIDTH_MM,HEIGHT_MM],"matplotlib":mpl.__version__,
                   "font":"DejaVu Sans","mean_shortfall_units":"µS cm⁻¹"}
    for key,panel in zip(("water","electrical"),values):
        report[key]["labels"]=[[label(v) for v in row] for row in panel]
        report[key]["points"]=sum(v is not None for row in panel for v in row)
    if args.report:
        args.report.write_text(json.dumps(report,ensure_ascii=False,indent=2)+"\n",
                               encoding="utf-8",newline="\n")
    print("PASS: water",report["water"]["points"],"points; electrical",
          report["electrical"]["points"],"points; PDF SHA-256",report["pdf"]["sha256"])


if __name__=="__main__":
    main()

