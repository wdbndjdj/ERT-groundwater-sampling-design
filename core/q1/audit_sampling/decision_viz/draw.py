"""Redraw from values.csv: python draw.py [--out DIRECTORY] [--preview]

To reconstruct values.csv from the three source aggregate tables instead:
    python draw.py --rebuild PATH_TO_AUDIT_SAMPLING --out DIRECTORY
Standard Python 3.10+ and Matplotlib (tested 3.10.9). No individual measurements.
"""
from pathlib import Path
import argparse
import csv
import hashlib
import json
import os
from fractions import Fraction as F

os.environ.setdefault("SOURCE_DATE_EPOCH", "1797379200")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

BASE = Path(__file__).resolve().parent
SOURCES = {
    "budget/results/exact_means.csv": "3e9bd0f7d6dc95c6c76cc69445022b5e9131d7ee8ef648bb33cd5cc69140e7db",
    "endpoint/results/summary.csv": "ec7af19c5e928278621a19300102b9987ef7a9ec21992da1b0a1ee2eb314b044",
    "endpoint/results/loss.json": "6a0e8ed25489bce3bca4d5e4961cdeede72c400f0ad817625cd4ed093c1f46ac",
}
CLOCKS = ("hold", "before_d", "through_d")
POINTS = ("both_usable", "crossover", "one_usable")
POOLS = ("K_four", "all_13")
LINES = ("upper_and_Z", "persistence_13")
INK = "#172E3B"
DARK = "#3C5362"
SLATE = "#687B88"
GRID = "#DCE4E7"
ORANGE = "#BF521E"
BLUE = "#28649C"
TEAL = "#007967"
PURPLE = "#6E4884"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def require(ok, text):
    if not ok:
        raise ValueError(text)


def read(path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))


def row(panel, series, condition, q, y):
    return dict(panel=panel, series=series, condition=condition, decision_dates=15,
                target_ports_selected=2, q="" if q is None else format(float(q),".12g"),
                q_exact="" if q is None else str(q),
                mean_shortfall_uS_per_cm=format(float(y),".12g"), shortfall_exact=str(y))


def rebuild(root):
    for p, h in SOURCES.items():
        require(sha(root/p) == h, "Unrecognized aggregate table: "+p)
    budget = {(r["clock"],r["policy"]):r for r in read(root/"budget/results/exact_means.csv")}
    endpoints = {r["model"]:r for r in read(root/"endpoint/results/summary.csv")}
    loss = json.loads((root/"endpoint/results/loss.json").read_bytes())
    output = []
    for pool, n in zip(POOLS, ("4","13")):
        keys = [("none","fixed"+n),("strict","feedback"+n),("close","feedback"+n)]
        for tag,key in zip(CLOCKS,keys):
            a = budget[key]
            require(a["visits"]=="15" and a["only_pair_feedback"]=="1", "Feedback information")
            y = F(a["regret"])
            require(y == F(a["oracle"]) - F(a["utility"]), "Panel a shortfall")
            output.append(row("a",pool,tag,None,y))
    # q=0 persistence is shared by the two aggregate audits. Recover the
    # other endpoints from exact rational contrasts, not rounded chart text.
    q0 = F(loss["q_star"])
    equal = F(loss["equal_shortfall"])
    p0 = F(budget["day_d","full_day13"]["regret"])
    u0 = p0 - F(loss["intercept"])
    require(0 < q0 < 1 and loss["daily_Z_upper_equal"], "Daily Z equivalence")
    for series, y0, models in ((LINES[0],u0,("upper","Z")), (LINES[1],p0,("persistence",))):
        y1 = (equal - (1-q0)*y0)/q0
        for m in models:
            rec = endpoints[m]
            require(rec["n_days"]=="15" and abs(F(rec["max_regret"])-y0)<F("1e-9")
                    and abs(F(rec["mean_regret"])-y1)<F("1e-9"), "Endpoint check "+m)
        for tag,q,y in zip(POINTS,(F(0),q0,F(1)),(y0,equal,y1)):
            output.append(row("b",series,tag,q,y))
    require(F(loss["at_one"]) == F(output[-1]["shortfall_exact"])-
            F(output[-4]["shortfall_exact"]), "Endpoint contrast")
    return output


def validate(table):
    k = {(r["series"],r["condition"]):r for r in table}
    target = {(p,c) for p in POOLS for c in CLOCKS} | {(l,s) for l in LINES for s in POINTS}
    require(set(k) == target and len(table) == len(target), "Point coverage")
    for (name,tag), r in k.items():
        q = F(r["q_exact"]) if r["q_exact"] else None
        y = F(r["shortfall_exact"])
        panel = "a" if name in POOLS else "b"
        require(r == {f:str(v) for f,v in row(panel,name,tag,q,y).items()} and
                (q is None) == (panel=="a") and y>0, "Point metadata")
    a = {pool:[F(k[pool,tag]["shortfall_exact"]) for tag in CLOCKS] for pool in POOLS}
    b = {line:[(F(k[line,tag]["q_exact"]),F(k[line,tag]["shortfall_exact"]))
                for tag in POINTS] for line in LINES}
    q0,y0 = b[LINES[0]][1]
    require(0 < q0 < 1, "Crossover domain")
    for first,interior,last in b.values():
        require(first[0]==0 and last[0]==1 and interior==(q0,y0) and
                (1-q0)*first[1]+q0*last[1] == y0, "Interpolation and common crossing")
    require(b[LINES[0]][0][1]>b[LINES[1]][0][1] and b[LINES[0]][2][1]<b[LINES[1]][2][1],
            "Crossover direction")
    return a,b


def draw(table, out, preview):
    a_data,b_data = validate(table)
    plt.rcParams.update({"pdf.fonttype":42,"ps.fonttype":42,"font.family":"DejaVu Sans",
        "font.size":8.1,"axes.labelsize":7.9,"legend.fontsize":7.4,"xtick.labelsize":7.15,
        "ytick.labelsize":7.15,"text.color":INK,"axes.labelcolor":INK,"axes.edgecolor":SLATE,
        "ytick.color":DARK,"xtick.color":DARK,"axes.spines.top":False,"axes.spines.right":False,
        "axes.linewidth":.65,"axes.axisbelow":True,"legend.frameon":False,
        "mathtext.fontset":"dejavusans","savefig.pad_inches":0,"ytick.major.width":.55,
        "xtick.major.width":.55,"ytick.major.size":2.5,"xtick.major.size":2.5,
        "grid.color":GRID,"grid.linewidth":.5,"legend.borderpad":.1,"legend.handletextpad":.5,
        "legend.columnspacing":1.25,"axes.labelpad":4,"pdf.compression":6,
        "path.simplify":False,"figure.dpi":150})
    fig = plt.figure(figsize=(160/25.4,84/25.4),facecolor="white")
    a = fig.add_axes([.094,.187,.377,.557])
    b = fig.add_axes([.590,.187,.385,.557])
    for left,heading,note in (
        (.011,"(a)  Feedback from two depths","Two ports per visit, starting with a random pair"),
        (.517,"(b)  Loss of one sample","Hypothetical probability, not an observed rate")):
        fig.text(left,.970,heading,ha="left",va="top",fontsize=8.7,weight="bold")
        fig.text(left,.902,note,ha="left",va="top",fontsize=7.15,color=DARK)
    for ax in (a,b):
        ax.grid(axis="y")
        ax.set_ylabel("Mean shortfall (µS cm$^{-1}$)")
    a.set(xlim=(-.38,2.38),ylim=(42,171),yticks=[50,75,100,125,150])
    a.set_xticks(range(3),["Hold pair",r"Before $d$",r"Through $d$"])
    a.set_xlabel(r"Past samples used on decision day $d$")
    knockout = dict(boxstyle="square,pad=0.065",fc="white",ec="none")
    marks = []
    for pool, color, marker, lab in ((POOLS[0],ORANGE,"D","K: four ports"),
                                      (POOLS[1],BLUE,"s","All 13 ports")):
        vals = [float(v) for v in a_data[pool]]
        a.plot([0,2.25],[vals[0],vals[0]],lw=.75,color=color,ls=(0,(3.6,2.6)),zorder=2)
        a.plot(range(3),vals,lw=0,marker=marker,ms=5.45,mew=.55,mec="white",color=color,zorder=4)
        for x,y in enumerate(vals):
            offset = -6 if x and y < vals[0] else 6
            a.annotate(f"{y:.2f}",(x,y),xytext=(0,offset),textcoords="offset points",
                       ha="center",va="top" if offset<0 else "bottom",color=color,fontsize=7.15,
                       bbox=knockout)
        marks.append(Line2D([],[],color=color,marker=marker,ms=4.7,ls="none",label=lab))
    a.legend(handles=marks,ncols=2,loc="lower center",bbox_to_anchor=(.48,1.040),
             borderaxespad=0.,handlelength=.90,columnspacing=1.55)
    b.set(xlim=(0,1),ylim=(25,75),yticks=[30,40,50,60,70])
    b.set_xticks([0,.2,.4,.6,.8,1],["0","0.2","0.4","0.6","0.8","1"])
    b.set_xlabel(r"Probability of losing exactly one sample, $q$")
    q0,y0 = map(float,b_data[LINES[0]][1])
    b.vlines(q0,25,y0,color=SLATE,lw=.8,linestyle=(0,(2.2,2.2)),zorder=2)
    lines = []
    for series,color,style,lab in ((LINES[0],TEAL,"-","Upper pair / Z"),
                                     (LINES[1],PURPLE,(0,(4,2)),"13-port persistence")):
        ys = [float(b_data[series][i][1]) for i in (0,2)]
        line, = b.plot([0,1],ys,color=color,ls=style,lw=1.6,label=lab,solid_capstyle="butt",zorder=3)
        lines.append(line)
        for x,y in enumerate(ys):
            off = 5 if (series==LINES[0]) == (x==0) else -5
            b.annotate(f"{y:.2f}",(x,y),xytext=(2 if x==0 else -2,off),textcoords="offset points",
                       va="bottom" if off>0 else "top",ha="left" if x==0 else "right",
                       fontsize=7.15,color=color,bbox=knockout)
    b.plot(q0,y0,marker="o",ms=5.1,ls="none",mec="white",mew=.65,color=INK,zorder=5)
    b.text(q0+.045,35.5,f"$q^*$ ≈ {q0:.3f}",ha="left",va="center",fontsize=7.6,color=INK)
    b.legend(handles=lines,ncols=2,loc="lower center",bbox_to_anchor=(.47,1.040),
             borderaxespad=0.,handlelength=1.58,columnspacing=1.08,fontsize=7.1)
    path = out/"decision_viz.pdf"
    fig.savefig(path,metadata={"Title":"Two-depth feedback and loss of one sample",
                              "Creator":"Matplotlib","Author":None},facecolor="white")
    if preview:
        fig.savefig(out/"preview.png",dpi=220,facecolor="white")
    plt.close(fig)
    print(path,sha(path))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rebuild",type=Path,help="Source audit_sampling directory")
    parser.add_argument("--out",type=Path,default=BASE)
    parser.add_argument("--preview",action="store_true")
    args = parser.parse_args()
    out = args.out.resolve()
    out.mkdir(exist_ok=True,parents=True)
    if args.rebuild:
        points = rebuild(args.rebuild.resolve())
        file = out/"values.csv"
        with file.open("w",encoding="utf-8",newline="") as f:
            w = csv.DictWriter(f,fieldnames=list(points[0]),lineterminator="\n")
            w.writeheader()
            w.writerows(points)
    else:
        file = BASE/"values.csv"
    print(file,sha(file))
    draw(read(file),out,args.preview)


if __name__=="__main__":
    main()
