"""Verify four supplementary plots; optionally redraw them in a NEW directory.

python -B si.py PACKAGE RUN                 # finished run; check only
python -B si.py PACKAGE RUN --redraw NEW    # reassemble from run summaries
python -B si.py PACKAGE --redraw NEW        # public tables only; no observations
"""
import argparse
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

PIN = "1a7413744f5a15528e59f882259bc15b90b5096420f04faecf7f609021876cdb"
# This PDF is not distributed with the numerical package. Its plot table is.
DECISION = "43bbc88b279c375689dfde583ca2835e23c8ed84a29b6faa23ec47ba6314b5c8"
VIS = "q1/audit_nonlinear/visual/"
VIZ = "q1/audit_sampling/decision_viz/"
TANK = "q1/external_lab/tank/"
REF = "tank_reproduction/reference/"
CSV = "risk controls held_lines spatial_ec timeline embedded_ec".split()
PLOTS = ("SI_nonlinear_stress.pdf", "SI_probe_budget.pdf")


def need(ok, message):
    if not ok:
        raise ValueError(message)


def digest(file):
    with file.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def index(path):
    pairs = [line.split("  ", 1) for line in path.read_text(encoding="utf8").splitlines()]
    data = {name:h for h,name in pairs}
    need(data and len(data) == len(pairs), "empty or duplicate index")
    return data


def checked(root, files, name):
    p = root / name
    need(p.resolve() == p and p.is_file() and digest(p) == files[name], "missing/changed: "+name)
    return p


def private_inputs():
    for name in ("field/phases", "field/dates", "simulation/fine/ideal", "simulation/fine/paired"):
        yield "study/q1/decision/"+name+".csv"
    for name in ("budget/results/exact_means.csv", "endpoint/results/summary.csv", "endpoint/results/loss.json"):
        yield "study/q1/audit_sampling/"+name
    tank = "tank_private/"+TANK
    for base in ("comparison", "acquisition/same_keys", "acquisition/new_support"):
        for table in ("decomposition","periods","lines","bins"):
            yield tank+base+"/"+table+".csv"
        yield tank+("fluid" if base=="comparison" else base)+"/spatial_summary.csv"
    for base in ("fluid", "acquisition/fluid"):
        yield tank+base+"/embedded_channels.csv"


def main(a):
    pkg = a.package.resolve(strict=True)
    run = a.run.resolve(strict=True) if a.run else None
    out = a.redraw.resolve() if a.redraw else None
    need(digest(pkg/"MANIFEST.sha256") == PIN, "different numerical release")
    archive = index(pkg/"MANIFEST.sha256")
    need(run or (out and not a.components), "provide RUN or --redraw NEW")
    if out:
        need(not out.is_relative_to(pkg) and not (run and out.is_relative_to(run)), "write outside inputs")
        out.mkdir(parents=True, exist_ok=False)

    def stage(root, files, src, dst):
        f = checked(root,files,src)
        if out:
            target = out/dst
            target.parent.mkdir(parents=True, exist_ok=True)
            with target.open("xb") as w:
                w.write(f.read_bytes())
            need(digest(target) == files[src], "staged copy differs")

    scripts = [VIS+"figures.py", VIS+"plot_data.py", VIZ+"draw.py",
               "tank_reproduction/src/"+TANK+"si_assets.py", "tank_reproduction/src/"+TANK+"bounded.py"]
    for name in scripts:
        stage(pkg,archive,name,name.removeprefix("tank_reproduction/src/"))
    expected = {VIS+"reproduced/"+p:archive[VIS+"final/"+p] for p in PLOTS}
    expected[VIZ+"reproduced/decision_viz.pdf"] = DECISION
    expected[TANK+"si/tank_check.pdf"] = archive[REF+"tank_check.pdf"]
    tables = {TANK+"si/"+n+".csv":archive[REF+n+".csv"] for n in CSV}
    tables.update({VIS+"reproduced/"+n+"_data.csv":archive[VIS+"final/"+n+"_data.csv"]
                   for n in ("field","screen","body")})
    tables[VIZ+"reproduced/values.csv"] = archive[VIZ+"values.csv"]
    if run:
        tree = index(run/"REPLAY.sha256")
        if a.components:
            print("COMPONENTS ONLY: no claim of a completed run", flush=True)
        else:
            need((run/"COMPLETE.json").is_file(), "not a finished run: missing COMPLETE.json")
            marker = json.loads((run/"COMPLETE.json").read_bytes())
            need(marker["input_manifest"] == PIN and marker["replay_tree"] == digest(run/"REPLAY.sha256")
                 and marker["replay_files"] == len(tree), "completion marker")
            log = checked(run,tree,"logs/steps.jsonl")
            need(marker["log_hash"] == digest(log), "ledger hash")
            rows = [json.loads(s) for s in log.read_bytes().splitlines()]
            labels = {r["step"] for r in rows}
            need(len(rows)==len(labels) and {"tank","tank_check","nonlinear_art","decision_art"}<=labels
                 and all(type(r["exit"]) is int and r["exit"]==0 for r in rows), "ledger steps")
            print("SI steps present in",len(rows),"successful records; use reproduce.py check for full validation")
        for name in ("q1/protocols/06_nonlinear.md","q1/publish/art.py"):
            stage(pkg,archive,name,name)
        for name in private_inputs():
            stage(run,tree,name,name.split("/",1)[1])
        for name,h in {**tables,**expected}.items():
            key = ("tank_private/" if name.startswith(TANK) else "study/")+name
            checked(run,tree,key)
            need(tree[key] == h,"reference differs: "+key)
            if name in expected:
                print("RUN",h,key)
    else:
        for n in CSV:
            stage(pkg,archive,REF+n+".csv",TANK+"data/"+n+".csv")
        for n in ("field","screen","body"):
            path = VIS+"final/"+n+"_data.csv"
            stage(pkg,archive,path,path)
        stage(pkg,archive,VIS+"render_tables.py",VIS+"render_tables.py")
        stage(pkg,archive,VIZ+"values.csv",VIZ+"values.csv")
    if not out:
        return

    env = os.environ.copy()
    for k in ("PYTHONHOME","PYTHONPATH","PYTHONOPTIMIZE"):
        env.pop(k,None)
    env.update(PYTHONDONTWRITEBYTECODE="1",SOURCE_DATE_EPOCH="1797379200",MPLCONFIGDIR=str(out/"mpl"),
               TEMP=str(out),TMP=str(out),TMPDIR=str(out),OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1")
    def call(folder,*args):
        subprocess.run([sys.executable,"-B","-X","utf8",*args],cwd=out/folder,env=env,check=True)
    if run:
        call(TANK,"si_assets.py")
        call(VIS,"figures.py")
        call(VIZ,"draw.py","--rebuild","..","--out","reproduced")
    else:
        call(TANK,"-c","import si_assets as a; a.OUT.mkdir(); "
             "a.graphic([a.get(a.HERE/'data'/(n+'.csv')) for n in "+repr(CSV)+"])")
        call(VIS,"-c","from render_tables import HERE,read,numeric,field_figure,nonlinear_figure; "
             "o=HERE/'reproduced'; o.mkdir(); t=lambda n:numeric(read(HERE/'final'/(n+'_data.csv'))); "
             "field_figure(o,t('field')); nonlinear_figure(o,t('screen'),t('body'))")
        call(VIZ,"draw.py","--out","reproduced")
    for name,h in {**(tables if run else {}),**expected}.items():
        need(digest(out/name)==h,"redraw differs: "+name)
        if name in expected:
            print("REDRAW",h,name)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    cli.add_argument("package",type=Path)
    cli.add_argument("run",nargs="?",type=Path)
    cli.add_argument("--redraw",type=Path,metavar="NEW")
    cli.add_argument("--components",action="store_true",help="explicitly inspect an indexed partial reconstruction only")
    try:
        main(cli.parse_args())
    except (ValueError, OSError, KeyError, subprocess.CalledProcessError) as exc:
        sys.exit("SI check failed: "+str(exc))
