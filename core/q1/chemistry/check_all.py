"""Read-only end-to-end checks, with an optional fresh refit in a private scratch directory."""
from __future__ import annotations
import argparse
from hashlib import sha256
import os
from pathlib import Path
from subprocess import run
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS",
          "VECLIB_MAXIMUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[k]="1"


def call(script,*args):
    run([sys.executable,"-B",str(HERE/script),*map(str,args)],cwd=HERE,check=True)


def same_text(a,b):
    def content(p):
        return sha256(p.read_bytes().replace(b"\r\n",b"\n")).hexdigest()
    if content(a)!=content(b):
        raise ValueError(f"Refit not byte-identical: {b}. Compare numeric differences and package versions.")


def main(args):
    src=args.source.resolve()
    base=args.baselines.resolve()
    opt=("--source",src,"--baselines",base)
    mode=("--sanitized",) if args.sanitized else ()
    call("chem_audit.py","--raw",src/"data/raw","--check",*mode)
    call("test_chemistry.py")
    call("contrast_bounds.py","--check")
    call("fit_intervals.py",*opt,"--check")
    call("compare_intervals.py",*opt,"--check")
    call("validate_transfer.py")
    with TemporaryDirectory(dir=HERE,prefix="replay_") as scratch:
        tmp=Path(scratch)
        call("score_chemistry.py","--distance-only","--out",tmp/"distance")
        for original in (HERE/"distance").glob("*"):
            same_text(original,tmp/"distance"/original.name)
        if args.refit:
            call("fit_intervals.py",*opt,"--out",tmp/"models")
            dirs=("--models",tmp/"models","--out",tmp/"transfer")
            call("compare_intervals.py",*opt,*dirs,"--project")
            call("compare_intervals.py",*opt,*dirs,"--score")
            call("validate_transfer.py",*dirs)
            for sub in ("models","transfer/projection","transfer/scored"):
                for original in (HERE/sub).glob("*.csv"):
                    same_text(original,tmp/sub/original.name)
            print("Fresh refit: all model, projection and scoring CSV files identical after line-ending normalization.")
    print("All chemistry checks passed.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,default=HERE.parents[1]/"ert_stage2")
    p.add_argument("--baselines",type=Path,default=HERE.parent/"baselines")
    p.add_argument("--refit",action="store_true",help="Recompute all fits and check exact CSV replay in the same environment")
    p.add_argument("--sanitized",action="store_true",help="Use pinned metadata-redacted release inputs, not original XLSX bytes")
    main(p.parse_args())
