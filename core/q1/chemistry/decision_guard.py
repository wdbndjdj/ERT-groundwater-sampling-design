"""Validate the pre-comparison commitments (LF normalized for text files)."""
from hashlib import sha256
from io import StringIO
import csv
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[1]/"ert_stage2"
BASE = HERE.parent/"baselines"
DECISION = "e8988cdf062cc7b2599b9e2a7f3a63b9d6520b4f05ae16a453cae9b4f5a58161"
CONTRASTS = ((1,11),(8,11),(1,12))
MODELS = ("base","well","smooth","background","informed")
EXPECTED = {f"t{a:02d}_t{b:02d}":(a,b) for a,b in CONTRASTS}


def check(ok,why):
    if not ok:
        raise ValueError(why)


def lf(path):
    return path.read_bytes().replace(b"\r\n",b"\n")


def digest(path):
    return sha256(lf(path)).hexdigest()


def protocol(src,base):
    check(digest(HERE/"decision.json")==DECISION,"Decision file altered")
    for k,h in json.loads((HERE/"decision.json").read_bytes())["sha256_lf"].items():
        if k.startswith("../../ert_stage2/"):
            p=src/k.removeprefix("../../ert_stage2/")
        elif k.startswith("../baselines/"):
            p=base/k.removeprefix("../baselines/")
        else:
            p=HERE/k
        check(digest(p)==h,"Changed fixed input: "+k)


def csv_data(rows):
    f=StringIO(newline="")
    w=csv.DictWriter(f,list(rows[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    return f.getvalue().encode()


def json_data(data):
    return (json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+"\n").encode()


def emit(path,data,verify=False):
    if not verify:
        path.parent.mkdir(parents=True,exist_ok=True)
        with path.open("xb") as f:
            f.write(data)
    check(lf(path)==data,"Reconstruction mismatch: "+str(path))
    return sha256(data).hexdigest()
