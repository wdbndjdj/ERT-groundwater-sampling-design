"""Shared constants, non-destructive writers and file checks for Maryland coverage."""
from __future__ import annotations
import os, sys
sys.dont_write_bytecode=True
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS",
          "BLIS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"):
    os.environ[k]="1"
import csv,hashlib,json
from io import StringIO
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent
SOURCE=HERE.parents[1]/"ert_stage2"
PLAN="1c0b75447e8759851bce811b6b1ffad9bec629137e0ef5bf42089ddb31e61095"
WINDOWS=(3,4,5,9,10,11,12)
POPS={"common":WINDOWS,"endpoint03":(3,),"endpoint09":(9,)}
TREATMENTS=("full","near","uniform","stratified","electrode")
DRAWS=512
CANDIDATES=2048
MAX_TRIES=1_048_576
NAMES=("x","z","x2","z2","xz","log_shorter","log_longer","log1p_midpoint","log_span","log_cancel")
SIZES=(1,1,DRAWS,DRAWS,DRAWS)
POLICIES=("fixed","scaled")
METRICS=("mdae","mae","p90")


def require(ok,msg):
    if not ok:
        raise ValueError(msg)


def sha(b):
    return hashlib.sha256(b).hexdigest()


def file_hash(p):
    return sha(p.read_bytes())


def text_hash(p):
    return sha(p.read_bytes().replace(b"\r\n",b"\n"))


def keyhash(keys):
    return sha(("\n".join(keys)+"\n").encode())


def seed(pop,k,stream):
    return np.random.Generator(np.random.PCG64(np.random.SeedSequence([20261216,204,list(POPS).index(pop),k,stream])))


def validate_plan():
    require(text_hash(HERE/"DESIGN.md")==PLAN,"Changed design")


def write_bytes(path,b):
    with path.open("xb") as f:f.write(b)
    require(path.read_bytes()==b,"Round trip "+path.name)
    return sha(b)


def dump(path,rows):
    buf=StringIO(newline="")
    w=csv.DictWriter(buf,list(rows[0]),lineterminator="\n")
    w.writeheader();w.writerows(rows)
    return write_bytes(path,buf.getvalue().encode("utf-8"))


def js(path,obj):
    return write_bytes(path,(json.dumps(obj,sort_keys=True,indent=2,allow_nan=False)+"\n").encode("utf-8"))


def save(path,**kw):
    require(all(np.asarray(z).dtype.kind!="O" for z in kw.values()),"Object archive prohibited")
    with path.open("xb") as f:np.savez_compressed(f,**kw)
    with np.load(path,allow_pickle=False) as d:
        require(set(d.files)==set(kw),"Archive keys")
        for k,v in kw.items():
            require(np.array_equal(d[k],v,equal_nan=np.asarray(v).dtype.kind=="f"),"Archive readback "+k)
    return file_hash(path)


def load_np(path):
    with np.load(path,allow_pickle=False) as f:return {k:f[k] for k in f.files}


def reads(path):
    with path.open(encoding="utf-8-sig",newline="") as f:return list(csv.DictReader(f))


def artifacts(dir_,name="manifest.json"):
    validate_plan()
    z=json.loads((dir_/name).read_bytes())
    require(z["plan"]==PLAN,"Wrong plan")
    for k,h in z["files"].items():
        file=dir_/k
        got=file_hash(file) if file.suffix==".npz" else text_hash(file)
        require(h==got,"Changed file "+str(file))
    return z


def batches():
    off=0
    for name,n in zip(TREATMENTS,SIZES):
        yield name,slice(off,off+n)
        off+=n
