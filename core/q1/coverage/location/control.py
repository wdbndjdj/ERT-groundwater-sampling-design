"""Shared parameters of the equal-budget exercise. Do not modify the parent experiment."""
from __future__ import annotations
import sys
from pathlib import Path
sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from shared import (np,POPS,WINDOWS,POLICIES,METRICS,SOURCE,require,sha,text_hash,file_hash,load_np,save,
                    dump,js,keyhash,reads,artifacts,PLAN as PARENT_PLAN)
from run import SEAL,check_seal
from scipy.linalg import block_diag,helmert
import json

PLAN="187e43f19eb71713a260de3557f0c3d44b70f41313f748cb0e2f2b09f939bde3"
GRID=728
KNOWN=728
BASE=729
MODELS=("B","K","F","Fplus")
STATUS=("T","N_fixed","N_scaled")


def lock():
    require(text_hash(HERE/"PLAN.md")==PLAN,"Location decision record changed")


def check_folder(path):
    lock()
    obj=json.loads((path/"manifest.json").read_bytes())
    require(obj["plan"]==PLAN and obj["coverage_frozen"]==SEAL,"Bad parent seal")
    for f,h in obj["files"].items():
        fn=path/f
        require(h==(file_hash(fn) if fn.suffix==".npz" else text_hash(fn)),"Changed "+str(fn))
    for f,h in obj["code"].items():
        require(h==text_hash(HERE/f),"Changed code "+f)
    return obj


def dataset_name(pop,e,k):
    return f"{pop}_t{e:02d}_k{k}.npz"


def base_features(g,tr,te):
    q=g["abmn"]
    active,rev=np.unique(q[tr],return_inverse=True)
    require(not np.isin(q[te],active).any(),"Electrode leakage")
    inc=np.zeros((len(tr),len(active)))
    inc[np.arange(len(tr))[:,None],rev.reshape(-1,4)]=.25
    E=inc@helmert(len(active)).T
    O=g["order"]-g["order"][tr].mean(0)
    Z=np.column_stack((g["physical"][:,:2],O))
    X=np.column_stack((Z[tr],E))
    P=block_diag(g["prior"][:2,:2],3*np.eye(5),1.2*np.eye(E.shape[1]))
    return X,Z[te],P


def split_for(d,j,status):
    tag="outer" if j==0 else f"inner{j}"
    a=d[tag+"_T"];b=d[tag+"_N"];val=d[tag+"_V"]
    return (a if status==0 else b),val,(len(b)/len(a) if status==2 else 1.)


def decide(loss,index):
    """Loss axis 0:728=F grid; 728=known; 729=B."""
    avg=loss.mean(axis=0)
    rankF=avg[:GRID].copy()
    rankPlus=rankF.copy()
    rankPlus[index]=avg[KNOWN]
    details=[]
    for z in (rankF,rankPlus):
        q=np.argsort(z,kind="stable")[:2]
        details.append((int(q[0]),int(q[1]),z[q[0]],z[q[1]],
                        int(np.sum(z-z[q[0]]<=1e-10))))
    slot,plus=(int(v[0]) for v in details)
    return [BASE,KNOWN,slot,(KNOWN if plus==index else plus)],np.asarray(details)
