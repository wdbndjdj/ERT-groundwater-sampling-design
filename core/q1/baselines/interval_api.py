"""Diagnostic two-endpoint Maryland fits, with optional pickle-free provenance archive.

Import this module before NumPy to set the same BLAS thread limits as nested.py.
Reading a study does not run any interval or create any output.
"""
from __future__ import annotations
from nested import (HERE, SOURCE, CENTRES, Path, np, json, hashes, load, need, sha,
                    keys_hash, SimpleNamespace)
from smooth_transfer import Protocol, SmoothComparison
from dataclasses import asdict


MODELS = ("base", "well", "smooth", "background", "informed", "matched")
TUNED = ("smooth", "background", "informed")


def load_study(source=SOURCE):
    """Read immutable survey data, signed sensitivity and fixed electrode geometry once."""
    source=Path(source).resolve()
    s=load(source)
    import ertstudy as es
    p=es.load_pairs()
    mesh=es.loadrows("results/mesh_filter.csv")
    g=s.geometry
    need(np.array_equal(g.keys,p.keys) and np.array_equal(g.keys,[r["pair_key"] for r in mesh]),
         "endpoints and PDE rows are not aligned")
    pde=np.array([int(r["kept_pde"])==1 for r in mesh])
    need(np.array_equal(pde,(g.raw!=0).any(axis=1)),"mesh filter differs from signed S")
    for e in CENTRES:
        need(np.array_equal(pde & p.ok[e-1] & p.ok[e+1],s.good[e]),
             "endpoint mask does not reproduce the frozen study")
    edges={a:np.array(es.CFG["block_"+a],float) for a in "xyz"}
    need([len(edges[a]) for a in "xyz"]==[9,9,5],"unexpected block dimensions")
    for v in (s.mean,pde,p.ok,p.settings,*edges.values()):
        v.flags.writeable=False
    inputs=hashes(source)
    inputs["results/mesh_filter.csv"]=sha((source/"results/mesh_filter.csv").read_bytes())
    meta=dict(source_sha256=inputs,signed_matrix_sha256=s.diag["signed_matrix_sha256"],
              code_sha256={f:sha((HERE/f).read_bytes()) for f in
                           ("nested.py","interval_api.py","smooth_transfer.py")},
              protocol=asdict(Protocol()),numpy=s.diag["numpy"],scipy=s.diag["scipy"],
              full_key_order_sha256=keys_hash(g.keys))
    return SimpleNamespace(geometry=g,mean=s.mean,pde=pde,ok=p.ok,settings=p.settings,
                           edges=edges,provenance=meta)


def fit_interval(study, start, end):
    """Nest and refit all six models; endpoints are 1-based survey indices, e.g. 2,4.

    No setting correction, interpolation, per-day normalisation, or chemistry input.
    The fold train, test and inner_indices vectors all index the global key list.
    Only the outer training responses enter each call to fit_outer.
    """
    need(all(isinstance(e,(int,np.integer)) and not isinstance(e,bool) for e in (start,end))
         and 1<=start<end<=13,"use distinct ascending survey indices 1 through 13")
    start,end=int(start),int(end)
    g=study.geometry
    ok=study.pde & study.ok[start] & study.ok[end]
    solver=SmoothComparison(g.raw,g.H,g.U,g.abmn,g.folds,ok,g.order,n_electrodes=96)
    folds={}
    covered=np.zeros(len(ok),int)
    for k in range(1,6):
        s=solver.split(k)
        tr,te=s.train,s.test
        y=study.mean[end,tr]-study.mean[start,tr]
        f=solver.fit_outer(k,y)
        need(np.array_equal(f["test"],te),"outer prediction index mismatch")
        f.update(train=tr,fold=k,train_hash=keys_hash(g.keys[tr]),test_hash=keys_hash(g.keys[te]),
                 inner_indices={int(j):(tr[it],tr[iv]) for j,(it,iv) in s.inner.items()})
        folds[k]=f
        covered[te]+=1
    need(np.array_equal(covered,ok.astype(int)),"outer test coverage mismatch")
    observed=np.full(len(ok),np.nan)
    observed[ok]=study.mean[end,ok]-study.mean[start,ok]
    settings=study.settings[[start,end]]
    groups=[np.unique(q[ok]).tolist() for q in settings]
    settings_differ=len(np.unique(settings[:,ok]))!=1
    meta=dict(**study.provenance,start=start,end=end,eligible_count=int(ok.sum()),
              eligible_sha256=keys_hash(g.keys[ok]),settings=groups,
              different_or_mixed_settings=settings_differ,
              scope="Retrospective diagnostic. Setting differences may confound changes.",
              response="mean(100 ln |R_end|) - mean(100 ln |R_start|), paired directions",
              units="100 delta ln conductivity; no order or electrode terms in physical",
              block_index="(ix*8+iy)*4+iz; left-closed, right-open; 256 = exterior")
    return dict(start=start,end=end,folds=folds,models=MODELS,keys=g.keys,abmn=g.abmn,
                edges=study.edges,strict_fold=g.folds,eligible=ok,observed=observed,
                endpoint_ok=study.ok[[start,end]],pde=study.pde,settings=settings,
                provenance=meta)


def _arrays(r):
    """Flatten the five folds into aligned numeric/Unicode arrays without Python objects."""
    n=len(r["keys"])
    out={k:np.asarray(r[k]) for k in ("keys","abmn","strict_fold","eligible","observed",
                                      "endpoint_ok","pde","settings","start","end","models")}
    out.update({"block_"+a:r["edges"][a] for a in "xyz"})
    out["provenance"]=np.array(json.dumps(r["provenance"],allow_nan=False,sort_keys=True))
    out["fold_ids"]=np.arange(1,6)
    out["tuned_models"]=np.array(TUNED)
    fs=[r["folds"][k] for k in range(1,6)]
    out["physical"]=np.array([[f["physical"][m] for m in MODELS] for f in fs])
    out["selected"]=np.array([[f["selected"][m] for m in TUNED] for f in fs])
    for key in ("lam","n_physical","relative_gradient","iterations","linear_tail"):
        out[key]=np.array([[f["diagnostics"][m][key] for m in MODELS] for f in fs])
    out["predictions"]=np.full((n,len(MODELS)),np.nan)
    for name in ("train_hash","test_hash"):
        out[name]=np.array([f[name] for f in fs])
    for f in fs:
        prefix="fold_"+str(f["fold"])+"_"
        out[prefix+"train"]=f["train"]
        out[prefix+"test"]=f["test"]
        for j,(it,iv) in f["inner_indices"].items():
            out[prefix+f"inner_{j}_train"]=it
            out[prefix+f"inner_{j}_validation"]=iv
        out["predictions"][f["test"]]=np.column_stack([f["predictions"][m] for m in MODELS])
    rows=[dict(outer=f["fold"],**row) for f in fs for row in f["inner"]]
    for key in rows[0]:
        out["inner_"+key]=np.array([row[key] for row in rows])
    need(out["physical"].shape==(5,6,257) and len(rows)==640,"incomplete interval archive")
    need(all(a.dtype.kind!="O" for a in out.values()),"unexpected Python object array")
    return out


def save_interval(result, path):
    """Create a fresh NPZ in an existing caller-selected directory, check it, return SHA-256."""
    path=Path(path).resolve()
    need(path.suffix.lower()==".npz","use .npz filename")
    arrays=_arrays(result)
    with path.open("xb") as stream:
        np.savez_compressed(stream,**arrays)
    with np.load(path,allow_pickle=False) as archive:
        need(set(archive.files)==set(arrays),"archive key mismatch")
        for name,a in arrays.items():
            need(np.array_equal(a,archive[name],equal_nan=a.dtype.kind=="f"),
                 "archive round trip: "+name)
    return sha(path.read_bytes())
