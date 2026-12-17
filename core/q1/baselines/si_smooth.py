"""Post-fit two-site SI arithmetic and Cape null-space identity. No refitting.

Run from q1 after both sets of controls:
  python -B baselines/si_smooth.py --maryland-run ../MD-new
Omit --maryland-run only if Maryland was fitted in the same q1 directory.
Only aggregate summaries are exported.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
from statistics import fmean

HERE = Path(__file__).resolve().parent
MD, CC, REF = HERE / "full", HERE / "cape/full", HERE / "cape/reflection"
OUT = HERE / "si_smooth"


def check(condition, message):
    if not condition:
        raise ValueError(message)


def close(a, b):
    check(math.isclose(a, b, rel_tol=1e-9, abs_tol=2e-9), (a, b))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(folder, stem):
    p = folder / (stem + ".csv")
    meta = json.loads((folder / "checks.json").read_text(encoding="utf-8"))
    check(meta["output_sha256"][p.name] == sha(p), p.name)
    with p.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def distributed(md_path):
    result = []
    for folder, site, keys, stem in (
            (md_path, "Maryland", ("population", "epoch"), "means"),
            (CC, "Cape Cod", ("series", "phase"), "phases")):
        md = folder == md_path
        rows = read(folder, stem)
        fits = read(folder, "fits")
        cmp = read(folder, "comparisons" if md else "comparisons_phases")
        name = {"base": "B", "well": "K"}
        def group(r):
            return tuple(r[k] for k in keys)
        for kind, period in dict.fromkeys(map(group, rows)):
            cell = (kind, period)
            subset = [r for r in rows if group(r) == cell]
            scores = {name.get(r["model"], r["model"]): float(r["mdae"]) for r in subset}
            check(len(scores) == len(subset) == 6, "Incomplete model comparison")
            n = int(subset[0]["n" if md else "n_components"])
            def select(r):
                if md:
                    return group(r) == cell
                return r["phase"] == period and (kind == "include_flags" or r["flag"] == "0")
            subset = [r for r in fits if select(r)]
            params = {(r.get("survey", ""), r["fold"], r["model"]): r["lam"] for r in subset}
            pairs = {(s, f) for s, f, _ in params}
            check(len(pairs)*6 == len(params) == len(subset), "Incomplete or duplicate fit")
            check(all(params[s, f, "matched"] == params[s, f, "background"] for s, f in pairs),
                  "Matched model not fitted at background strength")
            changed = sum(params[s, f, "matched"] != params[s, f, "informed"] for s, f in pairs)
            a = scores["background"]
            comp = {r["candidate"]: r for r in cmp if group(r) == cell and r["reference"] == "background"}
            gain = {}
            for m in ("matched", "informed"):
                gain[m] = 100*(1-scores[m]/a)
                close(float(comp[m]["mdae_gain_pct"]), gain[m])
            retune = 100*(scores["matched"]-scores["informed"])/a
            close(gain["matched"] + retune, gain["informed"])
            unit = "wins" if md else "dates_better"
            result.append(dict(site=site, support=kind, period=period,
                               n_keys_or_dates=n, outer_cases=len(pairs), lambda_changed=changed,
                               **{k+"_mdae": scores[k] for k in
                                  ("B", "K", "smooth", "background", "matched", "informed")},
                               K_vs_B_pct=100*(1-scores["K"]/scores["B"]),
                               K_vs_background_pct=100*(1-scores["K"]/a),
                               matched_pct=gain["matched"], retune_pp=retune, informed_pct=gain["informed"],
                               matched_better=int(comp["matched"][unit]), informed_better=int(comp["informed"][unit]),
                               better_unit="fold" if md else "date"))
    check(len(result) == 17, "Unexpected SI panel length")
    return result


def reflection():
    rows = read(REF, "phases")
    base = {(r["series"], r["phase"]): float(r["MAE_I"]) for r in rows if r["predictor"] == "background"}
    out = []
    for r in rows:
        k = r["series"], r["phase"]
        i, p, m, d = (float(r[c]) for c in ("MAE_I", "MAE_P", "MAE_mid", "D"))
        e = (i+p)/2-d
        check(e >= -1e-12 and abs(p-i) <= 2*d+1e-12, "Bad interval identity")
        close(p-i, float(r["advantage"]))
        close(m-i, float(r["mid_advantage"]))
        if d:
            close((p-i)/(2*d), float(r["agreement"]))
        else:
            check(not r["agreement"], "C undefined at D=0")
        out.append(dict(series=k[0], phase=k[1], model=r["predictor"], n_dates=int(r["n_components"]),
                        n_surveys=int(r["n_surveys"]), D=d, E=e, MAE_I=i, MAE_P=p, MAE_mid=m,
                        advantage=p-i, C=(p-i)/(2*d) if d else "",
                        background_minus_mid=base[k]-m, mid_minus_I=m-i, background_minus_I=base[k]-i))
    check(len(out) == 32, "Incomplete reflection panel")
    return out


def attribution():
    """Separate the six-fold date contrast from the fold-1 mirror case."""
    daily = read(CC, "dates")
    by = {int(r["day"]): {rr["model"]: float(rr["mdae"]) for rr in daily
                          if rr["series"] == "main" and rr["day"] == r["day"]}
          for r in daily if r["series"] == "main" and r["phase"] == "passage"}
    check(set(by) == {3, 4, 5}, "Passage dates")
    omit = 100*(1-fmean(by[i]["informed"] for i in (4, 5))/fmean(by[i]["background"] for i in (4, 5)))
    surveys = [r for r in read(REF, "surveys") if r["phase"] == "passage" and r["flag"] == "0"]
    changed = []
    models = ("matched", "informed")
    for s in dict.fromkeys(r["survey"] for r in surveys):
        by_model = {r["predictor"]: r for r in surveys if r["survey"] == s}
        a, b = (by_model[m] for m in models)
        if a["lam"] == b["lam"]:
            close(float(a["advantage"]), float(b["advantage"]))
        else:
            changed.append((s, a, b))
    check(len(surveys) == 8*4 and len(changed) == 1, "Fold-1 passage assignment changed")
    s, a, b = changed[0]
    weight = 1/(len(by)*sum(r["day"] == a["day"] and r["predictor"] == models[0] for r in surveys))
    phase = {r["predictor"]: r for r in read(REF, "phases")
             if r["phase"] == "passage" and r["series"] == "main"}
    contrast = float(phase["informed"]["advantage"]) - float(phase["matched"]["advantage"])
    close(contrast, weight*(float(b["advantage"])-float(a["advantage"])))
    diag = {r["model"]: r for r in read(REF, "diagnostics") if r["survey"] == s and r["fold"] == "1"}
    return dict(six_fold_omit_day3_informed_pct=omit, mirror_changed_survey=s,
                mirror_weight=weight, mirror_phase_difference=contrast,
                mirror_strengths={m: {k: float(diag[m][k]) for k in
                                     ("lam", "H_even_projection", "conditional_odd_attenuation")}
                                  for m in models})


def null_space():
    """Use the stored fields only; no new coefficients are fitted to any outcomes."""
    from cape_fit import np, cd, MODELS, Protocol
    sig = json.loads((CC / "checks.json").read_text(encoding="utf-8"))["signature"]
    cache = HERE / "cape/cache" / sig[:16]
    index = json.loads((cache / "complete.json").read_text(encoding="utf-8"))
    check(index["signature"] == sig, "Stale field archive")
    with np.load(HERE.parent / "cape/operators/primary.npz", allow_pickle=False) as op:
        S = op["S"][op["ok"]]
        q = op["q"][op["ok"]]
    B, patterns, H = cd.phys(np.array([cd.I, cd.P]))
    g = patterns[:, 0]
    HB = H@B
    P2 = HB@np.linalg.solve(B.T@HB, HB.T)
    t = g - B@np.linalg.solve(B.T@HB, HB.T@g)
    norm = np.sqrt(t@H@t)
    h = t/norm
    J = np.r_[np.arange(288).reshape(8, 6, 6)[::-1].ravel(), 288]
    hp = (h+h[J])/2
    nu = hp@H@hp
    z = H@h
    Z = (np.eye(289) - np.eye(289)[J])[:, :144]
    peak = lambda a: float(np.max(abs(a)))
    check(peak(S[(q >= 48).all(axis=1)]@Z) < 1e-8, "Odd space not null")
    check(peak(patterns[:, 1]-g[J]) < 1e-12, "Template reflection")
    geo = S@(patterns[:, 0]-patterns[:, 1])
    tau = Protocol().tau
    finite = {}
    for lam in Protocol().grid:
        p = lam*H+(tau-lam)*P2
        alpha = lam**2/(lam+tau)
        r = Z@np.linalg.solve(Z.T@p@Z, Z.T@z)
        eta = r@z
        check(alpha*eta < 1., "Singular null-space penalty")
        finite[lam] = p, alpha, r, alpha/(1-alpha*eta)
    test = []; odd = []; penalty = []
    for item in index["files"]:
        if not item["file"].endswith("_f1.npz"):
            continue
        path = cache / item["file"]
        check(sha(path) == item["sha256"], "Changed field archive")
        with np.load(path, allow_pickle=False) as arc:
            check(tuple(arc["models"]) == MODELS, "Model order")
            for family in ("well", "matched", "informed"):
                j = MODELS.index(family)
                m, lam = arc["physical"][j], float(arc["lam"][j])
                x, w = (m+m[J])/2, (m-m[J])/2
                projection = hp@H@x/nu
                scale = 1. if np.isinf(lam) else lam*nu/(tau+lam*nu)
                delta = S@(m-m[J])
                test.append(peak(delta-scale*projection/norm*geo))
                if lam in finite:
                    p, alpha, r, beta = finite[lam]
                    odd.append(peak(w-beta*(z@x)*r))
                    before = m@p@m-alpha*(z@m)**2
                    after = x@p@x-beta*(z@x)**2
                    penalty.append(abs(before-after)/max(1., abs(before), abs(after)))
    check(len(test) == 99 and max(test+odd+penalty) < 1e-7, "Factorization error")
    return dict(n_model_fields=len(test), n_finite=len(odd), n_operator_rows=len(S),
                n_signature_checks=len(test)*len(S), nu_plus=float(nu),
                max_abs_signature=max(test), max_abs_null_identity=max(odd),
                max_scaled_penalty_difference=float(max(penalty)))


def save(path, text):
    content = text.encode("utf-8")
    if not path.exists():
        with path.open("xb") as stream:
            stream.write(content)
    check(path.read_bytes() == content, "Non-matching aggregate; use a fresh tree: " + path.name)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--maryland-run", type=Path, help="output root passed to run_maryland.py --out")
    args = cli.parse_args()
    md_path = MD if args.maryland_run is None else args.maryland_run.resolve() / "q1/baselines/full"
    panels = {"distributed": distributed(md_path), "reflection": reflection()}
    report = dict(attribution=attribution(), null_space=null_space(), tables={})
    OUT.mkdir(exist_ok=True)
    for stem, rows in panels.items():
        file = OUT / (stem + ".csv")
        s = io.StringIO(newline="")
        writer = csv.DictWriter(s, fieldnames=tuple(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
        save(file, s.getvalue())
        report["tables"][stem] = dict(rows=len(rows), sha256=sha(file))
    text = json.dumps(report, allow_nan=False, indent=2)
    save(OUT / "checks.json", text + "\n")
    print("PASS", text)


if __name__ == "__main__":
    main()
