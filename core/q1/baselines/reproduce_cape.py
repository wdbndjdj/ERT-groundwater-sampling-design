"""Replay the fixed-support Cape distributed controls; no downloads or data export.

Run from q1: python -B baselines/reproduce_cape.py --workers 3
See CAPE_RELEASE.md for the clean input layout and optional cross-checks.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = HERE / "cape"
FULL, REFLECT = OUT / "full", OUT / "reflection"
LOCAL_RUN = "fixed_primary_1.25_nested"
SOURCE = tuple(ROOT / "external_na" / "derived" / (f + ".csv")
               for f in ("electrodes", "geometry", "resistance", "surveys"))
OPERATOR = tuple(ROOT / "cape" / "operators" / ("primary." + ext) for ext in ("npz", "json"))
SUPPORT = tuple(ROOT / "cape" / "eligibility" / name
                for name in ("keys.csv", "splits.csv", "supports.csv", "checks.json"))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def call(script, *arguments):
    print("Running", script.relative_to(ROOT), *arguments, flush=True)
    subprocess.run([sys.executable, "-B", str(script), *map(str, arguments)], cwd=ROOT, check=True)


def prepare(create):
    require(all(p.is_file() for p in SOURCE),
            "Missing archive-derived tables. Run the external_na importer and audit first.")
    for paths, script, args in (
            (OPERATOR, "operator_cape.py", ("primary",)), (SUPPORT, "cape_data.py", ())):
        if not any(p.exists() for p in paths) and create:
            if paths == OPERATOR:
                require(not any(p.exists() for p in SUPPORT), "Eligibility without a primary operator")
            call(ROOT / "cape" / script, *args)
        missing = [str(p.relative_to(ROOT)) for p in paths if not p.is_file()]
        require(not missing, "Missing upstream files: " + ", ".join(missing) +
                ". Prepare in a fresh tree with --prepare-geometry; never mix partial outputs.")
    op, mask = read(OPERATOR[1]), read(SUPPORT[-1])
    require(op["variant"] == "primary" and op["accepted"] == 3138 and
            mask["n_keys"] == 3144 and mask["n_common"] == 3063 and
            mask["n_common_cross"] == 2336, "Unexpected primary geometry or eligibility")


def stage(directory, script, verify_only, *args):
    if not directory.exists() and not verify_only:
        call(HERE / script, *args)
    report = directory / "checks.json"
    require(report.is_file(), f"Missing or incomplete {directory}; do not overwrite partial results")
    info = read(report)
    require(info["code_sha256"] == sha(HERE / script), f"Stale {script} output")
    for name, expected in info["output_sha256"].items():
        require(sha(directory / name) == expected, f"Stale or damaged output: {name}")
    return info


def numerical_reference(audit):
    """Post-fit only. Nine-decimal reference aggregates, never inputs to the workers."""
    main = ("pre", "near", "passage", "late")
    phases = [(s, p) for s in ("main", "include_flags") for p in main]
    # Pre and near are unchanged by retaining the two flagged files.
    cases = [0, 1, 2, 3, 0, 1, 4, 5]
    md = [
        (3.046528998, 2.669442643, 2.810404503, 3.349825690, 3.306040152, 3.306040152),
        (2.237063655, 2.014982625, 2.312573931, 2.562032496, 2.506184806, 2.570937489),
        (2.494885852, 2.425043121, 2.860659760, 2.620553506, 2.535083966, 2.622964541),
        (1.915257482, 2.042352615, 2.667854236, 2.092942027, 2.095144196, 2.118414439),
        (4.819998768, 4.720748559, 5.043838968, 4.698223449, 4.600339657, 4.688217797),
        (2.738305612, 2.855052795, 3.407946215, 2.883654285, 2.886282922, 2.908028364)]
    radius = [
        (.373418292, .142601427, .142601427, 0.), (.188575656, .092218076, .092973444, 0.),
        (.069806594, .004999551, .005516968, 0.), (.265795607, .026037860, .031533891, 0.),
        (.064813568, .004774932, .005292349, 0.), (.288253876, .041362650, .046858682, 0.)]
    advantage = [
        (.583221080, .235176429, .235176429, 0.), (-.070423442, -.051379713, -.051019402, 0.),
        (-.078007806, .001289233, -.001328265, 0.), (-.189976217, -.011375262, -.013340553, 0.),
        (-.073666890, .001824723, -.000792776, 0.), (-.190463666, -.011613890, -.013579180, 0.)]
    mirror = ("K", "informed", "matched", "background")
    errors = []
    for out, key, models, field, table in (
            (FULL, "model", audit.MODELS, "mdae", md),
            (REFLECT, "predictor", mirror, "D", radius),
            (REFLECT, "predictor", mirror, "advantage", advantage)):
        records = audit.lookup(out / "phases.csv", "series", "phase", key)
        for phase, j in zip(phases, cases, strict=True):
            for m, expected in zip(models, table[j], strict=True):
                value = float(records.pop((*phase, m))[field])
                error = abs(value - expected)
                require(error <= 2e-6, f"Aggregate drift: {phase} {m} {field} {value} vs {expected}")
                errors.append(error)
        require(not records, "Surplus phase rows")
    require(len(errors) == 112, "Incomplete numerical reference")
    return {"n": len(errors), "max_abs": max(errors), "abs_tolerance": 2e-6}


def verify(base, mirror, anchor, orbit):
    import cape_fit as fit
    import cape_score as score
    import cape_verify as audit

    _, _, meta, sig, cache, jobs = fit.plan()
    score.verified_index(meta, sig, cache, jobs)
    require(base["signature"] == mirror["signature"] == sig, "Stale environment or inputs")
    require(base["geometry"] == meta["geometry"] and base["inputs"] == meta["inputs"],
            "Geometry or input signature changed")
    require(mirror["design_sha256"] == sha(HERE / "CAPE_REFLECTION.md") and
            mirror["orbit_protocol_sha256"] == sha(ROOT / "protocols/03_orbits.md"),
            "Stale symmetry protocol")
    require(base["n_inner_fits"] == 440832 and base["rows"]["fits"] == 1188 and
            base["n_heldout"] == 76699 and mirror["rows"]["diagnostics"] == 396 and
            mirror["rows"]["neutral"] == 198, "Unexpected number of fits or predictions")
    require(max(base["max_inner_gradient"], base["max_outer_gradient"]) < 1e-8 and
            base["outer_well_overlap"] == base["inner_electrode_overlap"] == 0,
            "Gradient or overlap check failed")
    # Check the internal array digests even in read-only mode.
    for job in jobs.values():
        fit.verify_npz(job)
    result = audit.audit(FULL, REFLECT, anchor)
    counts = (198, 13776, 76699, 244800, 5940, 6336, 132)
    names = ("outer_cases", "inner_partitions", "n_test", "raw_readings",
             "fold_metrics", "inner_options", "mirror_surveys")
    require(tuple(result[k] for k in names) == counts, "Audit count mismatch")
    if orbit is not None:
        result["independent_location_max_abs"] = audit.compare_orbit(FULL, REFLECT, orbit)
    result["phase_reference"] = numerical_reference(audit)
    result["driver_sha256"] = sha(Path(__file__))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=3, choices=(1, 2, 3))
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--prepare-geometry", action="store_true",
                      help="create missing primary operator and eligibility in a fresh tree")
    mode.add_argument("--verify-only", action="store_true", help="check an existing replay; write nothing")
    parser.add_argument("--with-location-check", action="store_true",
                        help="also require independently run K/B predictions and orbit summaries")
    args = parser.parse_args()
    require(__debug__, "Use Python without -O")
    sys.dont_write_bytecode = True
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
                "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
        os.environ[key] = "1"
    anchor = orbit = None
    if args.with_location_check:
        anchor = ROOT / "cape" / "runs" / LOCAL_RUN
        orbit = ROOT / "cape" / "orbits" / LOCAL_RUN
        require(anchor.is_dir() and orbit.is_dir(), "Run the independent fixed-primary location panel first")
    prepare(args.prepare_geometry)
    if not args.verify_only:
        call(HERE / "cape_fit.py", "--workers", args.workers)
    base = stage(FULL, "cape_score.py", args.verify_only)
    extra = () if anchor is None else ("--anchor", anchor)
    mirror = stage(REFLECT, "cape_reflection.py", args.verify_only, *extra)
    report = verify(base, mirror, anchor, orbit)
    dest = OUT / ("reproduction_location.json" if anchor is not None else "reproduction.json")
    content = json.dumps(report, allow_nan=False, indent=2)
    if not args.verify_only and not dest.exists():
        with dest.open("x", encoding="utf-8", newline="\n") as f:
            f.write(content + "\n")
    if dest.exists():
        require(read(dest) == report, "Existing reproduction report differs; use a clean tree")
    print("PASS", content, flush=True)


if __name__ == "__main__":
    main()
