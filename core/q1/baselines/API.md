# Nested conductivity controls: interfaces

Run from this directory or place it first on the import path. Use Python with
NumPy and SciPy. Set OPENBLAS_NUM_THREADS, MKL_NUM_THREADS, OMP_NUM_THREADS,
BLIS_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 **before** importing a numerical
library. The Maryland loader sets these limits when imported first. Use the
Python -B flag where the input tree must remain immutable.

## Maryland: a separate, user-defined pair of endpoints

    from pathlib import Path
    from interval_api import load_study, fit_interval, save_interval

    # Optional: load_study(Path("...")) for the frozen study's top directory.
    study = load_study()
    out = Path("intervals")
    out.mkdir(exist_ok=True)
    for start, end in ((1, 11), (8, 11), (1, 12)):
        result = fit_interval(study, start, end)
        path = out / f"t{start:02d}_t{end:02d}.npz"
        sha256 = save_interval(result, path)
        print(path, sha256, result["provenance"]["settings"])
        m = result["folds"][1]["physical"]["well"]
        interior = m[:256].reshape(8, 8, 4)
        exterior = m[256]

The example is an interface demonstration, not part of the archived seven
windows. No interval is fitted merely by importing the module. Choose a fresh
filename: saving rejects overwrites, reopens every array with pickle disabled
and returns the file SHA-256. All training and QC choices are made anew for
the specified interval without using any chemical observations.

Use integers 1 through 13, in ascending order. For each endpoint, average
the two values of 100 ln|R|, then subtract start from end. No time divisor.
Use the same survey-specific acceptance rules and numerical filter as in
DESIGN.md, intersected over **only** those two surveys. The previous fixed
seven-window intersection and previous training-selected λ do not enter.
Check the two setting lists and the different_or_mixed_settings flag in
provenance. No correction for changing instrument settings is made: such
contrasts may reflect an acquisition change as well as a field change.

All fits retain the four strict electrode-purged inner groups and five outer
folds, equal-weighting the four group medians in each λ decision. An outer
prediction equals the signed physical response plus the centred order term;
unseen-electrode contrasts are zero. No observation of a held-out electrode
enters the fitting or tuning for that fold. Eligibility still depends on
measured QC at both endpoints. This is not a prospective forecast.

### Models and coordinates

The six model names are **base** (B, two templates), **well** (K, three),
**smooth** (all blocks share λH), **background** (the two B modes retain
precision τ in H-orthonormal coordinates), **informed** (as background,
with a softer H-residualised screen direction) and **matched** (informed
evaluated at the background choice). The three flexible families are separately
tuned. Infinity denotes the exact reduced limit, never a large finite number.
See DESIGN.md for the complete parameterisation.

Physical coefficients are 100 Δln(conductivity), excluding acquisition terms;
they are not raw conductivity, concentration, or percent change. Interior
index = (ix × 8 + iy) × 4 + iz, zero-based, increasing depth fastest. Index
256 represents **all** exterior cells together, not a deeper layer. Blocks
are left-closed and right-open in metres, depth positive downward:

* x: −1, 1, 3, 5, 7, 9, 11, 13, 15
* y: −0.5, 1.5, 3.5, 5.5, 7.5, 9.5, 11.5, 13.5, 15.5
* z: 0, 0.70, 1.45, 2.35, 3.50

The Python result exposes edges under result["edges"][axis]. Fold numbers
are 1–5. Each fold has train, test, inner_indices, train_hash, test_hash,
physical, predictions, diagnostics, selected, tuning and inner. All indices
index the full key vector; array indices, unlike fold numbers, start at zero.

### Pickle-free NPZ archive

* models, tuned_models, fold_ids: axis labels. physical is 5 × 6 × 257; lam,
  relative_gradient, n_physical, iterations and linear_tail are 5 × 6.
  selected is 5 × 3 for the independently tuned families.
* keys, abmn, strict_fold, eligible, pde, endpoint_ok, settings: geometry and
  support. observed and predictions (2,347 × 6 for predictions) are indexed
  by full key order and NaN outside the eligible test population. Predictions
  are out-of-fold only. settings has shape 2 × 2,347 × 2.
* fold_1_train, fold_1_test, fold_1_inner_2_train, fold_1_inner_2_validation,
  etc. identify actual row sets. train_hash and test_hash are SHA-256 of the
  ordered keys, UTF-8, one LF-terminated key per line. Long-form inner_*
  arrays record all 640 candidate/group fits per interval. inner_outer names
  the outer fold; inner_fold names the inner validation group.
* block_x, block_y and block_z are edges, not centres. Parse the scalar
  provenance string with json.loads(str(archive["provenance"])) to access
  source/code digests, protocol, settings, eligibility and units.

## Other arrays: use the file-independent solver

    from smooth_transfer import SmoothComparison

    comparison = SmoothComparison(S, H, U3, abmn, eligible=valid, order=order)
    result = comparison.fit_partition(
        train_indices, test_indices, inner_pairs, y_train, aggregation="pooled"
    )
    inferred = result["physical"]["informed"]
    test_predictions = result["predictions"]["informed"]
    background_lambda = result["selected"]["background"]

S is n × d, the **signed** log-resistance derivative with respect to log
conductivity. H is the symmetric positive-definite d × d precision, not a
square root. U3 has d rows and successive columns for two background modes
and one linearly independent screen template. abmn is an n × 4 array of
distinct, nonnegative integer electrode identifiers per row. valid is a
Boolean n-vector; omitted means all eligible. order may be n × p, n × 0 or
None. Removing order columns does **not** remove symmetric electrode gains.

All explicit indices refer to **global** rows, supplied either as integer
vectors or full Boolean masks. Pack y_train **in the supplied training order**,
without a response for any other row. A call takes a list of
(training_indices, validation_indices) pairs for the inner splits. Select
blind electrodes and any blind boreholes before QC outside this interface:
it verifies the actual disjointness of electrode sets but cannot infer which
electrodes share a borehole. No outer overlap, inner overlap, cross-boundary
index or repeated validation row is permitted. Empty validation groups are
skipped. The default require_coverage=True also requires every outer training
row to be validated once. Do not disable it for either study here.

The aggregation switch controls λ **selection only**. "mean" averages each
group's median absolute error equally. "pooled" takes one median across
all individual validation errors, giving each eligible training row one
appearance. The latter is used in the borehole experiment owing to strongly
unequal group sizes. For automatic Maryland-style fixed folds, pass folds
to the constructor, obtain indices from comparison.split(k).train and call
comparison.fit_outer(k, y_train). No selection uses outer test losses.

### Cape Cod data adapter

    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path("../cape").resolve()))
    import cape_data as cd
    import numpy as np
    from smooth_transfer import SmoothComparison

    p = cd.load()
    _, S, H, U, G, geom = cd.design(p)
    U3 = np.column_stack([U, G[:, -1]])
    t = next(t for t in p.targets if t.meta["survey"] == "t0716_1")
    tr, te, inside = cd.split(p, 1, t.fixed)
    solver = SmoothComparison(S, H, U3, p.q, eligible=t.fixed, order=p.order)
    result = solver.fit_partition(tr, te, [(a,b) for j,a,b in inside],
                                  t.y[tr], aggregation="pooled")

The Cape geometry has 289 parameters, not 257; the Maryland edges do not
apply. Use the explicit Cape block edges and vertically averaged screen. The
cache is optional local acceleration and is not a source of measurements.
See the site protocol and the complete run commands in README.md.

### Regression test

Run python -B check_api.py. This uses only the pre-existing t02→t04 Maryland
contrast and a synthetic 289-block example. It verifies all 30 physical
vectors, 160 validation options, 1,932 held-out rows, archive readback and
overwrite protection, both inner aggregations with 1/3/9 validation rows,
zero order columns and seven rejected invalid inputs. It does not run the
three custom example intervals or a Cape field fit.
