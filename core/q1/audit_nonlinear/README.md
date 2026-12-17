# Independent numerical check: Cape nonlinear decision

This module runs inside the larger analysis hierarchy, at
`work/q1/audit_nonlinear/`. It does not import either production simulator,
factor a 3-D sparse matrix, retrieve observations or write upstream files.
Its only dependencies outside the standard library are NumPy and SciPy.
One process, one BLAS thread. Tested with CPython 3.13.12, NumPy 2.4.6,
SciPy 1.17.1. From this directory:

    python -B run.py
    python -B run.py --out another_run --quick

The first command runs the complete audit in a fresh `reproduced/` directory.
The second skips the extended 2,470-solve PCG sweep but retains the 65 direct
dipole checks, 6,288 unit-state comparisons, all known-mean calculations,
the fixed seed sample, and all aggregate checks. The historical full run used
`python -B run.py --out results`. A fresh directory name is mandatory.

`results/inputs.json` lists 163 companion source and archive fingerprints
relative to `work/q1/`. The archived simulation arrays, common eligibility
mask, primary sensitivity operator and key chronology must already exist
in that hierarchy. The scripts read geometry and support, not the measured
resistance series. The input hashes document provenance; verify them before
comparing across runs. The module is not a standalone raw-data pipeline.
No field measurements or per-measurement geometry records are redistributed.

## Scope of independent calculations

- `forward.py` reconstructs the two node grids and 28 log-conductivity arrays,
  verifies polarities and reference pairings, recalculates all 81,744 log
  responses and 39 grid-comparison rows, and checks the stored diagnostics.
  A separable Green matrix at the electrodes verifies both homogeneous
  references. Five directly solved dipoles per non-unit fine-grid state
  provide an additional check with current conservation on all nodes.
- `all_fields.py` verifies the complete transfer arrays. For each non-unit
  state a tensor inverse preconditions independent finite-volume conjugate
  gradients on balanced currents. Electrode 48 rather than 96 is the common
  return. Potential differences eliminate the additive constant. The 95
  solves per state recover every canonical quadrupole by superposition;
  reciprocal readings use the transposed transfer matrix. See
  `results/complete_fields.csv` for the full check, not the five-key sample.
  No production LU, production matrix assembly or precomputed potentials
  are used. This is a separate implementation of the same discrete physics.
- `support.py` reconstructs four electrode-disjoint tasks on the common
  3,063-key support. It integrates the block screens by 48-point Gaussian
  quadrature. The archived primary sensitivity matrix is a fixed input,
  not an independently differentiated operator. The fits use 753 keys;
  probe sizes are 89, 74, 179 and 185, with the paired direction for testing.
- `likelihood.py` checks both known-mean tables via the complementary
  error function and reports stable base-10 tail logs using its scaled
  form. `risk_coarse` means **ranked with the fixed primary derivative**,
  even when the nonlinear means come from the fine grid. A budget of one
  averages every singleton for uniform selection; budgets 4, 12 and 32
  use 1,024 PCG64 permutations per direction; the last budget uses all keys.
  The likelihood formula is exact conditional on a given subset, not an
  exact average over all subsets for intermediate budgets. The 15 recorded
  zero risk entries per grid are numerical underflows. The signed vector
  mismatch is ||100 ln(r)(J_I-J_P) - (Y_I-Y_P)|| / ||Y_I-Y_P|| on each
  direction, with nominal r of 1.25 or 2. The projection multiplier is
  descriptive only, never used to select or fit.
- `refit.py` recovers the noise stream (seed 845330). Each clean case and
  draws 1, 64 and 128 of each nonzero regime are refitted. The alternative
  penalized Huber solver uses iteratively reweighted least squares, a
  centred redundant electrode basis and a direct block-difference penalty.
  There are 390 independent fits and 2,600 direction-budget records;
  this step does not refit every saved simulation. Probe decisions are
  rebuilt before reading final-loss comparisons. The result is in
  `results/seed.json` and `results/seed_sample.csv`.
- `summaries.py` checks the entire saved replicate bank, rather than the
  seed subset alone. It checks endpoints, selection and subset weights,
  recomputes the mean losses, matched differences, standard deviations
  and interpolated quantiles, and verifies all 6,240 score rows and their
  2,080 paired extracts. `results/paired_grid.csv` contrasts grids;
  `results/failure_counts.csv` counts signs using a 1e-10 tolerance for
  numerical ties. Positive gains mean lower loss for ranked selection.
  These are design summaries, not sample sizes for hypothesis tests.
- `table.py` recreates `results/nonlinear_table.tex` from the verified
  matched rows. `si/nonlinear.tex` is an insertable English passage;
  `si/nonlinear_table.tex` is its optional table. The standalone PDF
  previews both. `MAIN_TEXT.md` gives shorter wording and failure cases.

`PUBLIC_FILES.txt` is the add-on allowlist, relative to this directory.
`PUBLIC.sha256` hashes its members except itself. The package omits the
large upstream arrays, development checks, auxiliary previews and build logs.
