# Farum independent numerical audit

This is a second implementation of the fixed-layout and translated-layout comparisons. It uses the same study decisions and supplied sensitivities, not a second field experiment. The only primary inputs are `inputs.csv`, `selected_tx2.zip`, `marker_pixels.csv`, `primary.npz` and `refined.npz`. It does not import any production fitter, operator builder or preprocessing routine. Only the **post-fit** `reconcile.py` opens the production tables.

## Reproduce

Use Python 3.10+ with NumPy and SciPy. Tested on Python 3.13.12, NumPy 2.4.6 and SciPy 1.17.1. Run these commands from this directory; the input defaults point to `../external_eu/farum` and `../farum_test/operators`. The first three steps write entirely self-contained result folders. The last step also requires the previously derived reference field tables and `../farum_test/results`. No network, archive extraction or execution of third-party dataset code is needed.

Before re-running, `python -B verify.py --bundle` verifies the delivered SHA-256 manifest and inspects the result tables with the Python standard library alone. After a local regeneration, `python -B verify.py` omits the bundle checksum comparison; machine-specific floating-point or ZIP bytes can differ.

```text
python -B refit.py
python -B reselect.py --workers 2
python -B compact.py
python -B reconcile.py
```

Each program accepts `--help`. To avoid changing the archived outputs, run the following instead:

```text
python -B refit.py --out check/tables
python -B reselect.py --workers 2 --out check/nested
python -B compact.py --tables check/tables --nested check/nested --out check/compact
python -B reconcile.py --tables check/tables --nested check/nested --out check/matching
```

The compact tables and English supplement are the shortest entry points:

- `SI_Farum.md`: site, methods, main table, conditional interpretation and sources.
- `compact/Table_Farum.csv`: six rows, equal-pair means of three error measures. B = uniform plus extensive slab; K = documented layout and depth; H = other layout at the specified depth; S = other layout and depth; F = inner-selected translation; M = prediction mean of the top ten. Differences are comparator minus K, so a positive value favours K.
- `compact/Table_Farum_pairs.csv`: two periods × six held-out borehole pairs, MdAE, signed local coefficients for K and selected translations in metres. East and north shifts are positive. The inner gap is runner-up minus winner, not an uncertainty interval.
- `compact/Table_Farum_checks.csv`: all fixed-template variants, with equal-pair MdAE. L1 and L2 are the two horizontal layouts; D1 and D2 are the depth intervals. For the pre-period all four are hypothetical, and recorded-source comparisons are deliberately blank. Nonnegative local fits use the background solution at a binding boundary. Columns counting positive coefficients or pair wins use strict inequalities.

## Definitions and boundaries

- Each TX2 record supplies signed transfer resistance, not a second division by current. Canonical ordering preserves the current/potential distinction. Screen both measured endpoints of each contrast. The main key intersection requires the same line in R3/R4 and R8/R9; the three-period subset requires the same R3 reading, not merely an available R1/R3 key. The field export’s resistivity screen is distinct from the half-space polarity, cancellation and raw-forward tests.
- `tables/keys.csv` uses zero-based row numbers in lexicographic order of the four one-based electrode IDs. The raw member line numbers start at one and include the header. Log changes are provided only on eligible pre-screening subsets; final QC and numerical support are explicit indicator columns. `tables/folds.csv` lists training and scored indices and SHA-256 digests of their signed little-endian int64 encodings. Only nonempty test pairs are fitted. The production comparison also verifies the four empty test sets when E7 is removed.
- `primary` uses the prescribed support. `refined_fixed` uses the refined operator on exactly that support. `refined_native` is an **additional diagnostic**, not a substitute for the paired mesh test: applying the refined numerical screen admits one new single-hole E7 training key (index 920, TZ 220-222-216-218), while all 943 scored keys stay fixed. The first campaign's H−K then changes from +0.006878 on the paired refined support to −0.001096. This is a change in training membership, not a pure mesh effect.
- `three`, `omit_E7`, `positive` and `no_gain` denote the strict three-period sample, complete E7 exclusion, positive-polarity support without resistivity bounds and removal of gain terms. `alt_F1`, `affine`, `narrow`, `wide`, `D2_14_16`, `D2_13_17` change the F1 map, transformation, horizontal width (0.625/2.5 m), or second nominal depth. A repeated interval makes the two depth columns identical by construction.
- `tables/registration.csv` repeats nine-control registration with real-coordinate least squares, holding one control out at a time. For Fig. 5 the maximum source displacement includes **both** the alternative F1 markers and the F2 markers, unlike the F2-only column in the primary map report. The nominal control diagnostics and registered positions are independently matched.
- `tables/numerics.csv` checks mirror terms from pairwise distance matrices, eligibility and homogeneous-response identities. `tables/precision.csv` contains the physical Gram matrices formed directly from weighted block fields and their first differences, including all cross terms. The 20- and 32-point Gauss–Legendre block quadratures are compared in `tables/audit.json`.
- `tables/predictions.npz`: each key is case__event__pair. Rows follow the corresponding sorted test indices and columns are B, L1D1, L1D2, L2D1, L2D2. `tables/pair_scores.csv` includes free and constrained variants; `scores.csv` averages pair metrics, `pair_contrasts.csv` retains signed layout and depth contrasts and `contrasts.csv` summarizes them. Here `bias_pred_minus_obs` is the **mean** signed error; the production `bias` is the **median** signed error, recomputed in `reconcile.py` before comparison.
- `nested/bands.csv` includes all geometry-defined groups, even those with no eligible validation observations. The purge uses all electrodes in the raw group before QC. Every outer training row is predicted exactly once in inner validation. The 81 offsets are ordered with east as the slow index and north as the fast index; index 40 is zero. All 972 inner scores and their ranks appear in `nested/all_shifts.csv`. `nested/shortlist.npz` stores index, physical coefficients and outer predictions for the ten selected offsets plus zero. Details are in `nested/choices.csv` and `nested/pair_scores.csv`.
- `matching/all_differences.csv` records the actual maximum discrepancy, number of scalar values compared and stopping tolerance for each reconciliation test. Full order, occurrence, mask, fold and rank comparisons have zero tolerance. `matching/all_manifest.json` links both sets of exported tables by digest. Only this stage consumes production results. The archive is not evidence of independent image digitization, a separate PDE solve, recovery of unknown coordinates or a prospective trial.

## Solver verification and history

The training matrix uses one redundant coordinate per observed training electrode. Each role contributes 1/4 before subtracting 1/n in each column; the ridge term fixes the redundant direction at zero. None of the withheld electrodes receives a predicted gain. A fixed whitened BFGS problem uses Huber cutoff 1.5 and gain precision 1.2. One linear solve on the identified piece of the Huber objective verifies the clipping pattern and scaled gradient. The penalty is positive definite, so this certificate identifies the unique unconstrained optimum. At a binding local bound, the derivative at the background solution supplies the independent one-sided check. Counts of numerical fits are not counts of independent observations.

A one-pass BFGS run often stopped at floating-point line-search precision before its requested gradient tolerance. All piecewise certificates passed. The numerical implementation was then re-centred once using exact differences of the same objective; it did not change the design, masks, penalties, loss or coverage. The first nested run wrote all fitted arrays and tables but failed to serialize a NumPy integer in its final diagnostic JSON (exit 1). A native integer cast fixed that report. `matching/initial_run.json` preserves the initial hashes, precision flags and failure source.

In the verified rerun, both BFGS passes completed without optimizer warnings for 770 fixed fits, 37,584 inner fits and 132 outer shortlist fits. All four tracked result files (fixed contrasts, fixed predictions, all translation losses and shortlist predictions) matched their first-run hashes. The maximum certified scaled gradient was 6.48 × 10⁻¹⁵. Relative gradients divide the infinity norm of the stationarity residual by the larger of one and the infinity norm of the gradient at zero.

## Attribution

L. Lévy, R. Thalund-Hansen, T. Bording and G. Fiandaca (2022), Zenodo DOI 10.5281/zenodo.7014792, and L. Lévy et al. (2022), *Water Resources Research* 58, DOI 10.1029/2022WR032218, Figs. 1d and 5. Source data and map-derived coordinates are credited under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). This audit reconstructs the source tables, transforms coordinates and derives additional estimates; it is not an official data release. See `../external_eu/farum/ATTRIBUTION.md` and `EVIDENCE.md` for full provenance. No article figures, papers or third-party project files are copied into this directory.
