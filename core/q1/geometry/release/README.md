# Geometry supplement: reproduction from the upstream study outputs

Copy exactly the paths listed in `geometry/release/sources.txt`, preserving
their locations relative to `q1/`. Dependencies outside `geometry/` are
provided by the main project or generated in its upstream stages. No Cape
Cod record, key-wise field prediction, observed probe amplitude, saved
fit or operator is distributed in this geometry list. The original Cape
Cod data (Singha 2019, HydroShare DOI 10.4211/hs.d2481d34e4414494a24a0be0f14bd3a1,
CC BY-NC 4.0) must be obtained from the provider under the applicable terms.
Keep locally generated field intermediates private to the analysis.

Use Python with assertions enabled, NumPy and SciPy. Tested with Python
3.13.12, NumPy 2.4.6 and SciPy 1.17.1. Run from the **clean copy of q1/**
after the underlying stages below. The runner uses one process at a time
and fixes the numerical thread counts to one.

~~~text
python -B -X utf8 geometry/release/run.py all --inputs
python -B -X utf8 geometry/release/run.py all
python -B -X utf8 geometry/release/run.py all --check-only
~~~

Replace `all` by `md`, `cape` or `anomaly` for one group. `--inputs` lists
the exact external paths relative to the parent of `q1/`; the upstream
Maryland configuration and Cape fit directories must exist for expansion.
The default run executes the calculations, then reopens their results and
compares the reported quantities. `--check-only` skips calculations and
requires the local outputs already to exist; it is not a fresh replication.
`--tex` additionally compiles both pairs of manuscript fragments in
temporary directories (cached Tectonic packages, Times New Roman and
PyMuPDF required). The numerical checks do not require TeX.

| Group | External prerequisites | Outputs inside geometry/ |
|---|---|---|
| `md` | `../ert_stage2/` modules, configurations, derived Maryland electrodes and observations, acquisition splits and basis; `challenge/full/` 45 fitted outer folds and the four tables `predictions`, `choices`, `means`, `support` | `challenge/bounds.csv`, `challenge/inner_access.csv`, `shallow/field/means.csv` |
| `cape` | Shared physics and fitting modules, Cape derived tables and primary operator, runs `fixed_primary_1.25_nested` for folds 1 and 6, orbit summaries, protocols 02 and 03, `venue/nearest.bib` and `external_na/sources.bib` | `cape_perturb/summary.csv`, `cape_perturb/checks.json`, `reflection_theory/checks.json` |
| `anomaly` | Same primary Cape inputs for fold 1, protocols 05 and 06, `decision/probe.py`, generated `decision/field/` scores, geometry, phases and splits, both grids' source outcomes and `simulation/*/ideal.csv`, the five homogeneous fine-grid states | `anomaly/whole_panel.csv`, `anomaly/replay_phases.csv`, `anomaly/design_{coarse,fine}.csv` |

The Maryland entry runs the original endpoint fits for independent comparison
with the nested records. It needs no older `nuisance/` forecasts or decoy
tables. It checks every inner and outer access set and compares predicted
scores and both loss envelopes. Shallow proxies are computed before scoring.
The Cape check runs the original perturbation calculation, a separate table
verifier, the reflection counterexamples and the numerical manuscript audit.
The probe check reproduces both orders, verifies the independent-noise
reference and re-evaluates the correlated-design certificates.

`expected/*.json` stores only aggregate references for manuscript claims,
not script inputs to the models. Newly generated aggregates go to
`observed/*.json`, with stage commands, exit codes and input hashes in
`observed/audit_*.json`. The runner requires unchanged source and upstream
bytes throughout each run. Strings and counts must agree exactly; numeric
comparison uses absolute difference divided by max(1, absolute reference),
with tolerance 1e-7, or 1e-5 for the solver-dependent upper witness. The
underlying scripts also check identities, support, solver residuals,
original decisions and text-table rounding. These tolerances are numerical
checks, not confidence intervals.
