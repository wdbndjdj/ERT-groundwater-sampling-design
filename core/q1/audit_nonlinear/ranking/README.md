# A synthetic control for choosing two depth ports

This add-on checks whether the fixed electrical models can choose the layer
of largest **bulk log-conductivity increment** in a controlled example. There
are no measured water or electrical responses here. This is a retrospective
illustration, neither a field validation nor a blind prediction. It is
separate from both the nonlinear discrimination test and the replay of
next-date water sampling. See `PLAN.md` for the design fixed before the new
tangent responses were calculated. No survey date, water score or noise
realization enters these fits.

## Two checks

From this folder, the following standard-library commands use only this
module. They check ten CSV hashes, reintegrate the true fields over the
sampler footprint, reconstruct full-fit profiles from their coefficients,
enumerate port pairs, check fold summaries and matched comparisons, and
check the eight SI rows. They do not refit the models.

```text
python -B verify.py
python -B table.py
```

For a numerical rerun, place this folder at `q1/audit_nonlinear/ranking/` in
the companion analysis, and prepare its Maryland code dependencies, Cape
geometry, port metadata and primary/refined operators as directed there.
Then, in this module, run:

```text
python -B layers.py --out reproduced
python -B verify.py --results reproduced
python -B table.py --results reproduced
```

Choose a new child directory on each run. Reference environment: CPython
3.13.12, NumPy 2.4.6, SciPy 1.17.1, single BLAS thread. `layers.py` hashes
the 18 companion inputs before and after the run. `results/checks.json`
records their reference hashes relative to `q1/`. Generated operators are not
inside this add-on. This path needs no measured values or nonlinear field
reconstruction. Do not replace the Maryland sibling directory with the
tank-specific copies. `VERIFICATION.txt` records a numerical repeat; bytes
may differ across platforms. A numerical readback checks its own local
hashes and internal consistency. The template-table check also compares
against the reference typeset values.

An optional preliminary diagnostic, `inspect_legacy.py`, requires the older
nonlinear module, its fine model arrays, input fingerprints and the
test-09 features and lock. It reads conductivity states, **not** simulated
electrical responses or fitted decisions. It originally created
`legacy_profiles.csv` and `legacy.json`. Run it only in a disposable working
copy, because it writes those two files in place. It is not necessary to run
the new linear control.

## Interpretation and files

- `results/truth.csv` gives all 30 net fields at six 4 m layers and 13 ports.
  Coordinates are metres. The footprint is a 4 m square at (7,5); these are
  block averages, not point samples. Peaks for x=2, 4.5, 7, 9.5, 12 m are
  1.446, 6.583, 10.755, 6.583 and 1.446 at every tested centre depth, in
  100 Δln σ units. Repeated horizontal translations change amplitude and
  electrical signatures, not the six normalized vertical profiles.
- `results/folds.csv` contains 720 electrical held-pair scores. Test and
  training electrodes are disjoint within each fold; folds are not
  independent replicates. MdAE, MAE and P90 are averaged fold statistics,
  not pooled residual quantiles. `profiles.csv` gives 120 all-key readouts
  and coefficients. `irls.csv` checks all 24 centred full fits with a
  different solver and contact parameterization. The two DC grids use
  different spacings but the same physical blocks and homogeneous reference.
- `results/decisions.csv` has one row per case and policy. Pair indices start
  at zero in increasing port-depth order. The first control always takes
  10.85 and 12.77 m. The second samples two of 18.28, 20.12 and 21.94 m
  uniformly. Uniform sampling uses all 78 pairs. The reported probability
  averages tied completions, not independent draws. A selected pair may
  fall in one layer. No measured response breaks a tie.
- `results/summary.csv` separates equal-case, x and depth means. `gap` is
  the mean absolute shortfall in the true bulk increment and `gap_ratio`
  the mean of case-wise peak-normalized shortfalls. They answer different
  questions. `fixed_pairs.csv` lists all 78 retrospective schedules; four
  pairs tie for both minima (one port in 10–14 and one in 22–26 m).
  They are hindsight comparisons only. `minima.csv`, `changes.csv` and
  `cross.csv` compare the four fitted models; positive reductions favour
  the alternative. There is no test of statistical significance.
- `si/layers.tex` and `si/layers_table.tex` are insertable snippets. In
  `si/` run `tectonic layers_standalone.tex` to rebuild the PDF preview.
  `PUBLIC_FILES.txt` is the publication allowlist and `PUBLIC.sha256`
  covers listed files except itself.

The broad and split templates are fully specified in the companion methods;
their predictions are **not** concentrations or a model of temporal change.
A useful counterexample is x=7 m: all four models selected 27.46 and 29.23 m
at each of the six centre depths. They covered the peak layer only for a
body centred at 28 m. Better electrical prediction need not imply better
physical depth targeting.
