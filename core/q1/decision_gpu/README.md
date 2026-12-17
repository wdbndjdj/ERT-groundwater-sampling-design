# Cape Cod probe check: exact subsets, paired wins and rank ties

This add-on checks already fitted choices in the companion analysis. It is
not a new acquisition, a new model fit to test data, or an independent
replication. The frozen outputs are in `results/` and `joint/`. The two
scope notes specify the analysis and the follow-up.

## Two reproducibility levels

1. **Check the reported tables alone.** In this directory, run
   `python -B verify.py` (Python standard library only). This checks all
   ten CSV hashes, recalculates paired outcomes from the published action
   frequencies and test errors, and reconstructs the date and phase means.
   It cannot validate the underlying measurements or regenerate the choices.
2. **Recompute from the companion analysis on CPU.** Place this directory
   at `work/q1/decision_gpu/` beside the upstream analysis. From `work/q1/`,
   run `python -B decision_gpu/run_cpu.py`. Alternatively, call `run_cpu.py`
   by its full path from any directory. This runs the exact subset check,
   rank policies and paired scoring, rechecks 528 archived rows, and requires
   byte-identical copies of all ten CSVs. It writes only a new `reproduced/`
   below this directory. To run again, add `--out another_name`. Existing
   output directories are rejected, not overwritten.

The tested CPU environment is CPython 3.13.12, NumPy 2.4.6 and SciPy 1.17.1
on 64-bit Windows. No GPU, PyOpenCL, network connection, TeX installation or
driver change is required. The scripts use Python 3.11+ features. Matching
software versions alone do not guarantee bitwise equality across numerical
libraries and platforms. The strict hash test reports a mismatch rather
than silently treating a numerical difference as a match. Keep original
line endings. Elapsed time and backend fields in JSON are not compared
byte for byte.

`COMPANION.sha256` enumerates the 23 pre-existing inputs relative to `work/`,
including six imported routines/configuration files in `ert_stage2/`,
the primary Cape operator, derived inputs and archived scores. It is a
dependency list, **not** a redistribution list. None of these inputs is in
this add-on. Use the companion workflow to obtain and prepare the field data
under the original data terms. This is not a raw-data download pipeline.
Although the CPU path does not load OpenCL, `enumerate4.cl` remains in
the source fingerprint. Do not delete it. Do not run the lower-level
scripts with their historical default output locations.

## What is counted

Each row of `results/comparisons.csv` is one contrast and one direction.
For probe loss difference |y-P| minus |y-I|, means above 1e-10 choose I,
below -1e-10 choose P, and the closed interval between them chooses the
predictive midpoint. The CPU maps binary64 inputs to a common integer
scale. It counts ordered pairs of unordered edges, removes shared-index
collisions, restores double-subtracted repeated edges and divides by six
partitions/orderings per four-set. Direct FP64 enumeration was a separate
check. No exact four-sum fell in the roundoff guard bands. The 3,001,629,376
four-sets are summed across tasks, not independent replicates. The recorded
1,024 draws reuse index sequences for a given direction and support size.

`joint/tasks.csv` has two budgets (1 and 4) and four matched-budget policies:

- `uniform_exact`: all singletons or all four-sets, each equally likely.
- `uniform_recorded`: all singletons or the archived 1,024 random draws.
- `separation_key`: descending geometry score rounded to 12 decimals,
  breaking ties by ascending canonical key.
- `separation_lottery`: uniform over all completions of a tied cutoff
  cluster; each realization observes exactly the stated number of probes.

`joint/rank_clusters.csv` records the cutoff cluster for each task and
budget. Only `joint/auxiliary_*.csv` contain the deterministic fractional
policy. For r remaining slots among m tied keys, every tied key is observed
with weight r/m before a **single** decision. Consequently, `cutoff` is
not necessarily `observed_probes`: a split cluster needs 2 rather than 1 or
5 rather than 4 probes here. This is not an average of lottery outcomes.

`p_I`, `p_mid` and `p_P` describe the selection. In each `p_XY` outcome,
X compares the selected prediction with the midpoint and Y with background
model B on the same test rows. W/T/L mean lower/equal/higher MAE.
`p_win_both` is WW; `p_tie_best` is WT + TW + TT; `p_lose_any` includes any
L; `p_undefined` is retained separately (zero here). Choosing the midpoint
can still lose to B. Conditional rates for actions never selected are
undefined and are not estimated. `expected_MAE` is reported separately;
joint wins are not signs of differences of averaged errors.

All task tables retain both flagged contrasts. Date summaries omit
`t0721_1` and `t0723_1` and average survey-direction tasks within each
design and date. Phase summaries average dates equally: pre-control (one),
near (days 0-2; three), passage (days 3-5; three), late (day 6 onward;
nine). The pre-control is a separate contrast, not a salt-passage replicate.
No statistical independence across dates or draws is assumed.

## Publication files

`PUBLIC_FILES.txt` is the path allowlist relative to this folder.
`PUBLIC.sha256` hashes every listed file except itself. Diagnostic working
copies, original measurement files, operator archives, build logs and
temporary previews are excluded. `VERIFICATION.txt` records the successful
CPU run and an intentional collision check. The two TeX snippets in `si/`
are independently insertable; `probe_standalone.pdf` previews both together.
