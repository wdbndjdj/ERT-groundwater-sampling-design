# Distributed inversion controls

This directory tests whether a fixed, independently documented near-screen
template helps once the background is allowed to vary across the 3-D mesh.
It contains two different electrical contrasts: short flanking-survey
changes in Maryland and cumulative changes from the recent background in
Cape Cod. The gains are not estimates of the same time interval or a
well-location error. No chemical measurement, flow direction or measured
arrival time enters the fitter.

* DESIGN.md and SPATIAL_DESIGN.md document the Maryland selection and
  translation protocols. RESULTS.md gives the results, including reversals.
* API.md describes the two-endpoint Maryland loader and the standalone
  matrix solver. The archived standard windows do not depend on what
  custom intervals a later caller chooses to analyse.
* For Cape Cod read ../protocols/02_cape.md, ../protocols/03_orbits.md and
  CAPE_REFLECTION.md. The reflection diagnostic is not a selection rule.

## Layout, requirements and provenance

Use Python ≥3.11 and the study's NumPy/SciPy environment. The archived
Maryland run used Python 3.13.12, NumPy 2.4.6 and SciPy 1.17.1. Run commands
from this directory with bytecode writes disabled. The study loaders cap
numerical-library threads at one before importing NumPy. For an interactive
host, restart it with those thread limits first; see API.md.

Inputs are resolved relative to these scripts. The expected study layout is
work/ert_stage2 beside work/q1, with this directory at work/q1/baselines.
The Maryland source is the archived processing of USDA Ag Data Commons
10.15482/USDA.ADC/28849928.v1. It must include data/derived, the mesh
filter, strict fold catalogue, basis, model/configuration files and
docs/window_folds.csv. Reference scores are verification targets, not
predictors. All primary inputs and outputs are bound to SHA-256 digests.
The independent-source Cape preparation, licensing and required numerical
inputs are described below. The scripts make no network requests.

## Maryland | rerun

With prepared inputs and the archived results present, use fresh names:

    python -B run.py --out rerun
    python -B export_physical.py --results rerun --out refit
    python -B check_api.py --results rerun --physical refit
    python -B spatial.py --prior full --out translated --workers 2
    python -B verify.py

For a clean tree without results, use the default directories instead:

    python -B run.py
    python -B export_physical.py
    python -B check_api.py
    python -B spatial.py --workers 2
    python -B verify.py

The optional historical pilot, python -B pilot.py, writes pilot/ and should
be run only in a fresh copy without that archive. The main scripts reject
existing output directories. The source location can be overridden with
--source on the main commands. The independent verification accepts --base,
--phys and --spat for alternate outputs; the API check accepts --results and
--physical. Reproducibility checks intentionally distinguish content hashes
from numerical agreement. In particular, spatial.py requires the **exact
archived** tuning-table digest stated in SPATIAL_DESIGN.md. Different
linear-algebra libraries can change that digest without changing a decision.
Do not edit the digest or silently substitute changed choices. For a
fresh computation where the unselected validation scores differ in their
last digits, an alternate numerical-reproduction entry point is available:

    python -B replay_spatial.py --prior rerun --out spatial_replay
    python -B verify.py --base rerun --phys refit --spat spatial_replay

The separate, serial replay rechecks the validation scores, reconstructs
the winners, and compares the SHA-256 of **all 135 chosen penalties** to
the original canonical choices before running the same direction solver.
It aborts if even one strength changes. It records both the original and
the local table digests rather than passing off a numerical replication as
a byte-identical one. The fixed-strength protocol and archived spatial.py
are unchanged. For a clean tree with default paths, use --prior full and
--out spatial rather than rerun and spatial_replay.

### Result files

* full/splits.csv gives global outer and inner supports and ordered key
  hashes, with inner=0 for the outer partition. full/inner.csv and
  full/tuning.csv retain every candidate and selection; full/fits.csv and
  full/predictions.csv retain all refits and held-out errors' inputs.
  full/means.csv and full/comparisons.csv are aggregate summaries.
* physical/coefficients.csv contains 257 physical coefficients per outer
  refit in the order of physical/blocks.csv, independently fitted in raw
  coordinates. No acquisition term is folded into these vectors.
* spatial/directions.csv retains the per-fold MdAEs and MAEs for the
  documented centre and 728 alternatives. summary.csv and foldwise.csv
  use tolerance-aware comparisons. neutral.csv reports the single-fit
  no-preference control, not 729 independent computations.
* checks.json in each directory retains input/output hashes and numerical
  checks. audit.json is the separate standard-library verification report.
  The audit reconstructs responses from current, voltage and polarity;
  neither it nor the direction rankings constitute a new field validation.

## Cape Cod | rerun without any model cache

Data: K. Singha (2019), Data from Singha and Gorelick (2005), HydroShare,
DOI 10.4211/hs.d2481d34e4414494a24a0be0f14bd3a1 (CC BY-NC 4.0). Related
field study: K. Singha and S. M. Gorelick (2005), Water Resources Research
41, W05023, DOI 10.1029/2004WR003460. This analysis derives new electrical
contrasts and predictive model comparisons; it does not reuse figures.

Follow ../external_na/README.md for retrieval, import, attribution and audit.
The inputs here are ../external_na/derived/{electrodes,geometry,resistance,
surveys}.csv. Run python -B operator_cape.py primary and then
python -B cape_data.py from ../cape to create operators/primary.npz and
eligibility/splits.csv. Required sibling
code is ../physics, ../challenge/common.py and the shared ERT routines in
../../ert_stage2. No absolute local project path is embedded. Once these
inputs are ready, from this directory run:

    python -B cape_fit.py --workers 3
    python -B cape_score.py
    python -B cape_reflection.py
    python -B cape_verify.py

Alternatively, for the last two lines use the following **instead**, when the
independent fixed-primary location and symmetry analyses are available:

    python -B cape_reflection.py --anchor ../cape/runs/fixed_primary_1.25_nested
    python -B cape_verify.py --anchor ../cape/runs/fixed_primary_1.25_nested --orbit ../cape/orbits/fixed_primary_1.25_nested --save cape/audit.json

The optional --anchor and --orbit comparisons check separate predictions,
supports and aggregate scores after fitting. They never enter selection.
The optional one-split timing
pilot (python -B cape_pilot.py) requires that cape/pilot not yet exist
and is not required for a full recomputation. Score and reflection outputs
default to cape/full and cape/reflection. Use --out with a new simple child
name for a repeat score pass. The main fit always repeats the timing case
as a packed-label job; when pilot records are present, their 32 options
and 24 outer metric values are checked after all jobs finish.

### Cache and separation of training from scoring

The **local-only cache is optional acceleration, not a prerequisite**.
Starting with no cape/cache directory triggers all 198 outer problems
from the prepared measurements and geometry. Run the same fit command to
resume an interruption. An input-byte or geometry change creates a different
cache namespace. The key includes code, protocol and data file hashes,
signed array content, grid, library versions, QC masks, all outer and inner
indices and packed training labels. Every completed file is reopened,
checked against its logical array digest and job signature, and independently
checked for pooled and group medians, chosen λ, coverage and gradient before
use. Files are published by a same-directory rename after validation.
An invalid cache aborts instead of silently being treated as a result.

Each worker receives the predictors, precomputed splits and its packed
outer-training vector. Stored validation predictions allow independent
recomputation of all pooled inner errors. No observation vector is stored
in a worker file. Only after the complete job index and all file hashes
are checked does cape_score.py access the held-out observations for scoring.
The coordinator verifies electrode and whole-well separation at the outer
level and each electrode purge in the nested procedure.

The 33 survey contrasts each have six complementary cross-hole tests;
single-hole keys may enter training only. The fixed support is conditional
on measured QC of the 30 unflagged surveys and the recent background. The
two flagged contrasts and the pre-salt contrast additionally require their
own validity. Score the six folds equally within each survey, surveys
equally within each date and dates equally within each phase. Compare the
ratios of aggregated losses, not averages of individual percentages.
The main and include_flags series retain the pre-salt contrast.

### Cape result tables

* cape/full/folds.csv uses B and K for the reduced models and the same
  descriptive names as the Maryland tables for the four distributed
  controls. fits.csv and inner_splits.csv give model dimensions, support
  hashes and convergence. tuning.csv retains pooled and equal-group
  medians; only the former determine selection.
* cape/full/{surveys,dates,phases}.csv gives the ordered aggregates.
  comparisons_*.csv uses the same eight directed model comparisons as
  Maryland, retaining negative gains. Omit-date ranges are descriptive
  arithmetic checks, not confidence intervals.
* cape/reflection/{surveys,dates,phases}.csv compares the two orientations
  in **fold 1 only**. The neutral background has D=0 and blank agreement.
  diagnostics.csv and neutral.csv retain direct fixed-λ refits and the
  independent odd/even identities, including the fold-6 self-check. For
  fold-1 K, Informed and Matched, H_even_projection is (u+'Hv+)/ν+,
  conditional_odd_attenuation is λν+/(τ+λν+) (one at the exact K limit),
  and mean_abs_odd_design is the mean absolute S_test u−. Their product in
  absolute value is D. This is an algebraic identity, not a fixed
  proportional reduction relative to a separately fitted K model: the
  estimated even projection itself varies with the prior.
* cape_verify.py independently reconstructs the measured signs, grouped
  log-resistances, memberships and purges using raw-orientation factors,
  the upstream machine acceptability mask and canonical electrode sets.
  It checks pooled medians, scores and reflection summaries from the
  stored prediction cache. It does not run another forward solve.

### What to distribute

Retain the scripts, protocols, appropriate attribution, source-retrieval
instructions, independent checks and derived summaries. Do not treat local
inputs or caches as unrestricted redistribution material. In particular,
the Cape source is CC BY-NC: do not bundle its imported measurement files,
the hidden-label data tree, fit caches or arrays of key-level predictions in
a public release by default. Preserve the data producers' terms and provide
the upstream DOI and preparation instructions. A script-only copy needs the
prepared inputs described above; it is not a self-contained offline dataset.
