# Cape Cod | reproducible distributed controls

This entry point reproduces the **fixed-support, primary-operator, 1.25 m**
comparison and fixed-strength reflection check. It is independent of the
Maryland data and of the optional Cape location fits. It does not download
data or select a location. Run with assertions enabled. The reference run used
64-bit Python 3.13.12, NumPy 2.4.6 and SciPy 1.17.1.

## Clean source layout

Retain these paths relative to `q1/`, preserving the sibling `ert_stage2/`:

```text
baselines/   nested.py smooth_transfer.py cape_pilot.py cape_fit.py
             cape_score.py cape_reflection.py cape_verify.py reproduce_cape.py
             CAPE_REFLECTION.md CAPE_RELEASE.md
cape/        operator_cape.py cape_data.py
physics/     buried.py spectral.py
challenge/   common.py
protocols/   02_cape.md 03_orbits.md
../ert_stage2/  ertstudy.py dc3d.py wet_controls.py run_field.py
                configs/study.json configs/inversion.json
```

For source acquisition follow `external_na/README.md`. The minimum extraction
and electrical audit set is `fetch_cape.py`, `biff8_read.py`, `import_cape.py`,
`site_metadata.json` and `audit_cape.py`; keep the data citation and the
acquisition instructions. Original data: K. Singha (2019), HydroShare,
doi:10.4211/hs.d2481d34e4414494a24a0be0f14bd3a1 (CC BY-NC 4.0); experiment:
K. Singha and S. M. Gorelick (2005), doi:10.1029/2004WR003460.
Respect the original terms. Do **not** distribute raw files, imported tables,
key-level records, eligibility, prediction archives, fit caches or entire
working directories. The two directories named `cape` have different purposes:
`q1/cape/` contains geometry code; `q1/baselines/cape/` is generated locally.

## Run

From `q1/`, first prepare and audit the archive locally, if not already done:

```text
python -B external_na/fetch_cape.py
python -B external_na/import_cape.py
python -B external_na/audit_cape.py
```

The four electrical inputs under `external_na/derived/` are `electrodes.csv`,
`geometry.csv`, `resistance.csv` and `surveys.csv`. After import the full
distributed analysis needs one command:

```text
python -B baselines/reproduce_cape.py --workers 3 --prepare-geometry
```

The optional geometry step runs `cape/operator_cape.py primary` followed by
`cape/cape_data.py` only for absent stages. It checks the primary NPZ and JSON
and the four eligibility files (keys, splits, supports and checks). Omit
`--prepare-geometry` when these are already available. Any incomplete stage
must be investigated in a separate clean tree, not silently overwritten.
The driver sets single-thread numerical libraries and allows 1–3 workers.
After an interrupted fit, rerun the same command: completed fold archives
are checked against their signatures and array digests before reuse.
Scoring requires all 198 completed folds. Existing completed score and
reflection outputs are checked and reused. For an entirely new replay use a
fresh copy of the source layout, not a mixture of releases.

Read-only audit of an existing run:

```text
python -B baselines/reproduce_cape.py --verify-only
```

Add `--with-location-check` to either invocation **only** after the independent
location run has created `cape/runs/fixed_primary_1.25_nested/` and
`cape/orbits/fixed_primary_1.25_nested/`. It compares the independent B and K
predictions, aggregated losses and K mirror scores. On a newly computed
reflection stage it also compares the two reflected K predictions directly.
No external location output enters tuning.

## Expected outputs and checks

* `baselines/cape/full/`: fit and selection records, fold/survey/date/phase
  losses and comparisons, plus `checks.json` with source and output hashes.
* `baselines/cape/reflection/`: reflected refits and neutral checks, fold-1
  survey/date/phase comparisons and `checks.json`.
* `baselines/cape/reproduction.json` (or `reproduction_location.json`):
  independent source-to-score audit and post-fit reference check. The
  read-only command prints the audit without creating a new report.

Expect 244,800 source values, 3,144 canonical keys, 3,063 common keys of
which 2,336 are cross-hole, 33 contrasts × 6 outer folds, 13,776 inner
partitions, 440,832 inner fits, 6,336 pooled scores, 1,188 outer refits and
76,699 held-out key instances. These counts include the two flagged surveys
and the pre-salt contrast. The audit reconstructs outcomes from the original
resistance orientation, checks purges and tuning, recomputes 5,940 fold
metrics and 132 fold-1 comparisons, and checks both phase aggregations. Its
112 final regression checks compare all six models' phase MdAEs and all four
mirror comparisons' radii and signed MAE differences under both flag policies
to nine-decimal references (absolute tolerance 0.000002). This numerical
tolerance is not a scientific decision rule. Byte hashes bind a single run;
software versions, line endings and numerical libraries can change hashes.

On the reference host the three-worker fit took 3,106 s starting from zero
cached folds (conservative summed process peak 428 MiB **for fitting**).
Scoring took 7 s, the reflection check 37 s and the standalone audit about
4 s. Allow roughly 53 min after upstream preparation, not a guaranteed
runtime. The separate primary operator and eligibility rebuild took about
26 s on the same host. No timing or pilot output is required for a new run.
