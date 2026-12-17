# Farum | offline replay from the selected field inputs

Run in **q1/** in a fresh study workspace. Its sibling ert_stage2/ must
already exist. If using the merged release, build the Maryland tree first
and add the Farum sources to that tree. No Maryland observations, fitted
coefficients or prior sensitivities are read by the Farum calculation.

~~~text
python -B farum_test/run_farum.py --check-inputs
python -B farum_test/run_farum.py --in-place --workers 2
python -B farum_test/run_farum.py --verify
~~~

The first and last commands use only the standard library. The middle
command builds all results in the working copy and refuses existing
outputs. To leave a previous calculation intact, run this **instead**:

~~~text
python -B farum_test/run_farum.py --out Farum-new --workers 2
python -B Farum-new/q1/farum_test/run_farum.py --verify
~~~

Farum-new must not exist. It receives a complete minimal q1/ and a sibling
ert_stage2/ with only six required files. A partial run is not resumed or
merged into another. For an interrupted run choose another new path. The
driver never invokes the optional downloader. Expect the highest memory
use during the refined forward solve, not during the two-worker fits.
Allow at least 8 GiB of free RAM and run the two forward solves sequentially.
The driver sets one thread per numerical library. Reference environment:
64-bit Windows, Python 3.13.12, NumPy 2.4.6, SciPy 1.17.1. One worker is
also accepted. Exact output digests can differ on other builds; keep the
original locks and examine the reconciliation rather than editing a seal.

## Inputs and release layout

- external_eu/farum/selected_tx2.zip contains exactly 21 **unaltered file
  bodies** from the versioned Zenodo inversion inputs. Names, byte counts
  and SHA-256 hashes are in inputs.csv. The ZIP envelope is new; it is
  not the complete original archive. These are DCIP inversion inputs
  containing resistance fields, not raw voltages or previous inversions.
- external_eu/farum/marker_pixels.csv is an archived digitization of the
  two published panels. The replay repeats registration to the nine
  controls, not extraction of pixels from a copyrighted PDF. The events
  and source notes document conflicting end dates and nominal depths.
- The study dependency is just dc3d.py, ertstudy.py, wet_controls.py,
  run_field.py, configs/study.json and configs/inversion.json. The
  production path also uses challenge/common.py and physics/{buried,
  spectral}.py. The protocol is protocols/04_farum.md. Files are pinned
  in farum_test/allowlist.csv, with paths relative to the parent of q1/.
  Its reuse entries are shared dependencies, not alternate versions.
  Include the allowlist itself when copying files.
- audit_farum/SI_Farum.md and audit_farum/si/ are the readable supplement
  and the three frozen short tables. They are comparison targets only.
  Their regenerated versions are written to audit_farum/compact/.
  The original audit manifest and matching/initial_run.json document
  earlier verification history, not fitted inputs.
- The external data folder's SHA256SUMS covers only its distributed
  source files. Its optional alternate M15 audit is not used for the
  main fit; no M15 inputs or derived M15 table are required.

## Replayed stages

| Stage | Calculation |
|---|---|
| 00 | Verify the distribution, source licenses, member roster and exact TX2 bytes. |
| 01 | Reconstruct the 74,981 readings, electrodes, joins, map registration and same-line audit. |
| 02 | Compute the primary operator from the surveyed geometry (194,040 cells). |
| 03 | Compute the refined operator (465,120 cells) and compare projected signatures. |
| 04 | Run all manuscript comparisons, including the 81-shift nested search and support variants. |
| 05 | Independently reconstruct the field inputs, transform, projection and fixed fits by BFGS with piecewise checks. |
| 06 | Rebuild the validation groups and independently recompute all translation ranks and selected fits. |
| 07 | Regenerate the SI tables, reconcile the two implementations and check the archived digests. |

The production path computes both operators anew. The independent fit
uses those same operators; it is not a second PDE solution. Check
farum_test/replay/steps.jsonl for the actual per-process commands, exit
codes and elapsed seconds. Farum.json contains the successful run record.
The strict replay compares the stored SHA-256 for each rebuilt CSV, NPZ
and JSON listed in reference.json. It also pairs the new compact tables
against the frozen SI tables byte for byte. A separate numerical comparison
is recorded in audit_farum/matching/all_differences.csv. Background and
alternative-layout results are retained even when unfavourable.

## Rights and optional complete-archive check

The field data are credited to L. Lévy, R. Thalund-Hansen, T. Bording
and G. Fiandaca (2022), [Zenodo 10.5281/zenodo.7014792](https://doi.org/10.5281/zenodo.7014792).
Derived marker coordinates are credited to L. Lévy et al. (2022),
[Water Resources Research 58, e2022WR032218](https://doi.org/10.1029/2022WR032218),
Figs. 1d and 5. See [full attribution and changes](../external_eu/farum/ATTRIBUTION.md),
[registry evidence](../external_eu/farum/source_rights.json) and
[CC BY 4.0 terms](https://creativecommons.org/licenses/by/4.0/legalcode).
Preserve author credit, notices and the description of changes when
sharing the data or derived tables. The data terms do not grant a license
for unrelated software. Neither a complete article, map, thesis nor any
third-party archive software is included or executed.

The original ZIP is unnecessary for replay. To recheck the 21 source
members against a local copy, or **explicitly request** an online check,
choose one of the following from q1/:

~~~text
python -B external_eu/farum/verify_original.py --archive /path/to/inversion_inputs.zip
python -B external_eu/farum/verify_original.py --download
~~~

The second command downloads the 159,141,202-byte original to a temporary
file and discards it after comparison. Both paths verify its SHA-256 and
repository MD5 and compare the exact selected member bodies with the
release. The preparatory and digitization utilities mentioned in the
data notes are not called by the offline pipeline.

