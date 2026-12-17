# Choosing groundwater sampling depths after injection

Numerical companion for the field, laboratory and simulation analyses.
Read DATA_AND_RIGHTS.md first. This is a controlled archive, not a working
directory. Extract it without converting line endings. Start a terminal in
the directory containing reproduce.py. Use short local paths.

## 1. Check without refitting or network access

    python -B reproduce.py verify

The inventory covers every delivered file except its own index. Compare the
printed SHA-256 of MANIFEST.sha256 against the separate distribution receipt.
The command also checks key identities and selected results, including the
paired classifications in the frozen enumeration and the tank package.
This is an archive check, not independent regeneration of any field fit.
It uses only the Python standard library; use CPython 3.13, not -O.

## 2. Install a clean analysis environment

Use a separate environment OUTSIDE this directory. Example for Windows x64
PowerShell, starting with CPython 3.13.12 installed:

    py -3.13 -m venv ../env
    ../env/Scripts/python.exe -m pip install -r requirements.txt
    ../env/Scripts/python.exe -m pip check

In the remaining examples, python means this interpreter (replace python
with ../env/Scripts/python.exe if necessary). Only the main workflow is
pinned. No Excel, GPU, LaTeX or GIS installation is needed. Optional
standalone utilities that inspect PDF geometry or run OpenCL are not used.
The CPU code recomputes the complete four-configuration enumeration.

## 3. Reconstruct from the observations

A. Network acquisition, only when your use is permitted under the source
terms. This requires access to HydroShare and PANGAEA. No user account or
token is embedded. Source bytes and selected byte ranges are pinned.

    python -B reproduce.py all --workers 8 --out ../run1 --download

B. Offline with all three inputs. Supply exact unmodified files, not a
parent directory or the containing HydroShare archive.

    python -B reproduce.py all --workers 8 --out ../run2 --cape-raw ../cape --tank-cache ../tank --rifle-raw ../rifle.tab

- Cape: geometry.zip, ER_data_files.zip and MLSdata2002.xls side by side;
  see q1/external_na/README.md and RAW.sha256 in that folder.
- Tank: metadata.json, the source workbook ZIP and the eight transport
  metadata blobs with their listed subpaths (tank_reproduction/INPUT_SHA256SUMS).
  The tank_reproduction/README.md explains selective acquisition. A prior
  private run's tank_private/q1/external_lab/tank is a usable cache.
- Rifle: the PANGAEA text export described in q1/external_candidates/sampler/README.md,
  with its leading metadata and original line endings.
- Selected Maryland and Farum inputs ARE bundled. Their provenance, changes,
  attribution and licences are in DATA_AND_RIGHTS.md.

Use a NEW private output path OUT outside this directory, also outside any
prospective public repository. Leave at least 4 GB free for the run in
addition to the software and input copies. The reference host has 32 GB
RAM and 24 logical CPU threads. Use 8 workers as a starting point, 14 on
the reference host. The cap is shared by concurrent chains, with one BLAS
thread per process; CPU utilization is intentionally not constant. Expect
a substantial computation. Nested Cape Cod fits are usually the last step.
Check stdout and OUT/logs/*.stdout for progress. Redirect terminal output
only to a separate file **outside** OUT. No file in the archive is a result
of the new run. The driver will not resume a failed run into a nonempty tree.

## 4. Check the finished run independently

    python -B reproduce.py check --out ../run1

Use the actual output directory in place of ../run1. A successful all creates
COMPLETE.json, a top-level step ledger with per-process stream checksums,
the environment record and a private REPLAY.sha256 index. The separate
check reopens the archive, verifies the ledger, command parameters, order,
exit statuses, log hashes, reference comparisons and the private index.
The private index covers inputs and generated files including logs except
itself, COMPLETE.json, Python bytecode directories and common OS index files.
Keep the tree intact. These consistency checks do not authenticate a
maliciously rewritten run or replace inspection of scientific assumptions.

Each command must return zero. A unit-test report on stderr or an openpyxl
warning about the workbook extension is not itself a failed comparison.
Stop on a changed source hash, failed scientific check or missing range;
obtain the exact source version instead of suppressing safeguards.
The reference build is deliberately strict. Some submodules compare literal
bytes and others compare numerical invariants. Top-level CSV comparisons
use equal row and column order, equal text or numeric closeness with absolute
and relative tolerances of 2e-8. Three typeset tables are checked literally.
Seven figure hashes are recorded and matches reported; other platforms,
libraries or fonts can change PDF bytes. No cross-platform bitwise identity
or permanent repository availability is promised.

## Reading the output

- OUT/study/q1/paper: regenerated vector figures and three table fragments.
  Separate editable manuscript sources contain the prose and captions.
- OUT/study/q1/publication_data: field-site comparisons. The Maryland
  subdriver also creates its required sibling OUT/study/ert_stage2.
- OUT/study/q1/sampling: electrical rankings, shortfall, geometry, rounding
  and tied-pair checks. OUT/study/q1/thresholds contains the private
  frequency curves and rational optimization certificates. See its README.
- OUT/tank_private, OUT/study/q1/external_candidates and OUT/unit_audit:
  laboratory, water-only and independent measurement checks.
- reference/ contains selected compact comparison targets. Results are
  reconstructed in OUT, not copied from these targets for scoring.
  The analytical protocols in q1/protocols are retrospective records, not
  public preregistrations. Older module notes can refer to original research
  directories; the commands in this README govern the integrated run.

Original HydroShare observations, the Rifle table, downloaded caches and
private witness logs must not be added to a public package by copying OUT.
This archive does not grant rights beyond those described in the data
licences. No public repository identifier or software licence is presumed.
