# Maryland field experiment | offline reconstruction and refit

Use the **directory containing q1/** as the working directory. Choose a
short, new output path. Do not run any historical script directly against
the supplied input tree. The single command for the Maryland experiments is:

~~~text
python -B q1/bridge_md/release/run_maryland.py --out MD-new
~~~

The destination must not exist, even if empty. The driver validates the
allowlisted files, creates MD-new/q1 and MD-new/ert_stage2 as siblings,
then runs 25 commands in separate processes. Stages are sequential, using
one BLAS thread per process and up to two computation workers. Add
--workers 1 for serial job pools. Commands, working directories, exit codes
and wall times are in MD-new/steps.jsonl. A successful run writes
MD-new/Maryland.json with versions, comparison counts and total wall time.
A failed step stops the run. Inspect the last command and its diagnostic;
do not change a seal or mix partial outputs with another run.

For an existing run, check the sealed inputs, all 46 upstream files and
reference fingerprints without fitting (standard library only):

~~~text
python -B q1/bridge_md/release/run_maryland.py --verify MD-new
~~~

To copy the portable inputs only, use --out MD-copy --stage-only. The
maintainer switch --worktree is **not** for recipients. It maps the original
project paths in allowlist.csv into the distribution layout, including four
release-specific chemistry files. The allowlist does not hash itself:
copy it too. Source and release paths are relative to the directory
containing q1/. Preserve original bytes, including line endings. Existing
experiment outputs elsewhere in a larger release are never staged.

## Dependencies and scope

The reference environment is 64-bit Windows, Python 3.13.12, NumPy 2.4.6,
SciPy 1.17.1 and openpyxl 3.1.5 (see requirements.txt). No installer,
downloader, GPU or external executable is launched. Matching package
versions alone cannot guarantee identical array bytes across numeric
libraries, platforms or processor builds. This is an **exact replay**:
the upstream mesh export, coverage masks, translated search and baseline
tuning are subject to strict historical byte locks. A failed digest is
not a scientific finding or permission to relax a threshold.

1. Regenerate six numerical products from 40 seed files, including the
   reciprocal pairing, strict folds, model basis and mesh filter. All
   six must match the previous project's SHA-256 values. The legacy
   ertio.py CLI expects a different 28-member collection; rebuild.py
   calls only its local parsing and checking routines. For upstream
   reconstruction alone run python -B q1/bridge_md/rebuild.py --out ert_stage2.
2. Run the complete Maryland challenge (45 outer and 180 inner splits).
   Refit the distributed baselines, export the physical coefficients,
   check the interval API, rerun the conditional spatial controls and
   independently verify the baseline results. Cape Cod, Farum and any
   cross-site commands mentioned in module notes are outside this driver.
3. Regenerate coverage masks, fit, summarise and validate. Check separate
   IRLS witnesses and the SI table. Check the chronology extract against
   the survey clocks. The 3,054 hydrological records are a fixed, audited
   numerical extract, not a fresh import of the optional logger books.
4. Rebuild the location protocol, search and score the fixed far targets
   and audit the selections. The locations depend on the freshly produced
   coverage geometry and fits, not a copy of those arrays.
5. Regenerate chemical labels from the sanitized source, the documented
   site-symbol transcription and the fixed decisions. Refit the three
   intervals, project and score them, then run the chemistry checks. This
   is one complete refit, not a check of a previously supplied model.
   Always include --sanitized with chem_audit.py and check_all.py when
   following the module notes manually; see q1/chemistry/SANITIZED.md.
   Neither a third-party map nor a thesis or journal PDF is required.

The old docs/window_folds.csv and nuisance/heldout.csv are post-fit
cross-checks for the challenge, baselines and coverage. The old
nuisance/{folds,decoys}.csv are reference tables for related geometry
checks, not fitted predictors. No previous q1 predictions, locks generated
by a fit, solver caches or fitted arrays are copied into the new tree.
The input protocols do specify earlier decisions and reference digests.

The reference file contains expected counts and SHA-256 fingerprints, not
model input values. Each CSV is parsed, its complete ordered cell values
re-serialized and hashed, and finite numeric cells counted. Unfiltered CSVs
also have a raw hash after CRLF-to-LF normalization. Only the seconds and
worker_peak_mib fields in baselines/spatial/diagnostics.csv are excluded
from comparison. Text records use LF-normalized hashes; binary arrays use
literal hashes. The baseline runtime manifests are verified by their own
audit rather than compared with old timing and memory records. The clock
extract is an **input** and its derived seven-row summary is recalculated
and checked by the chronology script. The full comparison set is listed
in reference.json.

## Source and changes

Joshua Thompson, Anthony R. Buda, Amy L. Shober, Dimitrios Ntarlagiannis,
Amy S. Collick, Casey Kennedy, Lauren Mosesso, Judith Robinson, Sapana
Pokhrel, John Triantafilis, Michael Reiner, Gordon Folmar, Scott Andres
and Lee Slater (2026). *Data from: Electrical geophysical monitoring of
subsurface solute transport in low-relief agricultural landscapes in
response to a simulated major rainfall event*. Ag Data Commons, v1,
[DOI 10.15482/USDA.ADC/28849928.v1](https://doi.org/10.15482/USDA.ADC/28849928.v1).
[Version record](https://api.figshare.com/v2/articles/28849928/versions/1).
The repository marks v1 [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/).
This designation is not a license for project code or third-party material.
The project does not imply endorsement by the investigators or repository.

inventory.csv in q1/bridge_md records the source IDs, URLs, MD5 values,
original and distributed SHA-256 values and roles. Of 366 deposited members,
22 are selected: 15 survey files, two electrode tables, two notes, the site
instrument schematic used for source identification and two tracer workbooks.
Twenty are unmodified. Two are **derivatives**: we removed the workbook
absolute-path branch and creator/last-modifier fields and repacked their
containers. The data XML, formulas and values were checked separately.
The slim catalogue retains the version, terms, full file roster and folders,
not the depositor's other metadata. See sanitization.json and doi_check.json.
The dated repository verification is not repeated on an offline run.
The separate chemical labels also draw on Thompson et al. (2025), Journal
of Hydrology 646, 132313, DOI 10.1016/j.jhydrol.2024.132313, and Thompson
(2025), Rutgers dissertation, DOI 10.7282/t3-6s06-9467. See the explicit
map/coordinate alternatives, non-detection assumptions and limits in
q1/chemistry/README.md.

## Optional network check

Only these separately requested commands use the network. They require
requests (tested with 2.32.5). The first verifies all 22 deposited files in
memory; the second downloads just the two workbooks and uses the other 20
unmodified files from the seed. Both verify the DOI/version, roster, lengths,
MD5 and original and release SHA-256. A restore writes only into a new
directory and produces the **sanitized** input set by default.

~~~text
python -B q1/bridge_md/retrieve.py --verify-doi --report MD-check.json
python -B q1/bridge_md/retrieve.py --verify-doi --only-workbooks --restore-raw MD-raw
~~~

The explicit --original-workbooks recovery option is only for private
source checking: it restores author and local-path metadata. Never replace
release files with those originals and do not redistribute that directory.

