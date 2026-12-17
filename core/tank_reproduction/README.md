# Controlled sand-tank supplement: reproducibility files

This package rebuilds one laboratory check of transfer to unseen surface lines.
It contains analysis code, an internal decision record and post-outcome
amendment, a short TeX supplement, one original plot and six tables of summary
statistics. It contains **no field or laboratory readings, downloaded data
files, byte-range caches, calibration records or per-reading predictions.**
The package runs without the companion site analyses.

## Source, credit and restrictions

Allan Foster and Kamini Singha (2021), *Data from Foster et al. (2021),
Effects of large-scale heterogeneity and temporally varying hydrologic
processes on estimating immobile pore space: A mesoscale-laboratory
experimental and numerical modeling investigation*. HydroShare.
[Dataset DOI](https://doi.org/10.4211/hs.2a2ccab0b4ff4c9f9be97a9aff4f0b27).
[Resource and files](https://www.hydroshare.org/resource/2a2ccab0b4ff4c9f9be97a9aff4f0b27/).
The resource specifies [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/).
Consult that licence before retrieving or reusing data. For uses outside
its scope obtain appropriate permission. No licence to commercial use of
the source is granted here. Do not include the private work directory in a
public submission. No endorsement by the source authors is implied.

Methods source: A. Foster, A.C. Trautz, D. Bolster, T.H. Illangasekare and
K. Singha (2021), same article title, *Journal of Contaminant Hydrology*,
103811, [article DOI](https://doi.org/10.1016/j.jconhyd.2021.103811),
especially sections 2–3. The log changes, time bins, structural flags,
fitted physical terms, held-line scores, correlations and graphic here are
new analyses, not results attributed to the source authors. Model cell
centres are horizontal proxies, not surveyed injection positions.

## Run from this directory

Use a clean 64-bit Python environment. The reference run used Python
3.13.12 on Windows x86-64 and the versions in `requirements.txt`. Use a
short, writable path on Windows. A fresh work directory, outside the
extracted package, is mandatory: the runner never overwrites a prior run.
Allow a few minutes on a workstation, about 300 MB free disk and 3 GB RAM.
All calculations use a single BLAS thread. Do not pass Python `-O`.

```text
python -B run.py verify
python -m pip install -r requirements.txt
python -B run.py reproduce --download --work ../tank_private
python -B run.py verify --work ../tank_private
```

The first command checks the package, not a rerun. The third obtains public
inputs, runs all models and independent checks, and regenerates all six
tables and the plot. It does not need an account. The fourth reopens and
checks a completed run. Do not use `--download` unless your use of the
source files is authorised. No external software from the dataset is run.

If you already obtained the exact workbook ZIP from the DOI landing page,
reuse it while fetching repository metadata and model ranges live:

```text
python -B run.py reproduce --download --workbook ../3D_tank_well_and_electrode_locations.zip --work ../tank_live
```

For another machine, numerical libraries and PDF font embedding can change
output bytes. Use the explicit numerical mode and a new work directory if
byte equality is not expected. It can reuse the original local input cache
from a previous attempt, even one stopped at an output hash check:

```text
python -B run.py reproduce --cache ../tank_private/q1/external_lab/tank --work ../tank_repeat --numerical
python -B run.py verify --work ../tank_repeat --numerical
```

`--cache` never fetches data. It needs only `metadata.json`, the workbook
ZIP and the eight local files named in `INPUT_SHA256SUMS` under
`transport_metadata/`. It can also be used without `--numerical` for strict
offline replication. Conversely, `--download` can be used with `--numerical`.

## Verified inputs and acquisition

The runner addresses the HydroShare resource ID in the DOI. It checks the
recorded rights and the file inventory, then requests only the following.

* `3D_tank_well_and_electrode_locations.zip` (89,235,123 bytes). Provider
  MD5 `a59b6ae693b8208b80c90647a0031f13`; SHA-256
  `896feb30a70c912985d317211f7ae4054adc2bf0143fe0ad0f078dbdbe79a554`.
  This single ZIP includes the native electrical and handheld EC workbooks,
  finalised sequence and geometry. Do not substitute the separate background
  or other data files.
* `FlowTransportModels.zip` (provider size 751,494,629 bytes, provider MD5
  `964e1eb5fd0aed18074eddf94e31574a`). Only eight public HTTP 206 ranges
  totalling 26,079 bytes are read: ZIP catalogue, headers and three
  compressed text inputs under `FlowTransportModels/dhdl_0.03/density_barriers/`.
  A full response to a range request is rejected. The full ZIP is not
  downloaded or hashed locally. ZIP CRCs and the following uncompressed
  SHA-256 values are checked, in addition to the range hashes.

```text
c1216e983630ca1f034a98be9cb33ecc2c2c04841371c94ba1fdb06119c29320  gv4.dis
30ca8fe56fab9ccbfdf29273ebc80e11f463e73c2bd07651b76be6ccecbc4e39  gv4.wel
5c11e1bc4347835c1c050ac279b52da8973bf3e80426976fce5b27d2d157151e  gvmt4.ssm
```

The distribution adds up to three retries for transient range failures.
It never disables TLS checks or consumes a full-archive reply instead.
Stop on a source mismatch or loss of range support. Do not substitute
recompiled inputs, inferred electrodes or a different release.

## Workflow, outputs and checks

The private run directory contains copied source modules. Paths below are
relative to its `q1/external_lab/tank/` subdirectory. The upstream scripts
in its parent read the workbooks and import the selected transport geometry.
`bounded.py` builds the finite-volume operators. `compare.py` and
`fluid_check.py` evaluate the nominal labels. `instrument.py` implements the
two post hoc exclusion sensitivities. `readback.py` verifies log contrasts,
timestamp grouping, selections, errors and EC correlations, and uses a
second optimisation method on a subset of fits. It reads freshly exported
long-form voltage and current, not an independent copy of the source.
`si_assets.py` writes all aggregate tables and original PDF, PNG and SVG.

* `si/risk.csv`: common-denominator decomposition and direct fixed versus
  translated comparison. Use `setting=main`, `phase=on` or `off_all`;
  `off_early` and `off_late` partition `off_all`. `pre_control` is a
  separate contrast. `nominal_148` is original; `excluded_148` and
  `excluded_152` are post hoc. Never pool them.
* `si/timeline.csv` and `si/held_lines.csv`: components of panels (a) and (c).
  Panel (b) uses `risk.csv`, and (d) uses `si/embedded_ec.csv`.
  `si/spatial_ec.csv` contains spatial rank summaries. `si/controls.csv`
  covers other error summaries, grid and model variations. `M` averages
  the ten best training-ranked translations. All 1,674 rows are summaries.
* `si/tank.tex` contains fixed explanatory text. The runner fills all six
  table rows from the new unrounded risks and checks their typeset values
  against the reference. It places the standalone wrapper alongside the
  rebuilt figure after the fit. With a
  LaTeX installation, change directory to `si/` and run
  `tectonic tank_standalone.tex`. The same command in the package's
  `reference/` directory builds the supplement without acquiring data.
  To insert the fragment elsewhere load `graphicx` and, if needed, define
  `\TankPlot` to point at `tank_check.pdf` before `\input{tank.tex}`.

Strict mode checks the original amendment's six hashes and requires byte
equality of all six regenerated tables and the figure PDF. Numerical mode
retains all source, protocol and input pins. It reports, rather than
requires, original result-file hashes, checks nominal aggregates before
recomputing the sensitivities and verifies no nominal file changed during
them. It requires identical labels, counts and ordering; absolute tolerance
is 1e-7 for floating-point table entries. The plot file must be a PDF;
its byte identity is reported separately. Only the six CSVs, not the PDF
bytes, are the cross-platform numerical targets. In either mode, the
independent readback must verify 296,340 readings, 46 flagged scans, 6,552
fold/model scores, 624 inner decisions and 216 independent refits. It
requires score errors below 1e-9 and prediction discrepancies below 1e-5.
See `readback.json` in the run directory's tank subdirectory.

`SHA256SUMS` covers the shipped code, decisions, input hash list, tables,
figure and TeX files. The unchanged primary and amendment records are
internal retrospective records, not a public preregistration. Their mention
of a previous comparison is historical, not a runtime dependency. The
package includes only the required generic functions from the companion
`wet_controls.py` and `ertstudy.py`, with the fixed Huber cutoff 1.5 and
field precision multiplier 1/64. The public retrieval helper is restricted
to this resource. Other site data and their analysis runners are not used.

