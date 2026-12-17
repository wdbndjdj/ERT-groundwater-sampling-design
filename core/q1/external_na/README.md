# Cape Cod F626: retrieve, reconstruct and check

K. Singha (2019), *Data from Singha and Gorelick (2005), Saline tracer visualized with electrical resistivity tomography: field scale spatial moment analysis*. HydroShare. [Dataset DOI 10.4211/hs.d2481d34e4414494a24a0be0f14bd3a1](https://doi.org/10.4211/hs.d2481d34e4414494a24a0be0f14bd3a1). [Resource record](https://www.hydroshare.org/resource/d2481d34e4414494a24a0be0f14bd3a1/). **Source data: [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/).** Cite this source and observe the licence, including attribution, indication of changes and noncommercial scope. Obtain permission when needed for reuse beyond its terms. No commercial redistribution rights are granted here. These data terms are separate from any licence for the new code. The original observations are not bundled. The new work extracts and reformats the measurements, checks geometry and timing, and calculates water-sample summaries and sensitivity analyses.

## Run one of these commands

Use Python 3.10 or newer (standard library only), assertions enabled. Run inside this directory. To use downstream default paths, place external_na at the same directory level as the Cape analysis modules. No Excel, credentials, macros, archived inversions or downloaded code are required.

    python -B rebuild.py --download
    python -B rebuild.py --raw "/path/to/originals"
    python -B rebuild.py --zip "/path/to/repository-bag.zip"

The first command uses the fixed resource ID from the DOI, queries the public HydroShare inventory and downloads three source files to raw/. It verifies the advertised sizes and MD5 values, then checks actual bytes against pinned lengths, MD5 and SHA-256. It can reuse verified files. The other commands are offline. With no argument the offline default is raw/ next to the script. For --raw supply this exact set of filenames in the specified directory:

- geometry.zip (8,160 bytes)
- ER_data_files.zip (7,393,405 bytes)
- MLSdata2002.xls (242,176 bytes)

For --zip use a single **outer** ZIP containing those three files unchanged, optionally inside folders. An official bag or a locally created wrapper can contain unrelated files; they will not be extracted. Exactly one matching member per name is required. A single electrical ZIP without its geometry and water inputs is insufficient. The hashes cover the three original files, not the wrapper. All interfaces check the same fixed inputs before parsing. See RAW.sha256 (relative to this directory) and fetch_cape.py. Stop on a mismatch; do not update the pins to make an altered file pass.

## Locally generated outputs

Run in a clean copy or supply --output-root PATH for separate results; files with matching output names are rewritten. The --download cache always lives next to this script. Do not redistribute generated measurement tables with a code-only release.

- derived/: 10 files including audit.json with input and output digests. There are 96 electrodes, 7,200 rows per survey, two backgrounds, 32 monitoring workbooks, 3,600 within-block reciprocal pairs and 3,144 canonical keys. Join geometry.csv and resistance.csv by one-based row_id. Survey IDs in surveys.csv label resistance columns. The composite workbook serves only as a consistency check. The import retains suspect observations; eligibility belongs to downstream analyses.
- water_analysis/: 8 files including water_audit.json. Only water.csv and water_channels.csv enter these summaries. Missing measurements remain missing. The 15-depth sampler and OUTLET are not independent experiments. The 1,920 combinations of references, increments and consecutive-observation rules describe sensitivity, not replicate tests.
- hydro_time_results/: 8 files including water_only.json, filename_join.json and clock_report.json. water_days.py uses only the two water files, attach_dates.py adds only ZIP member names, and clock_audit.py verifies workbook timing metadata. In monitor_dates.csv C denotes the central 16.43 m port, A the complete 15-port mean, O the pumped outlet. H = elevated, L = below threshold, ? = sensitivity disagreement, NA = unavailable or unclassified. See hydro_time/PLAN.md. Header time scenarios are illustrations, not measured bounds.
- CODE.sha256 lists hashes for the supplied code and supporting files. Numerical geometry factors and JSON line endings can vary with platform. Input hashes never change.

This entry point reconstructs the **input layer**, not downstream electrical model scores. Script-level alternatives after obtaining the data are import_cape.py and audit_cape.py, then water_markers.py and audit_water.py. The elapsed-hour origin is not an independent valve record. The water annotations are retrospective, and neither calendar groups nor a moving reference identify a plume.

## Related sources

- Singha and Gorelick (2005), *Water Resources Research* 41, W05023, [10.1029/2004WR003460](https://doi.org/10.1029/2004WR003460), Fig. 2 and paragraphs 7–8, 20, 26, 36–41 and 50: site, rates, timing, hydraulic assumptions.
- Singha and Gorelick (2006), *Geophysics* 71(3), G83–G91, [10.1190/1.2194900](https://doi.org/10.1190/1.2194900), Fig. 3: the central observation at a reported depth of 16.4 m.
- Singha, Binley, Lane and Gorelick (2003), SAGEEP, [10.4133/1.2923190](https://doi.org/10.4133/1.2923190), earlier account of test operations.
