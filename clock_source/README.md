# Cape Cod sampling: timing of water profiles and electrical surveys

The vector graphic `clock_comparison.pdf` is 160 × 77 mm. Insert it at full width. The figure number and caption belong outside the graphic; `caption.tex` contains the English caption body, without a number or a LaTeX wrapper. The two panels show different retrospective comparisons from the same saline tracer release. Their means have different denominators; they are not a head-to-head comparison.

## Rebuild from aggregate inputs

Use Python with Matplotlib and its usual dependencies. Tested with Python 3.13.12, Matplotlib 3.10.9 and NumPy 2.4.6. DejaVu Sans is included with Matplotlib. The independent PDF check additionally uses PyMuPDF 1.28.2. From this directory, run:

```text
python -B make_clock.py --water chronology2.csv --electrical summary.csv --out replay.pdf --report replay.json
python -B verify_clock.py replay.pdf
```

The plotter checks SHA-256 before consuming either CSV. It accepts copies of the verified inputs at any path. Preserve the CSV bytes, including line endings. Running `python -B make_clock.py` without arguments rebuilds the figure in place. Pass `--preview replay.png` for an optional raster preview. The PDF contains only vector marks and embedded text. No internet connection, LaTeX engine, external fonts, workbook or daily records are needed to draw the figure.

## Inputs and conventions

- **Water:** `chronology2.csv` is the unmodified `reference/chronology2.csv` member of `WH_HJ_Analyses.zip`. It matched the archive manifest at extraction. The source archive SHA-256 was `c0e0242d0cc2b5b2d1e5a740b0853d2f3e25e201deb07a7f8c5147789321d605`. The archived file has 23 aggregate rows. The figure uses only `latest_day_lag*` and `latest_sample_lag*`. Their `mean_shortfall_exact` values are rational numbers, with 15 target dates per estimate.
- **Electrical:** `summary.csv` is the unmodified five-row output from `delay/results/summary.csv`, checked against the independent verification digest. It uses `current`, `previous` and `first` for K, Z, ZK, F and Smooth, with 14 common dates per estimate. “Prior” means the preceding eligible decision, not necessarily the preceding calendar day. “First” holds the first date’s pair distribution fixed, not one randomly selected pair.
- **Source observations:** Singha (2019), Cape Cod field record, [HydroShare](https://doi.org/10.4211/hs.d2481d34e4414494a24a0be0f14bd3a1), [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). These are aggregate results of a retrospective reanalysis. No per-date readings, choices or other private records are included.

Mean shortfall is the positive rise in daily median specific conductance at the most responsive eligible port minus the expected larger positive rise at the two selected ports, averaged across target dates. The reference is the pre-salt median at each port. Scores are in µS cm⁻¹. Lower is better. Both plots use the same horizontal scale. Symbol shape and vertical offset distinguish equal or nearly equal results; only horizontal position encodes the mean. Display labels round to two decimals; the positions use the unrounded input values.

For water-based choices, each cutoff is the start of the target day minus the indicated lag. Only earlier profiles are eligible. Latest date uses the available port medians on the last represented date; Single profile uses the most recent complete profile. A missing reference or predictor triggers the source analysis’s uniform-pair fallback. At 18 and 36 h no single-profile scenario was evaluated: the dashes are not zeroes. No points are interpolated. For electrical choices, the first decision has no predecessor and is excluded from the common comparison. Every schedule is scored on the day after the decision, not the day after the source profile.

## Verification

`input_summary.json` records input fingerprints, field names, denominators, absent cells and all labels. The optional `verify_clock.py` checks the 27 plotted values and shapes against the two CSVs without importing the plotting script, plus both untested cells, panel labels, dimensions, font embedding and absence of raster images. A second build in the tested environment was byte-identical. Different rendering libraries can produce different PDF bytes; compare the independent checks as well as the digest. `MANIFEST.sha256` lists the distribution files other than the manifest itself.

