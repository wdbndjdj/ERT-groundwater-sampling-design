# Independent sampling audit: clean entry point

Run from `q1`, with Python 3.10 or newer, standard library only, assertions enabled. No network, spreadsheet software, third-party package or installed project package is needed. The audit uses a private temporary subdirectory of `audit_cape/water_sampling/` for the regenerated catalogue and removes it on exit. No existing audit output is read. The source directory must be writable. Keep the original line endings of the plans and protocols.

## Minimal input set

Copy only the **15 keys** of `source_sha256` in [SOURCES.json](SOURCES.json), retaining paths relative to `q1`. These are 12 audit scripts or plan files and the three project protocols. The JSON manifest and this document are optional instructions, not executable inputs. Provide the original **unmodified** `external_na/raw/MLSdata2002.xls` locally, or use `--workbook PATH`. The raw SHA-256 is checked in the parser. This is a narrow BIFF8 reader for that exact workbook, not a general Excel parser.

Original observations: K. Singha (2019), HydroShare, DOI 10.4211/hs.d2481d34e4414494a24a0be0f14bd3a1, CC BY-NC 4.0. The scripts derive new calendar targets, decisions and diagnostics. Do not include raw measurements, reconstructed data tables, intermediate fit files or generated outputs in the code-only source manifest.

## Two modes

```text
python -S -B -X utf8 audit_cape/water_sampling/check.py
python -S -B -X utf8 audit_cape/water_sampling/check.py --production
```

The first command works without a `sampling/` directory. It regenerates the geometry **before** opening the water workbook, verifies every family via two enumerations, and evaluates the controls and date-specific hindsight minima with rational arithmetic. It verifies 1,369 family-by-date scores over eight settings. All dates derive from the defined monitoring calendar, not a new electrical data extraction. The pooled reference includes the five available measurements during 11–15 July 2002 at each retained port.

The second command adds the finished electrical readback and the direct comparison against protocol 09. Keep the three production source files and 15 generated records listed in the manifest for identity checks and comparison. No production module is imported. It validates current sidecar hashes, all 315 rounded selections from 07 against a canonical selection digest, 833 electrical utility and hit calculations by a separate maximum-CDF method, and 45 affine fits at the sampler. It reconstructs 60 daily and 16 phase summaries from the 720 outer-fold and 120 full-profile exports, all 180 selections, 37 catalogue entries, 1,369 opportunities, 476 fitted daily scores, 32 summaries and 40 paired-deletion comparisons. The latter delete one or two adjacent **decision dates**, not necessarily consecutive calendar dates. It does not refit the electrical inverse problem or validate survey acquisition times.

Both commands emit JSON to stdout on success and exit nonzero on a failed check. To write a report, append `--output audit_cape/water_sampling/recheck.json` with a **new** filename. The tool refuses to overwrite an existing file. For idempotent orchestration, capture stdout instead. The numerical tolerance for production score comparison is an absolute 1e-10; integer counts, calendar identities and permitted subset families match exactly.

## Identity and reproducibility

The original authoring scripts `electrical_readback.py` and `depth/floors.py` retain the original machine-specific, bytewise seals for their historical direct invocations. Clean replay imports individual calculation functions, not those invocations. It verifies each catalogue by hashing its contents as canonical JSON with sorted keys and no insignificant whitespace. The geometric digest covers all coordinates, classes, port indices and tied subsets. The 07 digest covers the complete rounded subset family for every model/date/budget. This permits regenerated sidecars with different line endings or field ordering while rejecting a changed selection. Native unrounded priorities remain a separate numerical diagnostic; they are not substituted into the primary analysis.

In a fresh source-only tree, both modes succeeded. Reformatting the electrical lock preserved the numerical report, whereas a deliberately changed summary regret and a truncated copy of the workbook were rejected. The working evidence is in `CLEAN_TEST.json` and `clean_report.json`. All 56 numerical cells in the accompanying `sampling_si.tex` were checked against those calculations. The historical checks and explanatory tables in `README.md` describe the earlier 07/08 stage; this document specifies the minimal release interface for 07–09.
