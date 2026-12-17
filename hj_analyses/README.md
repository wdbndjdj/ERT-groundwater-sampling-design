# Follow-up analyses for groundwater sampling after injection

This offline add-on accompanies WH_Reproduction.zip. It covers Cape Cod sampling chronology, restricted feedback, port eligibility, the Maryland location and depth searches, and a Cape Cod reciprocity refit. Its five reference tables contain 140 aggregate rows. Detailed observations, study caches, daily outputs and the XLS reader are supplied separately or generated privately.

## Check the add-on

Extract this ZIP into its own empty directory. In that directory run the following command with Python 3.13 and assertions enabled.

```text
python -B reproduce.py verify
```

This uses the standard library to check file coverage, SHA-256, Python syntax and table dimensions. Compare the printed manifest digest with the distribution receipt when available. This step requires no study data.

## Recompute the five analyses

Use the original `WH_Reproduction.zip` release with SHA-256 `b2fcc20e408324cb90749cc7fed5036520d4c6899a320fd66b1f341d9296f200`. Extract it separately and follow its README to complete the core replay. Before running this add-on, check that run with the original `reproduce.py check --out` command. Work in a private directory with a short path. Use the core environment, tested with Python 3.13.12, NumPy 2.4.6 and SciPy 1.17.1. Provide a local copy of `xlrd-2.0.2-py2.py3-none-any.whl` with SHA-256 `ea762c3d29f4cca48d82df517b6d89fbce4db3107f9d78713e48cd321d5c9aa9`. It is read directly. The add-on installs nothing and makes no network requests.

In the extracted add-on, substitute your own paths for the following sibling directories. The destination must be new and outside the source directories.

```text
python -B reproduce.py run --study ../core-run/study/q1 --release ../core-release --wheel ../xlrd-2.0.2-py2.py3-none-any.whl --out ../private-run
python -B reproduce.py check --out ../private-run
```

`--study` accepts the completed replay directory, its `study` subdirectory, or `study/q1`. The study must retain both `q1` and its sibling `ert_stage2`. `--release` points to the clean original extraction containing `MANIFEST.sha256` and `reproduce.py`. Keep these trees separate. Input fingerprints refer to the original release and reference replay bytes. Different numerical libraries, line endings or versions can cause a mismatch. Investigate the differing inputs before proceeding.

The offline run verifies the original release, reader and selected study inputs, then launches nine commands with a single BLAS thread. It computes the chronology and feedback results from the workbook, checks restricted access and delays, and validates the eligibility certificates using rational arithmetic. The reciprocity test fits primary and filtered models and seals the electrical decisions before scoring the water observations. The Maryland search reuses the 45 eligible fold caches and fits added candidates and remaining folds. Its checker independently reconstructs responses, masks and splits. The new fits may take several minutes. Run logs, per-analysis output folders, `steps.jsonl` and a success receipt `COMPLETE.json` remain in the private destination. A failed command stops the run. Inspect its log before retrying with a fresh destination.

All reference fields are checked exactly except floating-point Maryland error and gain fields and two numeric QC means, where absolute and relative tolerances are 1e-10. The saved-run check reads the output inventory, status ledger, all reference columns and the QC summaries. It does not refit. The day-level timing and eligibility checks use derived comparisons and aggregate controls. No daily records are stored in the reference tables.

## Sources and permissions

The core release describes the data and transformations in `DATA_AND_RIGHTS.md`. Cape Cod observations are from Kamini Singha (2019), [HydroShare](https://doi.org/10.4211/hs.d2481d34e4414494a24a0be0f14bd3a1), [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). Maryland observations are from Thompson et al. (2026), [Ag Data Commons v1](https://doi.org/10.15482/USDA.ADC/28849928.v1), [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/). Comply with the applicable terms and obtain any additional permissions your use requires. Keep retrieved data, study files, daily records and private run directories separate from the release. Source data terms apply to their respective materials. This reanalysis implies no endorsement by the original investigators.
