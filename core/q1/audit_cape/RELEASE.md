# Code-only release: reciprocal (R5) and geometric-probe checks

The working directory for every command and every path in [RELEASE.json](RELEASE.json) is `q1`. Use **only** the 30 keys of `source_sha256` as the source allow-list: 23 audit files, `challenge/common.py` and six files in the sibling `../ert_stage2/` tree. Preserve relative positions **and original bytes**, including line endings of the hashed plans. For one check alone take the corresponding groups in `code_and_metadata`, including `both` and, for R5, `r5_imports`. The manifest and this note are optional documentation. The executable checks do not import the full audit tree. Do not use the older local `CHECKSUMS.sha256`, `r5_manifest.py`, or a recursive directory copy as a release manifest.

## Before running

- Process the Cape Cod archive and build the primary operator. Both checks read only the four generated CSVs in `external_na/derived/` listed in the manifest and `cape/operators/primary.npz` at this stage. No network access is needed for either check. Field source: K. Singha (2019), HydroShare, DOI 10.4211/hs.d2481d34e4414494a24a0be0f14bd3a1, CC BY-NC 4.0; these scripts perform a new extraction-dependent analysis. Generate all measurements, operators, and fit archives locally. None are code-release files.
- **R5** scoring additionally needs the existing primary `cape/runs/fixed_primary_1.25_nested/` *per-fold* archives (33 contrasts × 6 folds = 198 archive files, with the full inner scores and grid predictions) and five primary symmetry-corrected orbit CSVs. Keep those primary archives until scoring finishes. Aggregate tables alone cannot substitute for them. The independent R5 layout and refits do not read the primary predictions.
- **Probes** additionally require the refined operator. Only `compare.py` requires the seven corresponding `decision/field/` CSVs. Probe replay reconstructs the strict mask itself; it does not require R5 folds, primary fit archives, orbit scores, or previous audit results.
- Use Python with NumPy, SciPy and pandas, assertions on (no `-O`, no `PYTHONOPTIMIZE`); use a fresh output tree. The original implementation ran with Python 3.12.16 / NumPy 2.3.5 / pandas 3.0.1 for the main runner and probes, and Python 3.13.12 / NumPy 2.4.6 / SciPy 1.17.1 for the fast R5 solve. A single environment with all three packages needs no interpreter option. No TeX engine, CUDA, spreadsheet engine or installed project package is required.

## Entry points, in order within each check

```text
python -B -X utf8 audit_cape/run_reciprocal.py --workers 2

python -B -X utf8 audit_cape/probe/replay.py
python -B -X utf8 audit_cape/probe/compare.py
python -B -X utf8 audit_cape/probe/ties.py
python -B -X utf8 audit_cape/probe/render.py
```

The two groups can run in either order. The runner sets single-thread numerical-library limits and calls `r5_layout.py`, `r5_run.py`, `r5_verify.py`, `r5_score.py`, `r5_review.py`, `r5_table.py` with checked subprocess statuses. Allowed worker counts: 1, 2, 3. If SciPy lives elsewhere, append `--fast-python` followed by the **absolute path** to its Python executable (only the fast solve uses it; subprocess working directory is `q1/audit_cape`). No absolute data path is required. Do not use `--resume` in a clean reproduction; it can reuse local fitted archives.

## Evidence to retain locally

- `audit_cape/r5/{layout,verification,score_checks,table_verification}.json`, `comparison.csv`, `decomposition.csv`, and `reciprocity_table.tex`. The restricted support has 2,620 keys. The full run fits 1,570,023 inner candidates. Independent IRLS checks cover every outer split and all candidates on three specified inner validation cases, not every inner fit. The 24 comparison records include both flag policies.
- `audit_cape/probe/{design_checks,matches,tie_checks}.json`, `tie_summary.csv`, `direction_tie_summary.csv`, and the four rendered table pairs. The expanded replay covers 792 ordered splits and 7,194 feasible decisions. Among 3,597 feasible separation-ranked cases, 693 allow alternative boundary subsets and 182 change the vote between extreme numberings. These are overlapping contrasts, not independent trials.
- Verification records and fit archives are generated outputs. Do not redistribute source measurements, reconstructed responses, fit caches or the working tree. The separate code-only water audit has its own manifest under `water_sampling/`.

## Clean replay record

The command sequences above were exercised in a fresh directory containing only the listed code and generated prerequisites. No local R5 fit or probe result was copied in. The runner rebuilt all 198 restricted archives without resuming. All five commands exited successfully. Six verification JSON files and the five typeset table sources were byte-identical to the original audit on the recorded environment. `RELEASE_TEST.json` records the comparisons and durations. These byte comparisons are run-specific, not a portability requirement across library versions.
