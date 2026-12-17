# Cape Cod electrical update timing

This offline supplement compares the current electrical profile, the preceding eligible profile and a fixed first profile on the same 14 next-day targets. All schedules select two of 13 ports, with equal weight for tied pairs. These are retrospective comparisons, not evidence of historical processing times or a causal intervention.

## Run

Extract this ZIP to an empty directory and work there. Use Python 3.11 or later. Only `run` needs NumPy, tested with Python 3.13.12 and NumPy 2.4.6. No installation, download or electrical refit is performed.

```text
python -B reproduce.py verify
python -B reproduce.py run --q1 ../core-run/study/q1 --out ../private-run
python -B reproduce.py check --out ../private-run
```

Replace the example paths with your own. The input must be **the completed core replay**, not the extracted source package. Use the replay generated from WH_Reproduction.zip (SHA-256 `b2fcc20e408324cb90749cc7fed5036520d4c6899a320fd66b1f341d9296f200`). The output must not yet exist and must be outside both the package and the study tree. Preserve file bytes, including line endings. If a fingerprint differs, check the core replay before retrying with a new destination.

- `verify` checks the manifest, source syntax and agreement between the two aggregate references without accessing the study.
- `run` seals two independently constructed electrical schedules before reading private outcomes. It checks 17 core inputs and compares 210 assignments. The primary calculation uses archived shortfalls. Two checks reconstruct the results independently from derived water observations and from daily water aggregates. The five model rows contain 90 numeric fields. The CSV is checked byte for byte; exact fractions are compared with printed decimals to absolute tolerance 1e−9.
- `check` validates the saved files, hashes, seals and comparisons. It does not rescore the study.

## Read the results

See `delay/results/summary.csv` for the five aggregate rows, `delay/PLAN.md` for the design, `delay/README.md` for column definitions and `independent/Timing_independent.md` for the independent reconstruction. Positive comparator-minus-current differences favour the current profile. Drop-one ranges are sensitivity checks, not confidence intervals. Do not substitute these 14-target results for the original 15-target analysis.

Keep the replay, private outputs and retrieved data separate from this distribution. The underlying Cape Cod observations are from Kamini Singha (2019), HydroShare, DOI 10.4211/hs.d2481d34e4414494a24a0be0f14bd3a1, CC BY-NC 4.0. See the core release’s DATA_AND_RIGHTS.md for terms. This reanalysis implies no endorsement.
