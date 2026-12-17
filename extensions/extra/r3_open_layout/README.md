# Independent R3 layout and action check

With Python 3 and NumPy, point the script at a directory containing the original, unmodified `geometry.zip` and `R3_inversions.zip`:

```text
python audit_r3.py ZIP_DIRECTORY
```

The script verifies the ZIP hashes, reads no water measurements and prints aggregate JSON only. Compare with `expected.json`. A failed check exits nonzero. No source data are included.

**Conditional reconstruction, not an archive specification.** Of six rectangular axis orders, only x, y, z (fastest last) matches the exact repeated planes in all 40 full and 7 shortened files. All 13 same-date comparisons favor offset 10 without relative flips under both raw and log mean absolute differences. The shortened files are not literal crops. Increasing depth assumes that `_notop` omits the shallow end. Shared horizontal signs remain unresolved but do not affect the profile at (7,5).

**Action check.** Dates, exclusions and depths are fixed in the script. From the 15 July 2002 reference, average 100 times the log ratio (reference/current) over four central cells and all same-day files. Round each port to eight decimals, then enumerate unordered pairs. The digest checks 98 decisions against a prior independent calculation, not water outcomes. All were untied. The 30-file series used three pairs and switched three times in 15 decisions. The 26-file subset, eight complete days and center interpolation agreed on shared dates. Reversals diagnose encoding only.
