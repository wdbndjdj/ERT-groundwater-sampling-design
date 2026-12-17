# Independent check of electrical update timing

**Pass.** The independent reconstruction matched all 210 source dates, targets and pair distributions and all 90 numeric fields of the timing summary at its reported precision. It also matched the original 70 current shortfalls and 10 alignment means. The arithmetic used exact fractions.

Mean shortfall (µS/cm) on the same 14 targets. A positive difference favours the current profile. Differences were computed before rounding.

| Model | Current | Previous | First | Previous − current | First − current |
|:--|--:|--:|--:|--:|--:|
| K | 81.30 | 81.30 | 81.30 | 0.00 | 0.00 |
| Z | 48.32 | 48.32 | 48.32 | 0.00 | 0.00 |
| ZK | 48.32 | 89.25 | 203.05 | 40.93 | 154.73 |
| F | 80.30 | 80.08 | 81.30 | −0.21 | 1.00 |
| Smooth | 131.64 | 131.86 | 244.89 | 0.21 | 113.25 |

The previous profile came from the preceding eligible electrical date, one day earlier in ten cases and two days earlier in four. For ZK, three distributions changed but only one shortfall differed. Omitting one target at a time gave a previous-minus-current range of 0.00–44.08 µS/cm. For Z, one distribution changed without changing any shortfall. These retrospective contrasts do not establish when results would have been available in the field.

## Reproduce

Use Python 3.11 or later with the standard library. Run from this directory, substituting the location of a completed core replay. The seal must be a new private file. Preserve the script bytes when extracting the package.

```text
python -B freeze_choices.py --q1 ../core-run/study/q1 --seal ../private-choices.json
python -B check_timing.py --q1 ../core-run/study/q1 --seal ../private-choices.json --expect Timing_independent.json
```

The first command averages all signed electrical repeats by date, rounds to eight decimals, and enumerates all 78 pairs. Every pair maximizing the sum of its two rounded scores gets equal weight. The second command verifies the seal before reading archived water aggregates. Counts and extrema recover the five pooled reference observations per port because each reference day had at most two. Target medians are for the day after the decision, not the source date. Archived shortfalls are used only for checks after scoring. No raw workbook or precomputed opportunity table is needed.

The independent results were saved before comparison with the timing analysis. Its reference summary has SHA-256 `c7aac100a149b6ff97598b9f28dfbc46bed4c15c64c87e92e352591332e6b4ef`. The JSON report retains exact means, counts and leave-one-out ranges. Keep the private choice seal and the replay tree out of the release.
