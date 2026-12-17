# Did the estimated conductivity changes rank bromide detections above nondetections?

**Result.** Using the pre-injection to next-morning contrast, the distributed background model did not rank bromide detections above their neighbours more often than the distance-only control. Both won **0 of 4** within-row comparisons under the site-map linkage. Across the whole plot the conductivity-change ranking agreed with only **2 of 50** detected–nondetected pairs, compared with **44 of 50** using proximity to the surveyed injection well. Higher positive conductivity change was fixed as the prediction direction; these two wins must not be turned into 48 by reversing the score.

This is an endpoint stress test. A measurement setting changed between the pre-injection scan and the next-morning scan. The precise sampling times are missing; the site paper reports both morning sampling and a nominal 24 h delay. A local groundwater sample, a spatially averaged electrical perturbation and a training-fold composite are different quantities. The low agreement does not show that bromide reduced conductivity, disprove transport at the site, or establish an instrument artefact.

## Decision and data

The [decision record](COMPARISON_PLAN.md) was hashed before the three intervals were evaluated. Site geometry, chemical observations, the earlier electrical study and the distance-only answer were already known. This was a retrospective protocol lock, **not** an independent preregistration. Model fitting receives no chemistry outcomes. All temporal, model and sampling variants were generated and sealed before the comparison program opened the labels.

The [field-source audit](README.md) distinguishes the 5/15 count in Thompson et al. (2025), the five shaded symbols on the author's dissertation map, the 45 spreadsheet rows, and the contested MP6 location. With the map correspondence, the detected wells are MP1, MP2, MP3, MP6 and MP9. The alternative uses MP4 instead of MP6. The reduced analysis omits MP4 and MP6. All three use identical electrical fits. Detection is not a concentration change, and no zero or missing concentration is used to supply a negative label.

| Contrast | Instrument Date, 2022 (no time-zone conversion) | Time field | Eligible of 2,347 | Role |
|---|---|---|---:|---|
| t01 → t11 | Jun 20 16:14–17:25 → Jun 22 08:35–09:03 | 250 → 200 | 1,949 | Focal, settings differ |
| t08 → t11 | Jun 21 13:24–13:52 → Jun 22 08:35–09:03 | 200 → 200 | 1,946 | Same setting; starts during sprinkling |
| t01 → t12 | Jun 20 16:14–17:25 → Jun 22 13:22–13:50 | 250 → 200 | 1,882 | Afternoon timing sensitivity |

Each interval uses both endpoints' original quality checks and the numerical geometry test. No common-mask intersection is imposed across these three intervals. The response is the difference in reciprocal-pair means of 100 ln|R|, later minus earlier. The signed conductivity sensitivity and the O/E nuisance functions follow the companion distributed baseline. Five outer training fits exclude electrodes shared with their test folds; each uses four similarly purged validation folds for electrical tuning. The mean of the five physical vectors, **not** acquisition-order or electrode terms, is sampled at the surveyed stations. This is not leave-one-sampler-out validation, and the electrical training sets overlap.

Each vector has 256 interior blocks (8 × 8 × 4) plus an exterior coefficient. For trilinear sampling the centres are at 0.35, 1.075, 1.90 and 2.925 m depth. Only the deepest requested depth, 3.05 m, is clipped to the last centre. The signed station score is the mean over the eight listed depths, with maximum as a separate sensitivity. The alternative is the value of each enclosing block at the original depth. The two coordinates of each sampler lie within the horizontal centre bounds. The exterior is never interpolated. The smooth, background and informed families use the companion precision operators; the two reduced controls are B (uniform and shallow) and K (B plus the well component). An extra matched family in the generic numerical archive is not scored here.

## Fixed results

| Linkage, t01 → t11 background | Same-row wins, model / distance | Global wins, model / distance | AUC, model / distance |
|---|---:|---:|---:|
| Map (MP6) | 0/4 · 0/4 | 2/50 · 44/50 | 0.040 · 0.880 |
| Sheet XY (MP4) | 2/4 · 2/4 | 8/50 · 46/50 | 0.160 · 0.920 |
| Exclude both | 0/2 · 0/2 | 2/36 · 33/36 | 0.056 · 0.917 |

Only the second and third rows mix detections with nondetections. In the second row the MP6 score was 4.872 versus 7.020 and 5.958 at MP4 and MP5; in the third the MP9 score was 6.076 versus 8.319 and 7.584 at MP7 and MP8 (units: 100 Δln σ). The model therefore did not recover the relative ranking of either detected station within its row. The alternative linkage changes the second-row ordering comparison but does not improve upon the distance comparator. The displayed station predictions are rounded; scoring used full precision.

With two informative rows there are only nine conditional reallocations. Every one scores at least as highly as the observed map allocation for the focal model; the coordinate alternative gives 6/9. The corresponding figures for the *difference* from distance are 9/9 under both linkages. These are finite descriptive ranks, not tests based on 50 independent pairs. Retain only the four unconflicted positives and the reported count of five detections: over all eleven possible fifth sites, background AUC is 0.04–0.28, distance AUC 0.70–0.92, and the **paired AUC difference is −0.84 to −0.44**. The model thus trails distance even if the fifth site is entirely unresolved under these conditions. Removing the reported count as well would leave no identified negative set in the workbook.

### Sensitivities that do not replace the focal test

| Contrast | Model | Within-row credit / 4 | Global AUC |
|---|---|---:|---:|
| t01 → t11 | B | 2 (four ties) | 0.50 |
| t01 → t11 | K | 0 | 0.88 |
| t01 → t11 | smooth | 0 | 0.28 |
| t01 → t11 | background | 0 | 0.04 |
| t01 → t11 | informed | 0 | 0.12 |
| t08 → t11 | background | 2 | 0.10 |
| t01 → t12 | background | 0 | 0.14 |

These rows use the map linkage, centre interpolation and depth means. B cannot distinguish any two sites at a given depth; its two points reflect ties, not successful discrimination. K's good global score matches the distance control and carries no within-row wins. The same-setting contrast starts after injection and during sprinkling; its direction is **not** a total tracer inventory. The afternoon alternative does not solve the sampling-time ambiguity.

For t01 → t11 with map linkage, the two depth summaries (mean, maximum) give background AUC (0.04, 0.08) under trilinear interpolation and (0.06, 0.00) under enclosing blocks. The within-row result remains 0/4 throughout. Enclosing blocks collapse 15 station locations to nine horizontal block columns. Three within-row station pairs tie in the background block score: MP1–MP2, MP7–MP8 and MP11–MP12. All have the same binary status within each such pair, hence none contributes a half-credit to the four map comparisons. Separately, among co-detected samples at identical depths the focal model orders 11/22 correctly, or 8/12 without the disputed profile, versus 19/22 or 9/12 for distance. These orders use workbook magnitudes, not missing zeros or the discrepant plotted maxima.

## Reproduction

The surrounding project must include the original study and the sibling baseline implementation, in particular `DESIGN.md`, `nested.py`, `interval_api.py`, and `smooth_transfer.py`. Python, NumPy, SciPy and openpyxl are required. No Internet connection is needed for these checks. From this directory:

```text
python -B check_all.py --source ../../ert_stage2 --baselines ../baselines
python -B check_all.py --source ../../ert_stage2 --baselines ../baselines --refit
```

The second command also refits all three intervals in a temporary directory and checks exact CSV replay in the original numerical environment. Slight differences in other BLAS or compiler builds can change floating-point bytes. To refit elsewhere without overwriting the supplied results, supply fresh paths and add the appropriate `--source` and `--baselines` to the first three commands:

```text
python -B fit_intervals.py --out NEW_MODELS
python -B compare_intervals.py --models NEW_MODELS --out NEW_RESULTS --project
python -B compare_intervals.py --models NEW_MODELS --out NEW_RESULTS --score
python -B validate_transfer.py --models NEW_MODELS --out NEW_RESULTS
```

[Interval eligibility and settings](models/intervals.csv), [fold diagnostics](models/diagnostics.csv), [tuning ledger](models/tuning.csv), [physical vectors](models/folds.csv), [sampling rules](transfer/projection/sampling.csv), [three focal rows](transfer/scored/focal.csv), [all 180 rows](transfer/scored/summary.csv), [bounds](transfer/scored/bounds.csv), [same-row ties](transfer/scored/all_row_ties.csv), [co-detected comparisons](transfer/scored/positive_summary.csv). The three NPZ files are readable using `numpy.load(path, allow_pickle=False)`; their indices are zero based. Folds, endpoint masks, settings, eligibility, full inner paths and held-out electrical predictions are included.

The independent numerical audit computes a second interpolation on each fold before averaging and checks midrank U statistics instead of directly counting station wins. All 3,600 scores agreed to at most 7.11 × 10⁻¹⁵ absolute error. All 180 full and within-row summaries, tie counts and output hashes passed. The original run used one BLAS thread and about 241 MiB peak memory for fitting.

| Stage | SHA-256 |
|---|---|
| Chemical labels, `tables/chem_lock.json` | `7e14bda6cbc3dd61aee8b1ebb9189905974b58f3ea386ec5fe4e0920937bf7e7` |
| Analysis decision, `decision.json` | `e8988cdf062cc7b2599b9e2a7f3a63b9d6520b4f05ae16a453cae9b4f5a58161` |
| Model manifest | `7aa1a73ab3560ce17424fd206bc26f045a255da07b0211ab52fc47f0b8dbea99` |
| 30 projection grids, manifest before linkage | `32534f515343b129c6d3c0871b7c32ce87273a2b732786bb03b1026a9cc9608b` |
| Linked score manifest | `36e9873984274cfd2f8275fe9480cf845a783682c667f5b02b340be8b87b0df9` |
