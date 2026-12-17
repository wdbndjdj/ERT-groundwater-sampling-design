# Maryland | What changes when the background can vary in 3-D?

The large t03 improvement against a two-mode background is **not** a large
advantage over a distributed inversion. On the endpoint mask, the three-mode
well model reduces held-out error by 42.27% relative to the two-mode model
but by only 3.71% relative to the tuned flexible background. The latter
advantage occurs in two of five folds, reverses under some single-fold
omissions, and reverses on the fixed seven-window population. The strongest
near-screen contrast on that common population is t04, not t03. Later
windows include clear counterexamples. These are descriptive comparisons
of held-out electrical changes on one monitored array, not a test of unique
plume recovery, a causal attribution or a prospective field forecast.

## Equal-fold errors

Each entry is the arithmetic mean of five held-out medians of absolute error
(MdAE), in units of 100 × natural-log resistance change. Lower is better.
The t03 label denotes t02→t04; all labels refer to flanking surveys, **not**
the centre survey alone. Endpoint masks use the corresponding two surveys;
common uses the same 1,810 keys in each of the seven overlapping windows.

| Mask | Centre | Keys | B | K | Smooth | Background | Informed | Matched |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Endpoint | t03 | 1,932 | 0.91596 | 0.52875 | 0.57108 | 0.54909 | 0.57165 | 0.54144 |
| Endpoint | t09 | 1,947 | 2.77687 | 2.63963 | 2.59655 | 2.79151 | 2.70033 | 2.75589 |
| Common | t03 | 1,810 | 0.90227 | 0.53773 | 0.54192 | 0.53088 | 0.52376 | 0.51896 |
| Common | t04 | 1,810 | 0.56832 | 0.26141 | 0.35628 | 0.34381 | 0.31616 | 0.31649 |
| Common | t05 | 1,810 | 0.14338 | 0.14110 | 0.15328 | 0.14585 | 0.13982 | 0.14234 |
| Common | t09 | 1,810 | 2.85320 | 2.69000 | 2.78042 | 2.86506 | 2.77322 | 2.82576 |
| Common | t10 | 1,810 | 1.89973 | 1.90140 | 1.45045 | 1.45585 | 1.45989 | 1.45989 |
| Common | t11 | 1,810 | 1.61944 | 1.70729 | 1.27185 | 1.26415 | 1.27288 | 1.27288 |
| Common | t12 | 1,810 | 0.51202 | 0.52828 | 0.51574 | 0.51548 | 0.51386 | 0.51323 |

B and K are fixed two- and three-mode predictions. Smooth penalises all
physical directions by the same multiplier of H. Background keeps the B
directions at fixed precision while tuning the remainder. Informed relaxes
the penalty in the residualised well direction and selects its own smoothing
strength. Matched makes the same change **at Background's chosen strength**.
At any finite strength this last comparison changes one direction of the
precision, not the number of estimable blocks. See DESIGN.md for the exact
reduced limits at infinity and the nuisance terms used for all models.

## Gains and stability

Gain is 100(1 − candidate/reference), computed on the aggregates above, not
the mean of fold percentages. Positive means smaller error. The last columns
apply only to Matched versus Background. The range recomputes the aggregate
omitting each fold in turn. It is not a confidence interval.

| Mask / centre | K vs B (%) | K vs Background (%) | Informed vs Background (%) | Matched vs Background (%) | Folds improved | Omit one (%) |
|---|---:|---:|---:|---:|---:|---:|
| Endpoint t03 | 42.27 | 3.71 | −4.11 | 1.39 | 4/5 | 0.63 to 1.96 |
| Endpoint t09 | 4.94 | 5.44 | 3.27 | 1.28 | 3/5 | 0.04 to 1.86 |
| Common t03 | 40.40 | −1.29 | 1.34 | 2.25 | 4/5 | 0.32 to 3.67 |
| Common t04 | 54.00 | 23.97 | 8.04 | 7.95 | 5/5 | 3.47 to 10.26 |
| Common t05 | 1.59 | 3.26 | 4.13 | 2.41 | 5/5 | 1.87 to 2.94 |
| Common t09 | 5.72 | 6.11 | 3.21 | 1.37 | 3/5 | −0.35 to 2.71 |
| Common t10 | −0.09 | −30.60 | −0.28 | −0.28 | 1/5 | −0.39 to −0.21 |
| Common t11 | −5.42 | −35.05 | −0.69 | −0.69 | 2/5 | −1.22 to −0.24 |
| Common t12 | −3.18 | −2.48 | 0.31 | 0.44 | 1/5 | −0.37 to 0.75 |

At endpoint t03, K versus Background gives −7.93% to +13.23% on omission.
At endpoint t09, ordinary Smooth predicts better than K even though K beats
Background. At common t04 the matched MdAE gain of 7.95% is smaller by the
mean-absolute-error metric (2.85%). Common t12 illustrates metric dependence:
Matched improves MdAE by 0.44% but worsens MAE by 0.65%. The full set of
MAE, RMSE and p90 comparisons is retained in full/comparisons.csv.

Background selected the exact B limit in fold 4 of endpoint t09, common t05
and common t09. In those three cases Matched is exactly K, so not every
fold compares two finite-dimensional distributed fits. Informed selected
the K limit once (common t05, fold 4) and the finite upper grid endpoint
three times (both t09 masks in fold 4 and common t12 in fold 5). No other
finite endpoint was selected. The grid was not extended after inspection.

## Translation check at the same background strength

All entries except the omission range are **counts of alternatives with
strictly smaller aggregate error** than the known centre, at the tolerance
defined in SPATIAL_DESIGN.md. The screen is off the alternative grid. The
first four columns use MdAE. The omission count and MAE use all depths.
The 728 candidates are strongly related, not 728 independent tests.

| Mask / centre | All /728 | Same depth /182 | ≥3 m /616 | Same depth ≥3 m /154 | Omit one /728 | MAE /728 |
|---|---:|---:|---:|---:|---:|---:|
| Endpoint t03 | 7 | 4 | 0 | 0 | 4–40 | 0 |
| Endpoint t09 | 14 | 4 | 13 | 3 | 12–164 | 28 |
| Common t03 | 1 | 1 | 0 | 0 | 1–34 | 0 |
| Common t04 | 0 | 0 | 0 | 0 | 0–2 | 1 |
| Common t05 | 52 | 21 | 28 | 10 | 47–86 | 78 |
| Common t09 | 34 | 9 | 23 | 6 | 8–643 | 32 |
| Common t10 | 596 | 153 | 517 | 134 | 562–626 | 612 |
| Common t11 | 692 | 178 | 598 | 151 | 590–713 | 674 |
| Common t12 | 141 | 30 | 120 | 26 | 40–583 | 672 |

The t04 screen score (0.31649075) differs from the nearest high-scoring
alternative at (10, 11, 1.75) m (0.31652530) by only 0.00003455. The known
centre beats all alternatives in just one of the five individual folds;
the numbers beating it are 0, 3, 11, 2 and 2. No alternative ≥3 m away
beats it even on single-fold omission. Thus the aggregate pattern favours
the **vicinity**, not identification of exact coordinates. Changing the
tie tolerance from 10⁻⁶ to 10⁻⁵ in scaled units changes common t05 from
52 better and no ties to 50 better and two ties. With the preference
removed entirely all 728 shifts tie by construction in all 45 cases.
The positions above are diagnostics; none is selected for prediction.

## Checks and scope

The numerical design has 2,347 signed sensitivity rows and 257 columns.
The maximum eligible-row error in the homogeneity identity S1 = −1 is
6.23 × 10⁻¹². Nested fitting used 5,760 inner fits, 270 outer refits and
16,549 held-out prediction rows across repeated windows. Maximum raw versus
rotated prediction discrepancy: 4.30 × 10⁻¹³ or less. Against the earlier
independent IRLS implementation, the largest B/K score discrepancy was
6.59 × 10⁻⁹ or less. The first-fold pilot repeated exactly with all
nontraining labels erased at fixed eligibility. The 32,805 directional
fits have maximum relative gradient below 10⁻⁸; their background and
known-centre predictions match the nested controls within 4.7 × 10⁻¹⁴.

The standalone verification script independently reconstructs signed
resistance from instrument voltage, current and polarity, uses the stored
numerical mesh error, rebuilds all 225 outer and inner partitions, checks
the 1,440 selection options, and recomputes reported metrics and rankings.
The maximum discrepancy in observed endpoint differences is 7.74 × 10⁻¹³
or less. This audit does not independently recompute every forward solve or
every translated model. See audit.json for scope and hashes. The study is
retrospective. No independence or transferability follows from the number
of folds, windows, keys or translations.
