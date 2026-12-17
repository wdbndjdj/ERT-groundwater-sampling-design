# Fixed Maryland chemical comparison: decision record, 16 December 2026

This is a retrospective reanalysis. The raw chemistry, site geometry, problem with the
MP6 coordinates, reported detection map, distance-only results and prior electrical
study design are known. The three endpoint contrasts below have not been fitted to or
scored against these labels by this analyst. This plan is hashed before their joint
evaluation. It does not claim preregistration or blind discovery.

**One focal test.** Compare the background model to the negative horizontal-distance
control on t01 → t11, using the map correspondence, trilinear interpolation and mean
over the eight sheet depths. The score of interest is the four tie-adjusted within-row
comparisons (row 2 and row 3 only); also report global station AUC. Larger 100 Δln σ
predicts greater support of detection. No sign selection, temporal alignment search,
λ selection by chemistry, or model choice based on scan-to-sample scores. The physical
coefficient average is a descriptive composite of training fits and not validated at
independent sites. The five training subsets overlap.

**Endpoint choices and interpretation.** t01 is pre-injection (20 June 16:14–17:25);
t11 is the only scan during the reported sampling morning (22 June 08:35–09:03).
The instrument Time settings differ (250 versus 200); no unit or equivalence is assumed.
This is a deliberately confounded stress test, not evidence for concentration recovery.
Repeat t08 → t11 (200 vs 200) as a same-setting change since a survey during sprinkling;
it is not the cumulative tracer effect. Repeat t01 → t12 (250 vs 200) as an alternative
post-rain clock window (22 June 13:22–13:50), without claiming exact 24 h timing.
The 24 h statement and morning statement in the source do not establish per-port clocks.
No other temporal endpoint or time-dependent factor is eligible.

**Fits.** Follow the Maryland seven-window procedure using both endpoint quality masks
and the numerical geometry mask, not a triple-window or seven-window common intersection.
Use the signed derivative of log resistance magnitude and the mean of the two reciprocal
100 ln|R| readings at each endpoint (right minus left); no elapsed-time division. Include
the same O and E order and electrode nuisance terms in every fit. O and E never enter
the station field. Outer five pre-existing strict electrode folds; within each training
set use the same four purged inner splits, Huber loss, metric H, λ grid, reduced limits,
and equal-inner-fold MdAE tuning as the distributed baseline. Fit B (base), K (well),
smooth, background, informed. B, K, smooth and informed are sensitivity checks only.
No extra model family or post-hoc variant can replace the focal comparison.

**Sampling.** Average the five physical vectors with equal weights before any interpolation.
Retain the 257th exterior parameter in the saved coefficients but do not interpolate it.
The first 256 centres are 8 × 8 × 4, in xyz order with depth increasing fastest. Use
survey locations translated as in tables/site_grid.csv, not the injection icon.
Use successively nested linear differences, so that a constant field remains exactly
constant; no horizontal extrapolation. Clip depths above the final centre in numerical
value (3.05 m clips to 2.925 m). Report the original enclosing piecewise-constant block
as a sensitivity, including the resulting within-row ties. No smoothing, depth weights,
or interpolation across the exterior. Equal arithmetic mean across the eight fixed
depths is primary; maximum is supplemental. Identical scalar scores receive half credit.

**Output and bounds.** Record all 3 × 5 × 2 × 2 combinations for map, xy and agreed
links, without ranking them to select a winner. Show the negative-distance comparator,
within-row differences, full tie counts, the nine conditional assignments (three for
agreed), worst linkages, and supportive same-depth positive-only pairs. Co-detection
orders are descriptive only and do not turn absent measurements into zeros. Keep the
coefficient, eligibility, fold, tuning and algorithm provenance. Rebuild and hash all
sampling grids **before** loading chemical labels for scoring.
