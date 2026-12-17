# Does spending one coefficient on depth change the attainable decisions?

Retrospective follow-up, 16 December 2026. The 07/08 water and electrical scores
are KNOWN, including the near-flat top of the delivery interval and preference of
the full water-profile persistence control. Do not describe this test as a blind
trial or use its results to select new splits, widths, information sets or schedules.
No score for a split-interval forward fit has yet been calculated.

The horizontal K basis adds one degree of freedom to B without changing the
span of vertical profiles available at a single borehole. Spend that degree of
freedom on a depth contrast instead: Z consists of a uniform term and two
laterally extensive smoothed intervals dividing the *published delivery
length* in half at 14.6 m (7--14.6 and 14.6--22.2). This is a deterministic
stress test, not a hydraulic boundary or an estimate of delivery by depth.
Compare B, K, Z and ZK (Z plus the two horizontal well terms, one for each half).
All have the same H projection, nuisance features, unscaled precision, Huber
criterion, grid, port support and score units. Check nesting by reconstructing
the original columns. No hyperparameters or port scores are used in the fits.

1. Repeat the 30 dates' files used in 07 (30 surveys on 15 days), using only
the same reference and current file. For each fixed model report the electrical
error on the six unseen borehole pairs after fitting the complementary borehole
pair, without using the held contacts in any calibration. Give MdAE, MAE, 90th
percentile and all phases with the original date weights. Refit each of the
four models on the complete survey before reading the next day's water. Store
the fit, basis and score hashes. Confirm B,K against 07.

2. Preserve the same two-port utility, daylight-independent calendar pairing,
background and prescribed checks of 07. At one multilevel borehole B and K
use only the unsplit profile plus an intercept. Z and ZK admit arbitrary mixtures
of the two vertical halves, again with an intercept. Compare the electrical
rankings and water decisions. No claim that vertical splitting, distributed
smoothness or prescribing a well improves prediction automatically. Show
prospective controls and hindsight-only comparators separately.

3. Compute attainable actions before water scores. For discrete profiles use
the two layer averages rounded separately to eight decimals as finite integer
features. Enumerate all open angular sectors, their bounding rays and the zero
vector of vertical coefficients, averaging uniformly over tied completions.
Verify the partition on independent directions. Report the optimistic minimum
regret among these action distributions on each date and the gap to that floor
for the actual policies, after verifying every observed policy is represented.
The two rounded split features need not sum exactly to the separately rounded
unsplit profile. Check that the coarser feasible actions are a subset before
comparing minima. Repeat with one and four samples and with no clipping. In
addition report the exact-order case for the nominal unsplit template,
where a vanishingly small feature difference can reverse the relative order
of methods. No ranking chosen by breaking ties on measured water.

The exercise determines whether changing the fitted basis can change which
sampling actions are possible at this sampler. Hindsight policies are not
implementable and their performance is not an information bound on arbitrary
use of measurements. Do not attribute changes to transport, assume a common
petrophysical law, or treat calendar days as independent replicates.
