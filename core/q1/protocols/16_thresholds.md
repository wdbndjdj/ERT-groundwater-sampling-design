# Thresholds and the value of changing depths: retrospective diagnostic

16 December 2026. The primary Cape Cod shortfalls, time histories, pair
frequencies, feedback results, other budgets, a reversal on normalizing
each day by its own maximum, and the tank and Rifle aggregate comparisons
are known. This record precedes computation of the threshold envelopes
and LPs, not inspection of the outcomes. No hypothesis test or external
validation is intended. Do not optimize the electrical fit or replace the
primary endpoint according to the following results.

Question: does any bounded, nondecreasing valuation of the largest
captured positive increment distinguish a given schedule from every
fixed pair? Keep the target, data support, timing and pair laws unchanged.
For each threshold s >= 0 compute the weighted proportion H(s) of
occasions on which the largest captured positive increment is STRICTLY
GREATER THAN s, averaging over ties or policy randomization at each
occasion, not thresholding a mean. Include zero, every distinct strictly
positive response and the last (all zero) column. The exact ordered
breakpoints are sufficient. Integrating H over s must recover the average
captured increase, and integrating the difference from the all-depth
curve must recover the absolute mean shortfall. At a common threshold,
the difference in detection frequencies has no units.

Compute D = min_x max_s [H_schedule(s) - sum_e x_e H_e(s)] over a
single distribution x on fixed pairs (the same distribution on every
date, drawn once or with the same marginal law). Include the vacuous
last column so that D>=0. Its finite-game dual maximizes, over mixtures
of the threshold indicators, the schedule's reward minus the largest
reward of any one fixed pair. Thus D=0 certifies a weakly dominating
static mixture for the empirical outcome distribution; D>0 certifies
some bounded increasing utility with a positive advantage over every
fixed pair, not an advantage for all such utilities. Check both sides by
explicit certificates against all columns and all pure pairs. Also
report the number of unmixed pairs that weakly dominate at every
threshold, the best excess over the separately optimized fixed pair at
each threshold (the pure-threshold lower bound), and the mean absolute
shortfall. This comparison is retrospective and does not identify a
prospectively optimal threshold or a causal effect of updating.

Primary: 15 equally weighted Cape Cod target dates, 13 in-domain ports,
two monitored depths, original 4 m block, eight decimals. All 78 fixed
pairs. Test B, K, F, Z, ZK, smooth, the upper-interval rule, a uniform
pair and full current-profile persistence. Include the two-port feedback
policies on four and thirteen ports under strict and day-close clocks
when available. Do not let the controls see future visits. Report equal
gain and shift of ordering as such. Check at least K/Z/upper on all
six block/point and grid representations. Interpret the depth of the
full-profile comparator as information cost, not an equally cheap policy.

Independent boundary records, kept separate from the field result:
use the existing tank six-well panel with transition weighting and
the Rifle equal-well panel. For each: test updates, held-first choices,
uniform, previous full profile and all three fixed pairs, and the two-only
feedback at Rifle. Use all three common fixed pairs; additionally allow
a different fixed mixture at each well and constrain the same mixture
of threshold indicators to value all wells in that record. These
comparisons do not pool units. A fixed-by-well comparison means the
partition into wells stays fixed over time. Neither the tank nor Rifle
is a second field electrical-to-sampling trial.

No individual water observations in the public distribution. Curve
data and witnesses can be regenerated locally. Store aggregate summaries
and check ranks, signs, LP feasibility and numerical duality. Display
no p-values. If a planned secondary curve cannot be reconstructed,
report the omission and its reason. Permit dual witnesses to be
nonunique; do not present them as operational thresholds.
