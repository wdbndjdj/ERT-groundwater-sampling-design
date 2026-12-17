# Discriminating a reflected pair with a second subset of data

Internal addition, 16 December 2026 UTC. This is an exploratory reanalysis, not
preregistration. The full-pair I and P errors, phase summaries, and metadata,
including the distribution of available depths, were already inspected. No
split-depth or cross-single-hole switching errors have been calculated. Report all
directions, including nontransfer or reversal. No new chemical claim.

Physical task: commissioning two off-plane strings could expose the ambiguity of
a two-string section. Can a few *paired configurations*, rather than all raw new
readings, guide which of two frozen predictions to use on different electrodes?
This is a conditional replay, not a proposed acquisition time saving. Present
both the geometric resolution of the I/P choice (ideal case) and the consequence
for actual prediction (where both may be wrong). No refitting of the two models,
so extra observations can choose an orientation, not change a magnitude.

## Final test separated before inspecting the probe readings

Reuse Cape Cod fold 1. Fit I and P on (3,4) as in the main comparison including
same-string data. They give identical training traces. Use the original reference,
calendar phases, flags and common support; do not use an inner validation outcome
to define I or P. Restrict the cross-hole (1,2) test to two disjoint groups of
complete 12-level blocks 7--18 m and 19--30 m depth. A configuration must have
ALL FOUR electrodes in the relevant group. Predict one block from an orientation
selected by additional observations on the other; reverse the roles. Mixed-depth
examples discarded from both roles here are retained in the original pair test.
Report both directions equally; no acquisition order is inferred. Alternative:
allow only single-hole keys on 1 for selection and only single-hole keys on 2 for
testing, and reverse. These keys were not scored in the main evaluation. No shared
electrode allowed among template fit, orientation selection and final test.
Independent of fitting, also score the starting no-local model B as a check.

Order the selector rows by |S(g_I-g_P)| descending, with ascending canonical key
for ties up to 12 decimal places. Under identical I/P amplitudes and prediction
noise this maximizes the two-model separation for any one row. To prevent dependence
on a fortuitous loss function, solve the literal two-choice problem on the observed
probes by minimum sum absolute error. If tied within 1e-10 log units per selected
key, use the equal predictive midpoint. Compare with the fixed I and P responses,
the midpoint, a uniformly drawn subset of the same size and B. Use budgets 1, 4, 12,
32 and all available probes. Enumerate all individual probes for the one-row
uniform comparison; use 1024 random permutations per direction (PCG64 seed
764918 + direction, identical index permutations across dates at a given sample
size), without replacement, for larger budgets. Do NOT treat subsets as replicates.
Primary display all budgets; the smallest is the one-probe decision and the largest
is an information check. No selection on final outcomes. Score by MAE, as for D,
not MdAE. Use the original equal survey, equal date averages. Compute also the
loss of a perfect two-choice oracle and the toy upper opportunity relative to
midpoint; never count the oracle as an available comparator. The minimum over two
endpoints can exceed midpoint loss.

## Boundaries

A single informative probe is optimal only under a two-state model with symmetric
noise and equal noise scale, not correlated error or a mixed plume. Quantify the
mean distance of observations to the pointwise interval spanned by the two frozen
predictions, E=(L_I+L_P)/2-D. Unlike the signed preference this is nonnegative and
captures shared misfit. Compare the same assignments without order/gain parameters
and on the refined mesh; significance testing and post hoc budget optimization
are out of scope. Use the half-space phase-sensitive results with simulated
nonlinear changes under a separate, explicitly defined noise design.
