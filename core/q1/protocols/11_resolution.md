# Does the apparent sampling advantage survive a change of vertical support?

Retrospective stress test, 16 December 2026. The original electrical and water
comparisons (07–10), the 4 m near-tie and the performance of a static upper
template are known. No blinding, registration or data-driven selection of a
preferred grid is claimed. This is a test of representation, not evidence
that field resolution increases when numerical blocks get thinner.

1. Keep the 1 m forward core, horizontal cells, observations and masks of 09.
Rebuild a common operator with 1 m vertical inversion blocks between 6 and 30 m.
Check aggregation into the existing 4 m operator by summing groups of four
sensitivity columns. Recompute the physical templates for 4, 2 and 1 m blocks.
For all three, fix the coefficient penalty in each model to its own original 4 m
matrix; keep every nuisance term and precision. This avoids changing the prior
scale merely because the number of blocks changes. Keep the model dimensions,
screen intervals and Gaussian smoothing lengths. Check template additivity.
2. Refit B, K, Z and ZK in the 30 current-versus-reference surveys and their six
complementary well-pair folds. Record electrical errors and recover the original
4 m results. For the full fits rank the 13 ports by their containing block means.
Also evaluate the idealized smooth vertical interval directly at each port
using the fitted net slab coefficients, without a new fit and without changing
the horizontal weights. This alternative readout is not extra data or a finer
forward solution. Assess a fixed positive upper-interval template at each
support. Check the coefficients and action file before water scoring.
3. For each support report next-date mean shortfall at k=1,2,4 using rule 07,
equal weights on tied sets and reference eight-decimal rounding. Tabulate the
number of distinct choices, the mean when retaining the first date's action,
and differences against K and the static upper term. Keep all outcomes.
For k=2 additionally run 4, 6, 10, 12 decimal and unrounded values. Report
the numerical resolution tested, not a preferred number of decimals or a
recommended sampling depth. No testing or tuning against the target data.
