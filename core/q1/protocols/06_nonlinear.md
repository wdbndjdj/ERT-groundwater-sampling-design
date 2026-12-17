# Full forward checks of the off-plane decision

Internal addition 16 December 2026. Retrospective: records 1--5 and the field
switching results for all budgets were already inspected. No nonlinear results
from this simulation existed at design time. Keep controls, failures, polarities
and all noise levels. The cases are designed tests, not estimates of Cape Cod
hydraulic properties. They assess one decision in one geometry, not spatial
resolution at other scales.

## Physical generator and mismatch

Use the Cape Cod geometry and eligible common key list. Independently simulate
unit-current DC conduction on a 0.5 m core mesh with a nominal insulating upper
boundary at 5.5 m and at least 35 m of lateral and basal padding. Full nonlinear
cell conductivities, NOT projected onto the 289-column inversion blocks. Use an
accurate elliptic solve checked by current balance, reciprocity and reflection.
The fitted procedures keep the original 1 m surface-boundary derivatives and
penalties. A separate numerical check uses a coarser 1 m core with z nodes
including the top and all contacts. Retain common half-space-consistent signs
for synthetic before/after responses, report sign failures and verify fit
symmetry on the resulting support.

Truth cases: unit homogeneous and asymmetric background
ln sigma = 0.35 sin((x-7)/4) cos((z-15)/5) + 0.20 sin((y-5)/3+(z-15)/3).
Multiply conductivity by exp(a f) where f is sampled at FINE cell centres.
Use signed log-peak a = ln(1.25), ln(2) for the symmetric-background
left and right screen pair: horizontal Gaussian sd 1.25 m, vertical
7--22.2 m indicator convolved with a Gaussian of sd 0.45 m. Repeat the
stronger case for each side on the asymmetric background. Add a zero-change
control and a left-hand decrease of -ln(2). On the asymmetric background
place a shorter elongated body at x=2, 4.5, 7, 9.5, 12 m at y=5, z=16.43,
with standard deviations (2.2, 1.1, 2.0) m and log peak ln(2).
These are static stress cases, not successive predictions of plume transport.

## Selection check

Use (3,4) for fitting B, I, P. Orientation probes, test groups, both directions
and the four numeric budgets and all keys follow record 5. In each case
score a noise-free fit; also add noise in 100-log response units:
(i) independent Gaussian sd 1, (ii) independent Gaussian sd 3, (iii) iid Gaussian
sd 1 plus electrode-specific zero-mean Gaussian draws sd 4 averaged across the
four contacts, plus a common drift 2 b x where x is the first scaled order
coordinate and b a standard Gaussian draw. Use 128 common random realizations
per noise regime across cases, PCG64 seed 845330. No noise is fitted from field
outcomes; these are sensitivity scales, not instrument specifications. In
each replicate compare the frozen predictions on noisy and noise-free targets,
report selection rates, mean risk, replicate variability and the two-choice
oracle regret. Treat the symmetric-true left and right cases as the only trials
with exact orientation labels. Do not label the shorter body at x=7 as left
or right. Noise-free and noisy refer to synthetic final observations; the
fit and selection share one realization with that observation.

For a clean decision-theoretic benchmark use the full nonlinear homogeneous
left and right responses as two *known* alternative means, independent additive
Gaussian noise of common standard deviation on probes and equal prior odds.
Then the best single measured configuration is the one with the greatest
absolute difference, and the error for a selected set is Phi(-norm(delta)/(2s))
for the matched likelihood rule. This benchmark is not a performance bound
under a third response, correlated errors or the fitted two-template
absolute-loss selection rule. Compare this oracle with the coarse sensitivity
ranking before drawing operational conclusions. Use no post-hoc thresholds.
