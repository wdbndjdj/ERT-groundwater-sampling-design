# Synthetic layer selection under fixed electrical models

Internal retrospective extension, 16 December 2026. No preregistration or blind
validation is claimed. The water-decision results, electrical geometry and old
nonlinear tests were known. A check of the archived fine-grid conductivity
states, before any new fits, found that the seven net interval contrasts
have one signed shape and the five positive short bodies have another; the
short-body maximum never leaves 14–18 m. A fixed choice in that band is
therefore uninformative as a test of layer discrimination. Do not fit the old
states for this claim. The new calculation is a separate **linear electrical
illustration**, not a nonlinear extension, a simulated water sample, or an
estimate of a hydraulic variable. This record precedes forming and fitting the
new responses. Do not move the widths, centres, amplitude, grid, sample support,
readout, penalties, controls or reported comparisons after seeing the outcomes.

## Known net fields and electrical responses

Use the axes of the existing 8 × 6 × 6 physical block model (2 × 2 × 4 m),
exterior change zero. At y=5 m, use each of the previous five body abscissae
2, 4.5, 7, 9.5, 12 m and **all six block mid-depths** 8, 12, 16, 20, 24,
28 m, once each. Use the old Gaussian standard deviations (2.2, 1.1, 2 m).
Scale the log-conductivity direction by the previously used weak nominal
contrast, 100 ln(1.25), at its continuous centre, before truncation and averaging.
Use exact volume-mean Gaussian integrals for every interior block. The
ground-truth sampler profile is the average over the four model blocks touching
(7,5) m in each 4 m interval, repeated for the 13 physically mapped ports.
This is a signed bulk log-conductivity increment, in 100 Δln σ units, not a
point value, fluid conductivity, recovered mass, concentration, or travel time.
Report **every** profile, peak and peak layer. Distinct x positions can have
substantially different amplitudes but the same normalized profile; do not
treat the 30 cases as independent vertical patterns.

Generate noiseless tangent responses with the archived 0.5 m DC operator
(refined), fit with the 1 m primary operator. These spacings refer to the DC
discretization, not the physical blocks. The geometry, homogeneous reference,
upper boundary and block support are shared; this is not independent physics.
There is neither a nonlinear solve nor a new finite-contrast forward claim.
Use the intersection of the two geometry-only operator masks (3,138 of 3,144
canonical keys), not measured data availability, to avoid field outcomes. Read
electrode and acquisition-order geometry plus the port names and depths only.
Do not read observed resistances, measured water values, or prior fitted scores.

## Fits, decision, controls and comparisons

Use the fixed B, K, Z, ZK models of test 09. B has uniform and broad interval
terms, K adds the prescribed localized well column. Z splits the broad interval
at 14.6 m; ZK adds its two well-localized counterparts. Keep the same precision
projection divided by 64, robust Huber cutoff 1.5, order and training-only
electrode terms. Do not select or tune a model from held-out errors. For each
case and model use all six held-out borehole pairs, excluding every held-out
electrode from training. Record each test median absolute error, MAE and 90th
percentile and give equal weight to the six fold scores. Separately refit all
eligible electrical rows for the sampler decision, omitting nuisance terms
from the readout. Compare the largest signed predicted values at the 13 ports;
round to eight decimal places. Select two distinct ports and average all
completions of a tie at the cutoff. Multiple ports can share a layer. The
true gradients are not used in the fits or in breaking ties.

For each case, report the probability of covering its unique highest physical
layer and the expected maximum true increment at the selected ports. Shortfall
equals the true peak minus that expected maximum. Report both absolute shortfall
and its ratio to the case peak; averaging ratios is not the ratio of averages.
Report individual, x-specific, depth-specific and equal-case summaries. Compare
with all 78 pairs uniformly, the fixed upper-interval column alone (z1), and
symmetrically the lower alone (z2); these controls require no electrical fit.
Enumerate all 78 fixed pairs for *hindsight* minima of the two mean shortfalls
separately; retain all ties within 1e-10, not just a favourable witness. The
true-peak oracle is descriptive only (hit 1, shortfall 0). A static schedule
can look useful even if it cannot discriminate depth. Report any differences
between choosing a good electrical predictor and a good pair: per case identify
all four-model minima of fold-mean MdAE and all minima of normalized shortfall
(within 1e-10), count disjoint minima, and tabulate matched electrical versus
physical changes for B→K, B→Z, K→ZK and Z→ZK. Give ties their own category.
No significance tests, target calibration, or conclusions about field water.

Check the volume means by independent quadrature, the layer assignment and
within-layer repetition, the nesting identities and geometry, held-electrode
disjointness, positive peak and coverage, finite losses, gradients below 1e-8,
and choice calculations by an independent pair enumeration. Check a fixed
sample of full fits by IRLS: all four models at x=7 for all six depths.
Use one process and one BLAS thread. Keep outputs separate from frozen files.
