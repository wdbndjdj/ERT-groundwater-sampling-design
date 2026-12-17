# Cape Cod transfer | Internal decision record, 16 December 2026

This is a retrospective, metadata-led protocol. The original publications, survey names,
geometry, screen positions, reported hydrology and water-sampling milestones, quality counts
and the presence of two anomalous surveys were known. The first Maryland nested results
were also known. No prediction error from the new site informed these choices. Not public
preregistration and not a blind re-discovery of tracer motion.

## Question and contrasts

Can the same test of fixed-location information be transferred from a surface array to
a borehole doublet? Standalone changes at Cape Cod use the more recent pre-salt background
11–15 July 2002 as reference for EVERY dated monitoring file. This is a cumulative contrast,
unlike the short incremental Maryland windows. Do not compare absolute gain magnitudes as
if they were the same response. Retain late minus early background as a negative control
for adding a *salt* source (not a hydraulic null because the fresh-water system changed).
All 32 dated single-survey files are scored, not the duplicate alldata workbook. Two
commissioning/quality flags known from the archive (21 July #1, 23 July #1) are held out of
the primary temporal summaries because of a duplicate block and/or >1% wrong geometrical
polarities. Report them, and also the sensitivity of summaries to their inclusion.
The 15 header clock labels are partial and not shot timestamps.

Group the archive by elapsed local *date* since 16 July: 0–2 days (near-source period),
3–5 days (passage), 6 days and later (late). Boundaries reflect the published first
multilevel detection at about day 3, and pumping-well breakthrough at about 5.5 d, not ERT
results. File day zero can straddle the saline pulse. The speed scale is partially derived
from water sampling, so it and these phases are not independent verifications. Average
fold MdAEs equally within survey, then surveys equally within date, then dates equally
within phase. Report the ratio of these averages, not averages of ratios. All per-survey
results remain available. No dates, wells or folds count as independent injections.

## Array, operator and support

Use the positive-down xyz and ABMN in the published archive. Collapse all repeated and
reciprocal readings for each canonical geometry to the mean 100 ln|R| after checking
every constituent for finite, nonzero, half-space-consistent sign. No empirical clipping.
Require absolute geometrical signed distance contrast / unsigned sum >=0.01 and relative
error of raw uniform numerical transfer <=0.25 (and positive correction) on the primary
grid, just as in Maryland, now including the image sources. Common membership across the
recent background and all 30 unflagged surveys is primary; it is conditional on measured
data. Score flagged dates on this support intersected with their own valid readings. Use
endpoint eligibility as a sensitivity and state the denominator. Score the alternate
background on the primary support intersected with its available keys. Never infer a
failed sign from adjacent measurements.

Use a 3-D nodal finite-volume half-space with unit conductivity, positive depth, surface
natural boundary and single remote gauge, and each electrode placed at the actual grid
node. Add reflected poles in the analytic half-space reference. Discretise x=-1..15,
y=-1..11, z=0..32 m at 1 m with expanding side/base padding to at least 45 m. Evaluate
a refined grid separately (0.5 m core, or documented local refinement if memory limited).
Check homogeneity, signs, label alignment, reciprocal symmetry, half-space error,
tangent against central differences, conservation, padding and the effect of refinement.
Distribute sensitivities over 8 x 6 x 6 interior blocks (x=-1:2:15, y=-1:2:11, z=6:4:30)
and one scalar exterior. Represent screen/top-hat modes by block averages, NOT a
point at the midpoint. Use horizontal standard deviation 1.25 m and a smoothed indicator
of 7–22.2 m depth (vertical Gaussian standard deviation 0.45 m); integrate with normal
CDFs. Horizontal amplitudes use equal physical peak, with no rescaling by electrode
coverage. B contains uniform and laterally extensive screen-interval changes. The second
mode is limited to the inner block domain. Use the same first-difference H weights as
a dimensionless block-index prior in the two surveys, not a scale-invariant continuum
roughness. Include prior sensitivity and acknowledge that coarse projections alter width.

## Location, forcing and comparison

Fixed K uses F626I=(2,5) m; F626P=(12,5), central MLS nominally at (7,5). F chooses one
of x=1:13 by y=1:9 by nested training only. The regular horizontal lattice includes K
without labelling it; all templates have the same independently reported vertical
interval, so F tests missing *horizontal* information. Include top-ten averaged predictions,
the opposite pumping site, the centre and a moving reference as diagnostics. The moving
reference is a deliberately simple positive-x predictor, x=min(12,2+1.9*max(day,0)), y=5 m,
using elapsed integer date rather than a fitted velocity or sparse shot clocks. Hold x=2
for the background contrast. It is neither a calibrated flow solution nor a claim of
an identifiable centre of mass. Compare these candidates with the same unconstrained
amplitude, H/64, Huber 1.5 and centred order and symmetric gain columns. Order here is
the mean of the two reciprocal directions' row numbers within the 7200-row sequence
(one mean for each direction), scaled to [-1,1], ordered by earlier mean first and then
expanded to the five linear/quadratic terms. It is an acquisition proxy only. Repeat
fixed B and K without O/E to bound their influence.

## Unseen wells and inner selection

Each of six unordered pairs of boreholes defines one cross-hole test: all cross-hole
observations using that pair. Train only on the other two boreholes, including single-hole
measurements on them. Never score a single-hole observation in that comparison. No test
electrode or test borehole can contribute to training. This demanding extrapolation
can remove the well closest to the source from one side; show the six signed differences.
Secondary design: distinguish a change in what is held out from a temporal effect.

To choose F, partition each of the two training boreholes into four six-electrode depth
bands, indexed from shallow to deep. Group identical sets of the resulting eight bands
touched by a quadrupole. For each group purge from inner training every electrode present
in that validation group BEFORE quality selection. Score eligible validation labels once.
Geometry-only inspection found strongly unequal group sizes, including singletons, so use
one pooled inner median for each candidate, not an average of the tiny groups' medians.
This differs from the four-fold ranking in Maryland. Use stable x-then-y ties. Empty
eligible validation groups carry no weight; every training observation must be validated
exactly once and its fit must have training support or the procedure aborts. Selection
receives only the packed outer-training responses. Both a prior-free local search and the
fixed rule must predict exactly the same outer scores, in the sense of identical keys
and eligibility, not identical predictions. An injected signal need not be recoverable
from the complementary boreholes. This is a test under an explicit extrapolation regime.

## Limits

The source line is narrower than the complete screened interval and injection intensity
varied with depth. Borehole effects, unsaturated cover, salinity nonlinearities and transport
are not eliminated by these uniform-background derivatives. No source change, plume path,
concentration, tracer mass or travel time can be inferred directly from the coefficients.
These data are CC BY-NC: supply original DOI, citations and scripts to retrieve and verify
the files instead of repackaging the measurements. Preserve attribution and do not assume
commercial redistribution rights in an article archive.
