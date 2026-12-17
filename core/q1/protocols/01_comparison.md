# Decision record 1 | Separating a local response from a source-location advantage

16 December 2026, UTC. Internal, retrospective record; not a public preregistration.
The Maryland results and translations in the previous study were known before this record.
The Cape Cod field papers and broad survey geometry are known. No new-site performance
comparison has entered this record. Metadata, geometry and non-ERT forcings are necessary
for each transfer implementation; a site-specific addendum must precede its scoring.
Keep failed settings and amendments. Do not use success or data volume as a criterion
for ranking eligible external sites; prioritise known geometry, physical forcing and chronology.

## Question and estimands

Would providing an independently documented source to a modeller buying the same number of
local conductivity components improve predictions of electrical changes on electrode sets
that were never used to fit or select a location? Distinguish:
* B, the background (no local term);
* K, the background plus a fixed near-screen signature;
* F, the same background plus one local term selected WITHOUT the known centre, by inner
  validation on a geometry-only regular grid, with the same width, sign freedom, and penalty;
* M, equal-weight predictive mean of the ten best inner-ranked translations, to test
  instability of the single-location decision. Model averaging has a different capacity.
* Diagnostic controls: horizontal grid at the documented depth (partial information);
  K added to the search library (selection control); optional no-local choice via inner
  error (gate); all conditional on a fixed, observed QC support. None of these estimates
  an unknown injection site in a new aquifer.

For each model m let R_m be the unweighted mean of the outer-fold medians of absolute
errors; retain the foldwise scores and also the mean absolute and 90th-percentile errors.
The basic decomposition R_B - R_K = (R_B - R_F) + (R_F - R_K) is signed; a negative
component remains negative. Express the two contributions using the SAME denominator R_B.
Also show the direct percentage relative to R_F, explicitly labelled. The information
premium R_F - R_K is conditional on the search rule, grid, tuning and sample size;
it is not an intrinsic information quantity. No independent-fold tests or permutation p's.
An oracle fit at the best outer-test location is never a competitor.

## Maryland

Inherit earlier signed sensitivity, 257 blocks and precision H, fixed two background
modes, widths (1.25,1.25,0.45) m, positively oriented depth coordinate, both signs of
amplitude, precision H/64 in physical coordinates, Huber cutoff 1.5 (100-log units),
centred five order terms (precision 3), symmetric zero-sum training-electrode effects
(precision 1.2; unobserved gains zero). Use all 728 original Cartesian translations
(x=1:13, y=1:14, z=0.35,1.075,1.75,2.925 m), in that order. The grid was retained
from the previous analysis, one of its depths is the known screen depth. F therefore
does not constitute a completely site-blind localization test. Pre-existing windows
t03 and t09 with endpoint acceptance, plus all seven t03,04,05,09,10,11,12 on common
support. Score late minus early endpoint levels; no cross-time pooling.
For outer k identify all electrodes incident on template k BEFORE measured QC and
exclude every incident row from the outer training geometry. For inner validation
j != k do the same within the outer training geometry (before response QC); use all
remaining template j rows for validation after QC. The four validation sets must
partition the outer training sample. Empty training or validation aborts the
comparison; document any geometry-only adaptation before evaluating outcomes.
Choose the smallest equal-fold mean of the four inner MdAEs, breaking exact ties by
enumeration order. Refit on the full eligible outer training sample. Never reselect
using outer loss. Attach distance to the documented location only after selection.
Check each outer mask for zero shared electrodes, coverage, finite predictions,
label isolation, and recovery of the original K and B scores.

## Robustness and field transfer

Test whether removal of close-in observations is special relative to equal-count
training deletions with fixed far-field tests. Separately compare flexible backgrounds,
geometry-related ambiguity and nonlinear mismatch. These are diagnostic comparisons, not
a family of opportunities to choose a favourable score. Preserve all seven epochs.
The first eligible independent cross-well tracer experiment, Cape Cod, is a transfer
of the QUESTION and the rule (not transfer of fitted coefficients or of a near-surface
basis). Its source is a long screen in a forced flow system. Before comparing any ERT
outcome, fix its well coordinates, physical depth interval, widths, geometric controls,
chronological endpoints, QC, fold rule and averaging on metadata alone. Use full
quadrupoles, a subterranean-electrode forward operator, and separately verify image
terms and numerical derivatives. Distinguish the time during injection, the passage
towards the multilevel sampler, and later periods using actual acquisition support.
Report all admissible time points, including pre-injection repeats if available. Do not
adjust thresholds, orientation, time origin or data membership to match chemical data.
Do not infer mass, velocities, migration pathways or concentrations from a local fit.

## Data release

Keep earlier files unchanged. Cite original producers and terms. Do not include externally
licensed raw files, imported figures, or repackaged source tables unless allowed. Where
required, provide DOI, file hashes, retrieval and preprocessing scripts; report honestly
which parts a fresh offline copy can and cannot reproduce. Preserve any missing fields.
