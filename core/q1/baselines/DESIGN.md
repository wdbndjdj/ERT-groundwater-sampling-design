# Distributed ERT control: protocol fixed before the one-fold pilot

16 December 2026. This is a retrospective challenge, not preregistration. The
previous low-dimensional model results were known. The only authorised pilot
is **t03, endpoint eligibility, outer fold 1**; expand only after review.

## Estimand and data boundary

Will a flexible, spatially smooth conductivity change predict between-survey
measurements as well as the known-well template? After giving both models the
same full inversion space, does preferentially weighting the known screen
still improve prediction? Neither question estimates location or causation.

Read the frozen study as a sibling of q1. Use only its numerical routines and
acquisition inputs: ertstudy.load_pairs() (observations, electrodes, 2,347
ordered simple keys and preallocated strict_fold), ertstudy.linear(p) (signed
S = d ln|R| / d ln conductivity from the original 3-D mesh), H and the first
three physical columns of identifiability/basis.csv. No observed score,
residual, rank, or earlier predicted map defines a feature, split or penalty.
The archived two-/three-template scores are accuracy checks after prediction.

Target y = L(e+1) - L(e-1), L = mean of the two 100 ln|R| values. No interval
scaling. Primary populations: t03 and t09 passing both endpoint and numerical
filters. Separately repeat t03, t04, t05, t09, t10, t11, t12 on the common
intersection (1,810 keys). Never pool folds, windows or populations for
tuning. The intersection selects keys measurable across all those surveys;
it is conditional on eligibility, not forecasting. Keep all eligible errors.

## Leakage barriers

For each strict outer fold k, identify its electrode union **before any
quality mask**. Remove all pairs touching those electrodes from outer training.
Hold out eligible k keys. Within the surviving pre-quality training geometry,
hold out each of the other four strict groups j in turn. Purge that group's
entire pre-quality electrode union from inner training. Score only surviving
eligible validation keys; every outer training key is inner validation once.
Assert zero electrode overlap at both levels, proper nonempty subsets, exact
fold coverage, stable key hashes and no nonzero test gain features.

Training routines receive only geometric features, training labels and
training/validation indices; a packed outer-training response vector replaces
access to the full target. Recompute order centring and Helmert gains for
each training split. Test electrode gains vanish. The pilot repeats the nested
selection and refit with all nontraining outcomes erased at fixed eligibility;
the full path of inner scores, chosen penalties and predictions must repeat.
Outer labels enter scoring only after all models and tuning choices are fixed.

## Models and fixed hyperparameters

Use the sum of Huber losses (threshold 1.5) plus half the precision quadratic.
Every fit has the same order covariates x,z,x²,z²,xz and Helmert contrasts of
1/4 per training electrode as the frozen joint analysis. Their precisions are
3 and 1.2. The trained physical model is in units of 100 times log conductivity
change; S is signed, never replaced by |S|. Use the original H = I + 2 F'F,
with the original vertical weighting and exterior precision 4.

Let R'R=H. Compute an orthonormal basis Q by QR on R times the uniform,
shallow, then Gaussian well templates, extending to 257 dimensions. W = R⁻¹Q
gives W'HW=I. Score with S W and the original nuisance columns. The first two
directions span the base, the third is the well template residualised against
the base in the H metric. Rotation alone gives no privileged well direction
if all 255 remaining precisions match. Check by comparing predictions with
direct, unrotated models, and by verifying the full and residual projectors.

Write τ = 1/64. Physical precision in these coordinates:

* **base**: τ for directions 1–2, remaining directions absent.
* **well**: τ for directions 1–3, remaining directions absent.
* **smooth**: λ for all 257 directions, ordinary smooth 3-D inversion.
* **background**: τ for directions 1–2 and λ for all other 255. The uniform
  and shallow modes are not penalised more strongly just because spatial
  departures need smoothing. A λ=∞ candidate is exactly base.
* **informed**: as background, but λτ/(λ+τ) on direction 3. This adds an
  independent well-residual prior of precision τ in parallel with the smooth
  background. At λ=∞ this is exactly well. Finite background and informed
  models have the SAME 257-dimensional image space. The prior change is
  rank one, not an additional identifiable coefficient or new measurement.
* **matched**: informed at the inner-selected background λ, without retuning.
  This distinguishes the directional relaxation from between-model tuning.

The unprivileged controls can be implemented entirely without the well:
smooth has precision λH; background has precision λH + (τ−λ)H W₂ W₂' H,
where W₂ spans just uniform and shallow. Check invariance numerically.

## Selection and outputs

λ grid for all three tuned families: 2 raised to −14, −12, −10, −8, −6, −4,
−2, 0, 2, 4. Only background and informed include the additional exact reduced
limit. Select minimum equally weighted mean of the four validation MdAEs.
Resolve ties within 1e−10 absolute by stronger shrinkage. Flag minimum- or
maximum-grid choices; do not quietly extend the grid. No adaptive δ, no
winner picked on outer outcomes, no choice of centre or smoothing geometry.
The frozen nuisance precisions and sum-loss convention apply at both levels.

Use damped semismooth Newton with a final relative infinity norm of gradient
below 1e−8, checking original as well as rotated physical coordinates. Abort
on any missing fit, nonpositive precision, nonfinite output or unconverged
gradient. Compare pilot reduced scores to the archived independent IRLS values
within 1e−6. Report internal fold sizes, overlap, λ paths, grid limits,
iterations, gradients, tails, elapsed time, and observed process peak memory.
Single process, single-thread BLAS; no parallel forward solves. Pilot metrics
are implementation diagnostics, not full-window estimates.

Full run, if approved: report fold-level and equal-fold means of MdAE, MAE,
RMSE and p90, counts of lower-error folds and gain 100(1−candidate/reference).
Always compare (base, well), (base, smooth), (base, background), (smooth, well),
(background, well), (background, matched) and (background, informed); include
the (smooth, informed) comparison. Keep negative gains and all fold choices.
Report omitted-one-fold ranges as descriptive diagnostics, not confidence
intervals. A selected reduced limit is not evidence that a flexible background
was required; a positive comparison cannot establish unique tracer recovery.
Do not extend the existing 728-position rank to this new model without fresh
matched fits. No translated-position search is part of the pilot.
