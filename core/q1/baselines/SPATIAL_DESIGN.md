# Conditional directional specificity: fixed protocol before translation fits

16 December 2026. This exploratory follow-up was authorised after inspection
of the nested smooth-model results. It is neither blind localisation nor a
preregistered test. In particular, t04 is not an independent confirmation.

**Inputs.** Freeze the background stiffness λ selected on the four inner
training-only validation groups in each of the 45 split/window combinations
of DESIGN.md. Use the selected "background", never "informed", strength:
the former contains no preferred well. Source: full/tuning.csv SHA-256
778dc26b65bb07e5d819f3dbc849e0c5d2f4d93f4ef40987e13a3ebcf6e7faf6.
Source ordering, raw signed S, H, response, nuisance penalties, endpoint and
common masks and electrode purges are unchanged. No additional timing fit.

**Question.** At this same background stiffness, how often does preferential
shrinkage relief at another location score better than relief at the known
screen? Use the frozen Gaussian widths (1.25, 1.25, 0.45 m), zero exterior,
screen (10.43754, 10.74988, 1.75 m), and exactly the original 13 x 14 x 4 =
728 alternatives (x=1:13, y=1:14, depth 0.35/1.075/1.75/2.925 m). Include
the real centre as a separate 729th evaluation, not as a grid point. All
scores are descriptive; no shift is chosen for prediction on that fold.

**Parameterisation.** Let B contain the uniform and shallow modes, H₂ =
HB(B'HB)⁻¹B'H, C = H−H₂. For each direction g, form z = Cg/√(g'Cg).
Use the Huber objective and O/E terms in DESIGN.md with raw-coordinate
physical precision P = λH + (τ−λ)H₂ − λ²/(λ+τ) zz', τ=1/64. Alternatives
all receive identical prior amplitude in the H metric, not a norm calculated
using test responses. A selected λ=∞ restricts the model to span(B,g),
precision τ [B,g]'H[B,g]; it is not an unconstrained 257-dimensional fit.
At λ=τ, the preferred direction has precision τ/2, so equal numerical
values of λ and τ do not by themselves imply an isotropic prior. If the
coefficient of the preference vanishes, orientation is immaterial: return
the same baseline prediction for every direction. Report the exactly neutral
case as a negative control, all ties by construction, not 729 distinct fits.

**Scoring.** Compute predictions with packed training responses only. Average
fold MdAEs equally before comparing positions. Secondary summary: mean of
fold MAEs. Compare all depths (728), same depth (182), all-depth horizontal
distance ≥3 m, same-depth distance ≥3 m, and each individual depth. Also
report per-fold counts and five leave-one-fold-out ranges without refitting.
Keep every score; neither rank nor numerical ties define a fitted model.

**Numerical guard.** Use a tolerance of 10⁻⁶ times max(1, |reference|,
|candidate|) in score units before classifying better, tied, worse.
For all n alternatives, attainable rank is [1 + better, 1 + better + tied].
If the whole set ties, report the full interval, no unique winner. When
several alternatives tie the best score within that tolerance, provide their
count and no arbitrarily chosen coordinate. Also count ties under a 10-fold
larger tolerance as a sensitivity check. No oversampled p-values or
confidence statements. Require relative gradient below 10⁻⁸ for every fit,
check reconstructed known-screen predictions against the original matched
control within 10⁻⁵, and record the largest discrepancy and peak memory.
No chemical assays, measured tracer outcomes or inferred plume positions
are used in this analysis.
