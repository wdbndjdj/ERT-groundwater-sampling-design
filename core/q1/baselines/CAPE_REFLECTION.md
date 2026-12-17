# Cape fixed-support distributed controls | reflection diagnostic

16 December 2026. Retrospective addition after the Cape timing case, Maryland
results and the symmetry problem in protocol 03 were known. Defined during
the fixed-support distributed fits, before their complete result or any new
reflection scores. Neither this document nor any reflection result changes
the selected models, locations, supports or aggregation of the main run.

## Estimand and data boundary

Use protocols/02_cape.md and protocols/03_orbits.md, **primary grid**, fixed
support, σ = 1.25 m horizontally, 0.45 m vertically, 7–22.2 m interval. Use
all 33 survey contrasts including pre, flag the two specified files, and show
both main and include_flags series. For each comparison below the predicted
locations and strengths are fixed before the held-out scores are inspected.
Do not reselect by an outer loss. This is an array/model symmetry, not an
assertion about the symmetry of the aquifer or actual transported tracer.

The physical grid is 8 × 6 × 6 plus one exterior. In fold 1, wells 3 and 4
train on x = 7. The block permutation R maps x to 14 − x and fixes the
exterior. It exchanges the injection template I at (2,5) and pumping template
P at (12,5). Every inner training/validation group is a subset of that
training geometry. In fold 6 wells 1 and 2 train on y = 5; the permutation
y ↦ 10 − y fixes both templates individually. Use fold 6 only as a
self-reflection control. No equivalence is imposed on the other four folds.

## Why inner tuning cannot distinguish I from P

Let S denote the signed sensitivity, N the order/gain design, H the spatial
precision and B the two background columns. R is orthogonal, symmetric and
involutive. Check that S_train R = S_train before QC, R' H R = H and RB = B.
Order and electrode nuisance columns do not change with the selected screen.
Let u be the H-unit residual of g after projection onto B. In physical
coordinates write

    H2 = H B (B' H B)^−1 B' H
    A  = λH + (τ − λ) H2
    P_g = A − α (Hu)(Hu)' ,    α = λ²/(λ + τ),   τ = 1/64.

Then R' P_Rg R = P_g. Replacing (g,v,b) with (Rg,Rv,b) preserves every
training residual S_train v + N_train b − y and the entire penalty including
nuisance terms. Strictly positive precision gives a unique minimizer even
for Huber loss. Thus the optimal physical coefficient vector is reflected,
the nuisance coefficients are unchanged, and each inner prediction is
unchanged on the same plane. Pooled MdAE is identical for every λ in the
ideal symmetric model. For λ = ∞, use the same bijection on span(B,g) with
penalty τH. This also proves the claim for K. There is no need to launch a
second inner search or to break a tie using a test score.

At λ = τ only **Background** becomes isotropic in H coordinates. The
preferred direction of **Informed/Matched** retains precision τ/2, so it
need not be reflection-neutral. For a truly neutral comparison switch off
the preferred term, α = 0, and at the exact reduced limit use B alone.

## Odd/even decomposition and an independent identity

Set v± = (I ± R)v/2, u± = (I ± R)u/2 and ν+ = u+' H u+. Then ν+ + ν− = 1.
Only the even part of v enters the training data term. The background
penalty on odd vectors is λH and has no cross-term with the even subspace.
Differentiating the penalty in the odd subspace therefore gives

    λ v− = α u− (u+' H v+ + u−' H v−)
    v− = [λ / (τ + λ ν+)] (u+' H v+) u− .

For K, replace the bracketed coefficient by 1/ν+; the same expression
follows directly from v ∈ span(B,u). A pure neutral background yields
v− = 0. The coupled odd component is determined by the prior and fitted
even component, not a separately resolved odd signal in training.

Holding the estimated order term fixed, compute the reflected outer
prediction from stored v and the original prediction a:

    b = a + S_test (Rv − v),    a − b = 2 S_test v− .

The pointwise midpoint therefore retains only the even physical part and
the common order term. Independently refit the reflected direction using
the same packed training y and frozen λ. Check the reflected vector, the
training physical response and the outer prediction against this direct
refit. Compare the fold-1 K predictions to the separate B/K/pump archive
where available. The direct refit is a numerical check, not a candidate for
selection. Verify background self-reflection for Smooth, B and Background
in folds 1 and 6; verify K, Informed and Matched self-reflection in fold 6.
Check the no-preference case both at the selected strengths and at λ = τ.

Check the pre-QC operator and prior identities to 10⁻⁸ scaled by
max(1, relevant infinity norms), and predictions and recovered coefficients
to 10⁻⁵ on the same scale. Report actual discrepancies. If any guard fails,
stop and document it rather than treating a small difference as a decisive
rank. Distinguish structural zero fork from floating-point mismatch. No
probability distribution over source locations is assumed.

## Outputs

For fold 1 report the I and P predictions' scores and their midpoint for
K, Informed and Matched. Include the neutral Background comparison with
both predictions equal by construction, alongside the observed numerical
self-reflection residual. Use protocol 03's mean absolute losses and radius
D = mean|a − b|/2, signed advantage L_P − L_I, normalised advantage
(L_P − L_I)/(2D) if D > 0, and midpoint advantage L_mid − L_I. Also report
MdAEs. Triangle inequality gives |L_P − L_I| ≤ 2D. The midpoint attains
the sharp two-prediction minimax radius D under mean absolute distance;
that radius is not an estimate of irreducible measurement error.

Within a date average surveys equally, then within a phase average dates
equally. Recompute the normalised advantage from aggregated losses and D;
do not average ratios. Retain pre, near (0–2 days), passage (3–5), late
(≥6) and both flag policies. Show each survey's λ and whether it is an
exact reduced limit, and preserve null or reversed advantages. This is a
conditional diagnostic in one holdout geometry, not a six-fold estimate.
