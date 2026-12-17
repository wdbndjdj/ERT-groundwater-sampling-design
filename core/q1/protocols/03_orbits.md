# Amendment 3 | Symmetry of the cross-well holdout

Retrospective amendment, 16 December 2026. The initial Cape Cod raw floating-point ranks,
phase scores and the independent auditor's observation of mirrored ties have been seen.
The initial output stays intact. The initial grid ordering could use roundoff to break a
physical tie and is NOT scientifically reproducible in that case. No tied prediction shall
be selected on its external error. This amendment precedes the new symmetry scores.
It is not a claim that every real aquifer has these idealised symmetries.

## Which predictions are indistinguishable?

With boreholes 3 and 4 for fitting (test pair 1,2; fold 1) the training positions lie on
x=7. With boreholes 1 and 2 for fitting (test pair 3,4; fold 6) they lie on y=5.
The Cartesian mesh, uniform reference, slab, block penalty and horizontal grid are exactly
symmetric about those planes. Hence reflected candidates are the same restricted training
problem, including in the inner loop. This statement concerns the specified model,
NOT uniqueness of the underlying Earth. General reflection in an arbitrary plane is not
a symmetry of this finite mesh or the rectangular dictionary. Do not manufacture ties
for the four other folds.

Use an equivalence class (orbit) for each exact reflection. In fold 1 pair (x,y) with
(14-x,y); in fold 6 pair (x,y) with (x,10-y); use singleton orbits otherwise. Check
training signature, precision and inner-loss symmetry numerically before using the rule.
Average inner loss over an orbit; rank by loss, then smallest grid index. Pool the winning
orbit by averaging the two physical predictions. For the ten-point average, split any
remaining boundary slots equally among tied orbit members. Keep original raw ordering,
first- and last-index tie choices, and best/worst realised outer losses among the tied
members only as diagnostics. These endpoints are NOT selectable predictions. Equal
weighting is a symmetry convention and squared-loss minimax act, not a fitted probability.

## A physical, not merely numerical, test

Use fold 1 also as a deliberately exact comparison of the documented injection (2,5)
and pumping (12,5) templates. Their amplitudes and training predictions are constrained
to coincide by reflection. The unseen pair can nevertheless distinguish their predicted
responses. For the two frozen predictions, report mean absolute error to the observation,
half their mean absolute difference D, and the signed normalised contrast
(L_pump - L_injection)/(2 D), undefined for D=0. This is bounded by +/-1 by the triangle
inequality. D is also the sharp minimax absolute-loss radius against the TWO MODEL
PREDICTIONS, not a calibrated irreducible measurement error. Compare the midpoint as
another prediction. Check the same ordered windows and flagged cases as record 2.
Include the pre-salt contrast even if it favours the injection point; this can reflect
freshwater forcing or persistent measurement patterns. No causal inference and no
unregistered threshold for claiming a salt response. Test nuisance removal, prior
scaling, horizontal widths 0.625 and 2.5 m, refined mesh and a 5.5 m insulating top.
Treat the known lateral source as a hypothesis for a prediction, never as inferred mass.
