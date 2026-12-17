# Cape Cod | training-geometry perturbation | 16 December 2026

Retrospective internal design lock. The primary analyses, symmetry results, and
records 02 and 03 have already been seen. This is neither a preregistration nor a
new validation campaign. The lock fixes the following calculations before their
perturbed outputs are inspected; its SHA-256 is stored alongside this record.

* On the archived primary fixed support, retain all 33 contrasts separately:
  the pre-salt contrast, 30 unflagged monitoring files and two flagged files.
  Summarise tightness across the 30 unflagged files by median (and extrema), not
  as an effect estimate, hypothesis test or average temporal response.
* For fold 1 use the reported injection/pumping pair (2,5) and (12,5) m. For
  fold 6 those two points are each fixed, so use a purely geometric mirror pair:
  the outermost grid points on the central transverse line, (7,1) and (7,9) m.
  No inner search, selection, alternative point pairs or reranking.
* Shift all 24 contacts in the lower-numbered training hole by +0, +1, +5 or
  +10 cm normal to the original vertical training plane: well 3 in +x (fold 1),
  well 1 in +y (fold 6). Keep the other three wells, mesh, unit background,
  labels, splits, order features, gains, full prior and screen modes fixed.
  This changes the forward model only, not the field data. The two training
  holes still span a vertical plane, now rotated relative to the original one.
* Use the existing trilinear electrode interpolation and normalised tangent
  solves in memory for uniform, slab and two local columns only. Do not change
  archived operators or save raw data. Check the zero-shift columns and predictions
  against the archived grid fits. Track new screen failures and sign reversals
  on the fixed training support and verify unchanged test columns. Abort if a
  retained row has a reversed sign or zero transfer. Keep any new threshold
  failures explicit: the comparison is conditional on the original support.
* Keep the primary width 1.25 m, depth 7--22.2 m, vertical smoothing 0.45 m,
  H/64 with cross terms, order/gain precisions 3/1.2 and Huber threshold 1.5.
  Give the same training labels to both fits; never use held-out responses.
* Report relative training-signature separation, half-MAE D of the test
  predictions, the direct half-MAE D0 at common coefficients b (the numerical
  optimum for the first member at the current shift), and the observed MAE of
  the refit correction. For each member compute the gradient certificate at b,
  first with ridge curvature only and then with eight chord refinements.
  Compare the sum B of the two MAE bounds to the actual refit correction and
  test D in [max(0,D0-B/2),D0+B/2]. Report B/(2 D0), number of positive lower
  bounds and B/actual where denominators are nonzero. Summarise only nonzero
  offsets for the ratios of the refit bounds to the actual correction.
* Independently check bound calculations with a second linear-algebra path
  and verify against explicit refits. Include stationarity/numerical tolerances,
  source hashes and reproducible commands. This is not a calibration of position
  errors, the mesh or the aquifer. Report loose as well as useful certificates.
