# Nonlinear replay audit, 16 December 2026 UTC

Retrospective numerical check of the existing nonlinear decision experiment,
not a new validation dataset. Do not rerun the production LU solves. Use
only the archived synthetic arrays, machine/common eligibility flags,
geometry, an order coordinate and the fixed primary sensitivity matrix.
No measured resistances enter this check.

1. Regenerate both grids and all conductivity models; check reference
   pairing, polarity, logarithmic changes, reflected screens, coarse/fine
   summaries and stored diagnostics. Independently solve the homogeneous
   problem and, on the fine grid, one fixed dipole per selector direction
   (first in geometry rank) and the first eligible training key, for each
   non-unit state. Use a matrix-free finite-volume operator and tensor
   preconditioner. Saved potentials are unavailable: do not claim a full
   independent recomputation of every nonlinear residual.
2. Reconstruct common supports and order terms; verify all five budgets
   against the two-known-mean likelihood formula using a different normal-tail
   expression. Separate rank error from response-amplitude mismatch.
3. Recalculate the practical fitted risks from the archived replicate
   arrays and compare every score cell. For all 13 cases, independently
   rebuild every clean fit and noisy realizations 0, 63 and 127 of each
   regime on the fine mesh. Use the published PCG64 seeds and a distinct
   implementation of the Huber solver and selector. Report discrepancies.
4. Retain controls, reversals and failures; never label a short body by
   true orientation. Report signed advantages on clean and noisy targets.
   Keep sensitivity to mesh separate from the ideal likelihood test. Do
   not treat directions, regimes or cases sharing random draws as replicates.
