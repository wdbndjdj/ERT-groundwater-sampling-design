# Probe information and forecast utility | 16 December 2026

Retrospective scope note. Protocols 05 and 06, primary probe tables (including
field results) and the coarse simulation metadata have been seen. This note
fixes the additional checks before computing their results. It is not a
preregistration, a replacement for the existing comparison, or a new field trial.

1. Assess the difference between selection for matched Gaussian detection,
   selection by the frozen sum of absolute errors and final predictive utility.
   Prove the deterministic clipped-score identity for arbitrary fixed errors,
   include tie and zero-gap cases, and test counterexamples. Separate errors
   common to both templates from common random experimental draws.
2. Use the two single-hole probe pools W and E from record 05 on common
   unflagged support. Do not repeat the depth splits. Test the homogeneous
   weak and strong known I/P mean vectors from the record 06 nonlinear
   outputs (coarse first; fine when available), not labels manufactured for
   off-model cases. Do not change any fitted prediction. For equal known
   means under the two noise scales 1 and 3 and the electrode/order model
   in record 06, compare the derivative ranking to the exact matched
   optimum where available and to a finite upper bound otherwise. Use
   budgets 1, 4, 12, 32 and all; add budget 2 solely as an exhaustive check.
   For correlated errors use conditional innovation gains as a feasible
   alternative; do not label that rule optimal. Compare marginal probe
   laws only; conditional laws given training data require separate centring.
3. Reuse the existing field scores, no new fits or changes to the split.
   For every primary single-hole direction and all 33 contrasts check the
   exact MAE gain identity, all budgets, including uniform choices. Report
   per-file endpoint opportunity versus both midpoint and B, and the
   one- and all-probe realised gains with original date and phase weights.
   Primary summary excludes pre-salt and flagged files; show them separately.
4. Independently check the scale mechanism using the archived primary
   whole cross-hole test vectors on fold 1, without reusing that panel as
   a selector or choosing any new model. Calculate the retrospective range
   of contrast scales that can beat the midpoint and B; no outer-tuned
   forecast. Include all 33 contrasts separately. Record floating-point
   checks, limitations and hashes. No field readings or row forecasts exported.
