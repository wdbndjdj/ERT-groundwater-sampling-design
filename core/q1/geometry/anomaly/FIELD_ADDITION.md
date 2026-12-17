# Further retrospective scope addition | 16 December 2026

The original field outcomes and the coarse single-hole known-mean benchmark
under the conditional ranking have been seen. The field errors under the new
ranking have not. This addendum extends rather than replaces the design note.

* Replay the original primary I, P and background forecasts and original
  training labels and supports for the 33 contrasts. No model, amplitude,
  hyperparameter, geometry or support changes. Recover identical frozen
  single-hole and cross-hole predictions by the original fitting code, since
  not all vectors were saved. Verify every original scored direction/budget.
* Use the same conditional-increment order described in ADDITION.md for
  shallow/deep in both directions as well as west/east in both directions.
  This is the prescribed marginal covariance with diagonal floor 1, unit
  contact loadings for each of four electrodes, and row loading twice the
  earlier scaled order coordinate. No error variance or sign is estimated
  from field labels. This is not the conditional noise law after a field fit.
* For the new order break conditional-score ties within 1e-12 times the
  largest initial gain by the original derivative rank (which already
  breaks nominal ties at 12 decimals by canonical key). Check the effect
  against unrounded maximisation; report changed orderings. Scores within
  1e-10 of zero in mean absolute-loss difference choose the midpoint.
* Preserve the five original budgets and the two directions per design,
  averaging directions within a file, files within dates and dates within
  phase. Retain the pre-salt comparison, both flagged controls, all reversals
  and ties. Use the same rule on the half-depth synthetic pools for comparison.
  Do not search across budgets or noise scales for preferred field results.
