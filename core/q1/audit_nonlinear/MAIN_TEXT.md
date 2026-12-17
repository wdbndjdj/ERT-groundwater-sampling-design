# Main-text boundary conditions

Suggested paragraph:

> Near-optimal ranking for two known responses did not imply reliable
> selection between fitted predictions. For a strong screen and independent
> Gaussian noise of standard deviation 3, one ranked probe had a theoretical
> error below 0.032% with known means, yet the fitted rule chose the
> generating side in only 77.3–78.9% of trials across the two sides and
> designs. For a short body centred between the screens, the rule had higher
> mean absolute error than both the midpoint and the background model across
> every tested budget and noise regime, even with all probes. These static
> experiments test a choice between fixed alternatives, not plume tracking
> or the spatial resolving power of the array.

## Conditions worth keeping explicit

- **A misspecified pair and a failed transfer are distinct.** With a centred
  body and no noise, the better endpoint chosen separately in each cross-hole
  direction still averaged 0.733, above midpoint 0.678 and B 0.401. In the
  single-hole design, one ranked probe instead selected predictions with MAE
  1.318 although the better endpoints averaged 0.479. This post-hoc minimum
  is not an available policy. A true side is undefined for this body.
- **No signal.** In the null case the clean fit tied. With noise, each of
  the 30 design × nonzero noise regime × budget means was worse than the
  midpoint on noise-free targets. A selector is not a detector of signal.
- **Grid sensitivity.** The MAE gain over the midpoint changed sign for a
  body at 9.5 m, one cross-hole probe and iid noise SD 3: +0.001472 on the
  coarser grid versus −0.001658 on the finer grid, using noise-free targets.
  Among the 1,040 matched design rows (both target definitions), signs
  changed once against midpoint, never against B and five times against
  uniform probes. These counts describe a fixed design, not independent
  events. Two grids do not establish convergence.
- **Known means are a separate estimand.** The ideal rule uses exact
  nonlinear means, iid Gaussian noise and equal priors. The fitted rule
  uses robust training fits and an absolute-loss comparison. Neither
  calibrated instrument noise nor site-specific transport was estimated.
  A near-perfect likelihood benchmark does not show that one field probe
  identifies an injection location.
- **Uniform and ranked are not ordered in general.** For the stronger P
  screen with contact noise and drift, one single-hole probe and a noisy
  target, the estimated uniform-minus-ranked MAE was +0.000085 on the finer
  grid and −0.000481 on the coarser one. Report the control even where
  differences are negligible; do not claim universal improvement.
- **What is and is not independent.** The two grids use the same geometry
  and noise stream. The three nonzero-noise regimes share the iid component.
  Cases and directions are paired, not independent replications. The
  synthetic support is conditioned on the Cape common-key mask. The
  independent numerical implementation checks arithmetic, not external
  validity.
