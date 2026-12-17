# Farum: does a repeated intervention distinguish two nominated layouts?

Internal comparison locked 16 December 2026, after reading the earlier responses at
Maryland and Cape Cod, field descriptions, array/figure geometry, support and QC counts,
and the documentation of earlier interpretations. No layout performance measures
from this experiment have informed this design. The second intervention followed the
first, its design used earlier evidence, and the pre-second reference was not pristine.
Treat this as a challenge to a prior, never as a randomized crossover or blind test.

Data: 10.5281/zenodo.7014792. Use the export without the additional inversion-residual
filter and the producer's 1–1000 ohm m window. Canonicalise dipole polarity. Compare
R3 to R4 and R8 to R9 on the exact common same-line support (1,109 candidate geometries
before the numerical checks). In addition evaluate R1 to R3 on the subset common to
the same measured line in all three contrasts (847 before checks); repeat both intervention
contrasts on that same support. Check sign against the 3-D half-space field using the
surveyed positions; apply cancellation >=0.01 and primary raw forward error <=0.25.
Do not interpret the pre-event contrast as a zero-change calibration. Repeat without
any occurrence of E7 (reported issues in the second event) and without the manual
resistivity window where polarity remains valid. Do not match a different line by
the electrode numbers only or conflate the R3 baseline measurements. The shared-line
support is itself selective and does not represent the full survey or all arrays.

Hold out each observed cross-hole pair in turn, and train on all observations that
touch neither of its boreholes, including available single-hole measurements. Each
cross-hole key must be scored once. Retain exact membership and the loss of coverage
under E7 removal. Primary error is the equal-pair mean of the absolute-error medians;
also report MAE and all pairwise comparisons. Do not count the two events, six pairs,
or many keys as independent treatment replicates. Fitting only the remaining pairs
can disable near-source coverage; signed amplitudes and common comparisons are essential.

Use the same DC derivative and Huber units as elsewhere (100 ln ratios of resistance,
late/early). With no comparable paired timing proxy use the training-only zero-sum gains
but no order trends; repeat without gains. H/64 with the same block-index weights,
positive depth. Model box x=-6..9, y=-8..5, z=10..21 m, 1 m cells and an exterior.
B: uniform and laterally extensive 13–17 m slab, smoothed with s_z=0.45 m. Local term:
equal-weight sum of unit-peak horizontal Gaussians (s=1.25 m) averaged on blocks,
with a common smoothed vertical interval per intervention. No measured dose allocation
is assumed. Fit the following factorial set in each period:
- layout 1: 7 published locations from Fig. 1d; layout 2: 14 locations from Fig. 5;
- depth 1: 13–17 m; depth 2: 13.75–16.25 m, corresponding to the detailed DTU description.
Keep all four combinations, including the swapped geometry. Compare actual versus swapped
horizontal layout at the *same* appropriate depth, and the fully swapped templates. Report
whether the advantage changes sign between interventions. Include unconstrained amplitude
as primary; additionally compare nonnegative local enhancement (if the unconstrained
optimum is negative the constrained optimum is exactly B). Keep a pre-event sign-free
comparison and depth-only comparisons. Report figure-coordinate registration bounds;
repeat Fig. 5 alternative IP positions, affine rather than similarity registration, 14–16 m
and 13–17 m second-event depth specifications, horizontal widths 0.625 and 2.5 m,
and a refined numerical mesh. Misaligned injection intervals or layouts are comparators,
not physical causes or additional actual interventions.

Test the value of *horizontal anchoring* by translating each documented layout as a
whole, without modifying relative spacing or the independently documented depth,
on all Cartesian shifts from -2 to +2 m at 0.5 m spacing, including zero. Hold out
identical sets of 8-electrode depth bands (4 per borehole) within outer training, purge
individual shared electrodes before measured QC, and use pooled inner median loss for
each of the 81 shifts. Fit the chosen shift on the outer training keys, with a stable
index tie rule. The comparison supplies relative layout geometry to both procedures;
it is not a search for arbitrary individual sources. Use the main common support for
the nested comparison. If an inner fold is empty, report and do not repair based on
its performance. The two main claims concern the recorded-vs-swapped layouts and
the extra value over a searched translation. Retain failure to distinguish layouts
as a result; no after-the-fact criterion to call an improvement significant.
