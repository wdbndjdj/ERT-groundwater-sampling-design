# Physical tank conditional check | Decision record, 2026-12-16 UTC

**Status before scoring.** Internal retrospective protocol, not a public preregistration.
Read the Foster & Singha data record (10.4211/hs.2a2ccab0b4ff4c9f9be97a9aff4f0b27)
and Foster et al. article (10.1016/j.jconhyd.2021.103811, sections 2–3). Known
before this record: geometry and article conclusions, labels, clocks, missingness,
single-row examples, source-workbook checks including the zero current, anomalous
FEC raw cells and author-provided geometric factors. No tank transfer model,
location search, empirical contrast scores or correlation informed this record.
This adapts ../../protocols/01_comparison.md to a single controlled 3-D experiment.
No measured table is to be redistributed. Retain failures, signed results and any
amendment as a separate dated file. Verify this record's SHA-256 before scoring.

## Fixed setting and estimand

Test whether a fixed equal-amplitude three-point local term helps predict surface
changes on entire other lines, versus the same fitted degree of freedom with its
horizontal translation chosen from training data. Test for differences between
continuous injection and washout; do NOT assume a positive response or that the
forcing coordinates coincide with an advecting plume. This is *one* experiment,
not independent evidence from 25 time bins, four lines, three sources, 12 buried
quadripoles or many handheld samples. No statistical significance or pooling with
other sites. No choice of time, electrode, direction, reference, mesh or model by score.

The paper describes a 72 h injection into porous sand at the water table, about
0.08 m below the sand surface, **not into wells**. The matching hydraulic-gradient
0.03, barrier/density model in the archive gives 5 mL/min at EACH of three cells
during a 4320 min period; these are the only nonzero WEL entries and match all
elevated type-2 SSM entries. Use their horizontal centres x=0.495 m, y=0.815,
1.215,1.625 m; these are *model proxies*, not a survey. Use 0.08 m depth from
experimental methods, not 0.06 m model midpoint. The tank has a roughly 0.08 m
unsaturated cover, 14 end reservoirs and approximately constant hydraulic heads.
These are not measured electrical boundary conditions: the outer electrical
insulation, homogeneous conductivity, omitted contact impedance, omitted reservoir
connections, and the full-depth extent of the plastic inserts are approximations.
No assumption of complete saturation, no conversion to absolute fluid EC or mass.

## Geometry, physical model and checks

* Use all 153 distinct surface ABMN in Finalized_Sequence, not the 12 embedded
  measurements, not nominal line spacing or the apparent resistivity. Use the
  Updated CESEP coordinates with positive downward z. There are 44 used surface
  contacts, vs 45 in the paper. The alternative Surface_Lines coordinate column
  differs for IDs 3,6,87; notably 6 and 87 then intersect a barrier. Do not mix.
  Embedded locations have inconsistent spacing units; only compare within-channel
  changes at the mapped wells, never infer their absolute geometric factors.
* Domain [0,4.2926] x [0,2.4384] x [0,0.36] m, no padding, external homogeneous
  Neumann on six faces outside balanced surface point drives. Main: excise the
  four rectangular impermeable plastic footprints in barriers.csv through depth,
  zero normal current on the holes. The article explicitly modelled the barriers
  in electrical forward modelling; their exact electrical properties and extent
  remain uncertain. Secondary: finite homogeneous box with no holes. Never
  apply half-space factors or half-space screening. Source/sink A/B; M minus N.
* Solve unit-conductivity nodal finite volumes with lumped volumes, one gauge
  on the connected active region. Horizontal nodes include electrodes, barrier
  edges, domain and parameter boundaries; subdivide intervals to <=0.040 m and
  use 12 equal depth cells. Independent refinement: <=0.025 m, 20 vertical cells.
  For each vertical Neumann eigenpair solve the horizontal sparse system with
  holes (only zero mode gauged). Accumulate signed gradient products on active
  cells; parameter grid 20 x 12 x 4 equal blocks. S = (dR/d ln sigma)/R;
  sum S = -1. Model perturbations are expressed in 100 ln units. Retain negative
  sensitivity. No measured voltage enters the operator.
* Require balanced currents and small full-equation residuals (<1e-7 A), reciprocity
  to 1e-7 relative to max absolute R, row-sum error <2e-7 on supported rows.
  Compare a small mesh against a separately assembled sparse 3-D direct solve,
  central finite differences of the signed derivative and, without holes, the
  tensor box solver with corrected=False. Require relative L2 errors below 1e-6
  for transfers, 1e-4 for directional derivatives. Report refinement error and
  compare B/K again with refined sensitivities. Invalid physics checks halt scoring.
* Geometry eligibility: finite signed coarse and refined R of equal sign;
  |R| >= 0.001 times median |R| on EACH grid; coarse vs refined relative transfer
  discrepancy <=0.25 (denominator refined); |R| / sum over blocks |dR/d ln sigma|
  >=0.01 on both. This finite-box cancellation metric is not a half-space ratio.
  Fix it before response screening. Use the intersection with the secondary
  solver's own eligibility and matching sign to compare holes vs no holes.
  Never replace a failed sign. Record each line's attrition at every step.

## Chronology and measurements

* Use all chronological R=Vp/In, not Rho, from the main workbook. Equivalent
  pre-injection readings in the separate background are duplicates. Time uses
  the conductivity-header origin 2019-03-20 10:15:00 local, 4 s before the ERT
  workbook's AA16415. Do not infer times from the instrument Time setting.
* Baseline per configuration: median of 100 ln |R| in all 99 complete pre scans.
  Negative-control contrast: last 49 vs first 49 of these, central scan omitted
  only here. No additional pre/post time pruning. Exclude both full straddling
  scans (100 and 513), use all 412 complete on-source scans and 1283 complete
  post scans. Assign by central shot time to fixed 12 h half-open bins from 0
  until the final reading (including last partial bin). Per-bin median 100 ln |R|
  minus baseline, not differences of consecutive scans. Show all bins. Summaries:
  [0,72) injection, [72,144) early washout, [144,end] late, and combined washout.
* Per endpoint (including pre-control halves) require >=80% of its assigned
  readings to be finite, nonzero and match the geometry sign; take the median
  of those valid values, never impute. Primary: common eligible configurations
  over all bins, baseline and control. Support conditional on measurement QC;
  no loss, amplitude or outlier tuning. If any line has <5 common observations
  do not claim line transfer; preserve failed support and report limitations.

## Models and splits

* Background B: constant plus a laterally uniform top 0.09 m layer. Local K:
  B plus ONE signed coefficient multiplying the sum of three equal-peak Gaussian
  kernels at the fixed positions. SDs (0.20,0.20,0.06) m, chosen from about one
  surface spacing/half source pitch and the shallow injection depth. Average each
  in physical blocks by normal CDFs, no electrode-dependent rescaling. Same sizes
  and tied sign-unconstrained amplitude for each alternative. Apply the common
  rectangular-index prior H=I+2 sum_d w_d^2 D_d' D_d to the full latent block
  field before removing holes, w=(1,1,1.5); precision H/64 with cross terms.
  Huber cutoff 1.5. Add sequence order u=(seq-83)/82 and u^2 centred on training
  rows, precision 3; no reciprocal clock exists. Symmetric four-contact 1/4
  incidences on zero-sum training electrodes, precision 1.2, zero on unseen IDs.
  Repeat B/K without either nuisance group; show this, do not select from it.
* F: same triplet with centre on x=0.2:0.2:4.0 and y=0.6:0.2:1.8 m, offsets
  (0,-0.400), (0,0), (0,+0.410), same depth; remove candidates with any centre
  in a closed barrier footprint (118 remain). Fix that same library for both
  solvers. No exact K in the regular grid. Report a diagnostic with K added to
  the inner library. M: equal predictive mean over the best ten regular-grid
  inner scores, not an equal-capacity single translation. Fixed same-complexity
  diagnostics: translate to x=2.0955 (line B) and longitudinal mirror x=3.7976,
  holding y unchanged. They are not calibrated transport predictions.
* Outer test each A,B,C,D in turn; train on all other lines. Before QC, IDs are
  disjoint and the respective counts are 84,21,21,27. Purge all electrodes of
  every held-out line before QC. Inner test each remaining line, fit on two,
  use unweighted mean of their three validation MdAEs for each candidate. Exact
  ties by x, then y. Choose before seeing outer labels; refit winners on packed
  outer training outcomes only. Verify zero shared contacts and complete inner
  and outer coverage. Also test direction explicitly: train B+C+D to predict
  longitudinal A (already one outer fold), and train A only to predict each
  transverse B,C,D, without location search for this latter one-line training;
  B,K and the two fixed translations only. No claim of spatial independence.
* Per fold report MdAE, MAE and P90 absolute error, also candidate IDs, counts
  and support. Average fold medians equally within bin, bins equally in period;
  use percentages of these averaged risks, never average the percentages.
  Report signed R_B-R_K=(R_B-R_F)+(R_F-R_K) in B units, direct K vs F, and
  sign heterogeneity. Do not claim a unique fixed-site advantage on the strength
  of B vs K alone. Include all negative signs and mesh/no-hole/nuisance checks.
  No assertion that an advantage exists only during injection unless both
  primary contrasts favour K then but not in either subsequent period; even in
  that case report a pattern conditional on this geometry and controls only.

## Independent channels, never used to select any prediction rule

* Compare handheld EC at all 44 interior wells (not corners or end reservoirs),
  all three depths (.16,.26,.36 m), to that well-depth's t=0 sample. Raw archived
  EC; no asserted temperature compensation. Missing pairs are absent, not zero.
  Flag gross EC outside [300,2000] microS/cm and temperature outside [0,40] C,
  retain original values in input audit; exclude EC-range failures from EC-only
  checks, not a pair solely for temperature. Do not infer exact per-well sampling
  times within a reported round. Keep all 30 positive-time rounds.
* For each positive round and depth compare 100 ln(EC/EC0) across wells to the
  K and F conductivity-change block fields in the containing 12 h bin, averaged
  over the four surface training fits, without nuisance coefficients. Also
  report the two fixed translation controls. Use Spearman rank correlation
  only if >=8 complete wells and both vectors nonconstant. Use the deeper block
  at internal faces, clamp the exact tank base to the final block. Report support,
  medians by phase and depth; no calibration, model selection or concentration
  claim. All values are proxies for a non-identical physical quantity.
* Separate direct concordance: all six matched wells W3,W14,W20,W25,W19,W36
  at .16 and .26 m. Compare raw 100 ln(EC/EC0) and minus the change in embedded
  100 ln |R| relative to the 99-scan pre median, using positive finite R within
  +/-15 min of each reported handheld round (median, >=1 reading, >=80% valid,
  no interpolation or fitted lag). Temporal rank correlation per channel with
  >=6 positive-time pairs and variation in both. Report every count and sign.
  This is a linked observation of the same tracer event, not independent
  replication, true instantaneous 3-D conductivity, or proof of a source location.

