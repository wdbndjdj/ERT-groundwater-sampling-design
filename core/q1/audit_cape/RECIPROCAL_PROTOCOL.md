# Cape Cod: all-file 5% reciprocal sensitivity (16 December 2026 UTC)

**Retrospective deviation.** The original fixed-common results, their symmetry amendment, independent re-fit checks and the count of keys that would remain are known. No errors from the newly restricted fits have yet been used. This is a robustness analysis motivated by the explicit >5% exclusion stated by Singha and Gorelick (2005, Water Resources Research 41, W05023, ¶41, doi:10.1029/2004WR003460), not a reconstruction of their original processing. Neither the definition of the relative difference nor their exact repeat pooling is inferred. In particular an all-file intersection is stricter than a survey-by-survey cut.

## Definition and retention

Use the **same 3,600 within-block forward–reciprocal pairs** per electrical file linked by exact ABMN and MNAB. Compute

    d_FR = 2 |R_ABMN − R_MNAB| / (|R_ABMN| + |R_MNAB|).

The exchange does not reverse polarity. Require a finite, positive denominator and d_FR ≤ 0.05 for **every pair** in a physical key, before aggregation. Retain all previous geometry, sign, nonzero and finite checks. Do not drop the larger observation from a pair, impute values, or recalculate a log mean using fewer constituents.

Intersect eligibility across the 11–15 July background and 30 unflagged monitoring files. The independently tabulated retained set is 2,620 of 3,063 keys, of which 2,088 of 2,336 are cross-hole. For the negative control and two flagged monitoring files, intersect this set with that file's own sign and reciprocal-qualified keys, exactly paralleling the original extra-file rule. Include all 33 contrasts, including the late-minus-early background. Do not alter the six test well pairs or purge geometry. The 5% check is conditional on measured data; it is not blind prospective acquisition. The candidate selector receives only the packed eligible training labels; measurements used for eligibility are not separable from the test observations.

## Models and outcomes

Recompute the entire nested analysis on this stricter set: six test well pairs per contrast, 117 horizontal candidates, four six-level bands per training borehole, electrode purge before eligibility, one pooled inner median, re-fit each outer model. Use the fixed 1.25 m horizontal basis and primary operator, common physical and nuisance penalties, Huber 1.5 and order/gain conventions of protocols 01 and 02. Apply the exact reflection rule of amendment 03: rank orbits by their average inner loss followed by minimum grid index; average the winning orbit for F, and split any boundary slot in the ten-location mean M. Store numerical alternatives for checking but do not use outer errors to break ties.

For B, K, F and M report fold MdAE, MAE, 90th percentile, signed median prediction minus observation and RMSE, with unweighted means over folds, files within calendar date, then dates per phase. Keep pre, near (0–2), passage (3–5) and late (6+) separate. Primary temporal summaries exclude the two pre-existing flagged files; also include them in a sensitivity. Show K relative to B and to F via ratios of phase risks, not means of percentages. For fold 1 alone compute the injection/pumping MAE contrast, half their mean absolute prediction separation D, midpoint MAE and signed (MAE_P−MAE_I)/(2D) from the date-equal averages. Do not treat folds, dates or the two supports as independent experiments.

## Checks and follow-through

Rebuild membership from the frozen measurements and audit geometry. Use the shared fast solver only in this additional sensitivity, separate from the prior independent audit. Check all 198 outer training and test sets, zero shared electrodes/wells, exact eligible validation coverage, convergence, finite scores, labels and mirror symmetries. Independently re-fit the final B, K, winning orbit, M constituents and pumping counterpart on all outer splits with the audit IRLS implementation; separately recompute all 117 inner scores for one early, one passage and one late split, using the original audit cases. Retain errors rather than silently altering any rule. Compare the two supports descriptively. Tabulate results in the audit folder; no external redistribution of raw observations.
