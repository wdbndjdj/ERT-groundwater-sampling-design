# Does changing depths ever beat every fixed pair?

These are retrospective comparisons of **selected water responses**, not
estimates of plume mass or a power analysis. Protocols 16 and 17 describe
what was known when these tests were added. In the manuscript the code's
field D is called Gamma to avoid confusion with electrical separation D.

## Inputs and use

Use the top-level driver. After the Cape sampling, projection, two-port
feedback, laboratory replay and Rifle chains, it runs the following from
OUT/study/q1; the output folders must be new for the producing commands.
Do not run the individual commands over the results of a completed replay.

    python -B thresholds/envelope.py --out thresholds/reproduced
    python -B thresholds/check.py --out thresholds/reproduced
    python -B thresholds/robust.py --out thresholds/calendar
    python -B thresholds/robust.py --verify thresholds/calendar

The first two commands take about a few seconds on the reference machine.
The two independent checking commands read existing results. The Cape,
tank and Rifle adapters return a list of (well, target occasion, weight,
nonnegative responses, schedule probabilities) for each panel. All indices
in the witness files are zero based. Visit details, thresholds and witness
files belong to the **private** run. Do not publish the output directory.
The package carries only the aggregate summary CSVs under reference/.
For credits, licences and source identifiers see DATA_AND_RIGHTS.md.
The laboratory uses in-well depths, not hydraulically isolated samples.

## Interpretation

For each possible pair first take its larger positive increase, then test
whether this is strictly above s. Average this indicator over ties, then
over occasions. The exact grid starts at zero, includes all distinct positive
increments and ends with the all-zero exceedance column. Areas reproduce
the mean increase. Rates use the original record weights, not counts of
independent releases. The best fixed comparator can change with the
threshold only in the single-threshold comparison. For a mixture of
thresholds the same comparator must be used across all its cutoffs.
The equal-well summaries are not pooled with Cape Cod or with one another.

- **fixed=common**: one static distribution on pairs, shared by all wells.
- **fixed=by_well**: the alternative can vary between wells, not over time.
  The valuation is shared. The test concerns the aggregate across wells,
  not dominance at every well. At Cape Cod there is only one sampler.
- **fixed_pure_dominators** counts deterministic choices at least as good
  at every threshold, including equality. It does not count mixtures.
- **minimum_pure_deficit** minimizes the worst difference over pure choices.
  **best_threshold_advantage** changes the order: the schedule is compared
  with the best static choice separately at each cutoff, and the largest
  difference is taken. Both include the vacuous last threshold.
- **D** minimizes the largest difference from a static mixture. Equivalently
  it maximizes the advantage over all static choices for one common
  nondecreasing valuation, zero at zero and bounded by one. **exact_D**
  uses integers or rational strings. A zero can require randomization.
  A positive gap does not imply improvement at every or any single cutoff.
  Solver bases need not be unique. We check the exact rational payoffs on
  both sides of the minimax equality, not byte equality of witness files.

For Cape Cod, the two-depth feedback choices labelled strict use only
earlier target dates; close additionally permits a result on the decision
date. Full-profile persistence uses all 13 current readings. Only the
4 m block panel includes all 13 rules. The five other representations
compare K, Z and the fixed upper-interval rule. The calendar experiment
keeps choices unchanged but varies which target dates count. One utility
must beat all fixed pairs over the original record AND every allowed
deletion. A new utility may be found for each deletion budget and family.
Calendar robustness does not measure confidence, temporal replication or
the effect of changing the sequence of observations supplied to a rule.

The implementation uses empirical first-order stochastic dominance, not
a new general minimax theorem. See the manuscript and its supplement for
the mathematical development, precedents and scope of the interpretation.
