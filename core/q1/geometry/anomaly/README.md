# Separating probe information, decision rules and predictive benefit

This directory supplements records 05 and 06. These are retrospective
checks, not new held-out experiments or proposed changes of primary rule.
`DESIGN.md`, `ADDITION.md`, `FIELD_ADDITION.md` and `RULE_ADDITION.md`
record the successive scope additions and which outcomes had been seen.
Each has a SHA-256 companion. Keep the bytes unchanged. No individual
observed Cape value or individual predicted response is exported here.

## Reproduction

From `q1/`, run the core probe analysis after the main upstream stages:

~~~text
python -B -X utf8 geometry/release/run.py anomaly
~~~

The optional change-of-score check requires the additional files listed
in `geometry/release/optional.txt` and adds no external data dependencies.
Run it after the core analysis:

~~~text
python -B -X utf8 geometry/anomaly/selectors_extra.py
python -B -X utf8 geometry/anomaly/audit_extra.py
~~~

Add `--tex` to the core command or to the second optional command to
compile the corresponding fragments. The latter uses Tectonic's cached
packages and Times New Roman. All computations are CPU, one BLAS thread,
with assertions enabled. See `geometry/release/README.md` for dependencies
and conditions of reuse. Only aggregate tables in the release are intended
for distribution. The row identities retained in locally generated tables
are one-based canonical configuration keys, not raw reading numbers.

## What each calculation means

* `utility.py` verifies 660 archived single-hole score entries (both
  separation and uniform choices). The complete withheld-pair analysis
  uses the original fold-1 test vectors, not a half-depth subset. The
  end points of `scale_left` and `scale_right` describe the closure of
  the successful segment on [-1,1]; boundary equality is not a strict
  win. The observed interval cannot be used to tune an out-of-sample
  forecast. Of 30 unflagged monitoring surveys, 28 had an endpoint better
  than the midpoint; 23 could beat both the midpoint and B. The corresponding
  counts over 60 single-hole directions are 59 and 56; only 35 and 46 of
  these 60 actually beat both with the original one- and all-probe rules.
* `design.py` compares known Gaussian means, not fitted scores. Each
  grid has 144 entries: two contrasts, four pools, three noise laws and
  six budgets. Two probes are included only for exhaustive verification.
  `fine_panel` uses the five homogeneous state files, `fine` the final
  all-case mask. The 144 records agree exactly after removing the grid
  label. At budgets 1, 2 and all, or with independent noise at any quota,
  `upper` and `best_feasible` both equal the optimum. Otherwise the
  feasible lower bound on information is the best among the two operational
  orders, true-gap order and true-mean conditional increments. For the
  upper bound, a smoothed optimization only proposes a witness. The saved
  `upper_witness` is evaluated in the unsmoothed formula, with contact
  columns in ascending order followed by drift. No convergence claim or
  relaxation rounding guarantee is needed. Bounds are floating-point
  evaluations of mathematical inequalities, not interval arithmetic.
* `replay.py` re-creates the original forecasts once per survey and
  verifies every one of the 660 original deterministic losses, choices and
  supports. The original order ranks decreasing absolute sensitivity at
  12 decimals then increasing key; conditional gains within 1e-12 times
  the largest initial gain use that order. Removing the latter tolerance
  changed none of the requested sets. The common shallow and deep pools
  have 40 and 30 tied magnitude groups, respectively; each has unequal
  marginal variances. Both single-hole pools have no such ties. Flagged
  and pre-salt supports are not silently substituted for the common pools.
* `replay_phases.csv` reports both orderings, including every tie, loss
  and unchanged outcome. Positive `pre_to_new` favours the conditional
  order. Phase differences average directions within files, files within
  dates and dates within phase. File-direction counts are descriptive;
  dates, budgets and directions are not independent replications.
* `audit.py` evaluates independent Cholesky forms of the information,
  all 160 independent-noise references across both grids, 2,040 exhaustive
  small-set information values, 400 randomized loss identities and 50
  TeX table entries. It rechecks archived scores and reconstructs the
  minimum absolute four-row vote by sorting three entries and finding the
  closest admissible fourth, independent of the original 2+2 search.

## Three different limits

**Fixed actions.** With notation as in `si.tex`, the gain over the better
of B and midpoint is \(ah-|a|g-(L(m)-L(B))_+\) for the three frozen
actions. If an endpoint is chosen without ties, an error probability
\(\eta\) relative to the *test-preferred endpoint*, at fixed outcomes,
gives expected gain \((1-2\eta)|h|-g-(L(m)-L(B))_+\). For nonzero \(h\),
strict simultaneous improvement therefore needs
\[
 \eta<\tfrac12\{1-[g+(L(m)-L(B))_+]/|h|\}.
\]
A nonpositive right side rules out strict improvement even for a perfect
endpoint selector. The test preference is not a known state label in the
field. No claim about probe accuracy follows from the test losses alone.
The quantity \(g\) is the midpoint's advantage over the average of the
two endpoint losses, not a claim that each interior observation prefers
the midpoint to its nearer endpoint.

**Finite achievable choices.** Under the fixed MAE rule, extrema over
subsets of exactly k rows follow by sorting their signed clipped votes.
In all 528 non-exhaustive field tasks both endpoints were attainable.
The midpoint can improve on both, but a tie must actually be realized.
Where the minimum could depend on that issue, 14 direct witnesses were
found. For `t0718_2`, west-to-east, k=4, the smallest possible absolute
mean full loss gap was 2.90386e-8, larger than the 1e-10 tolerance. The
132 exhaustive choices have just one set. Thus the stored hindsight
loss bounds coincide for all 660 records at the stated tolerance. They
are not estimates of what a deployable ranking would achieve.

**Robustness versus detection.** The vote is 1-Lipschitz in both its
arguments separately, including across zero gap: at fixed r it equals
\(\operatorname{sgn}(r)[d]_{|r|}\). If the true response is endpoint
\(m+s d\) plus arbitrary additive error e, then
\(s h\ge D-\langle|e|\rangle\). The least weighted absolute shift
that can reach a zero vote from an endpoint is exactly D (use the
midpoint), or \((D-\tau)_+\) for the closed tie band by moving linearly
towards it. A common shift in both templates but not the observation
changes the residual; a common shift of all three cancels. Against
unrestricted test errors there is no guaranteed transfer: opposite test
endpoints can be paired with the same fixed probe data.

For the Gaussian benchmark, completing the square gives the nuisance
minimizer \((I+F_A^\top F_A)^{-1}F_A^\top b_A\). Evaluating at a
single trial nuisance before maximizing over all subsets gives the
top-k upper bound. Equal row variances alone do not justify choosing
the largest k gaps when rows are correlated. If a new measurement
were exactly predicted from earlier noise, a zero innovation variance
would mean either a redundant observation (also zero residual signal)
or noiseless discrimination (nonzero residual signal). Such a degeneracy
cannot occur under the positive independent noise floor used here.
The diagonal floor and the probe covariance are specified, not inferred.
Under a known joint Gaussian law, conditioning on training measurements
requires recentering and a Schur complement. Fitting templates does not
make that conditional law equal to the marginal benchmark.

## Counterexamples and optional change of rule

For half-gaps \(a>b>0\), unit independent Gaussian noise and zero tie
tolerance, the clipped two-probe error under the positive state is
\[
 \Phi(-2b)\Phi(b-a)+\tfrac12\Phi(-a-b)
   +\int_{-b}^{b}\Phi(-a-t)\phi(t-b)\,dt .
\]
The terms split the second observation below, above and within its
clipping interval. Two integration orders agree. For means
\(\pm(4,1,0.1)\), the clipped errors on rows (1,2), (1,3) and (1)
are 6.66258e-5, 3.31426e-5 and 3.16712e-5. Thus more rows can hurt
and choosing the largest two gaps need not be best for this score.
The matched error on (1,2) is 1.86899e-5. For a correlated example,
use half-gaps (1,0.99,-0.99) and a common loading (0,10,10) with unit
independent noise. Greedy information for two probes is 1.009704;
the last two together give 1.9602 because the common error cancels.

The optional `rule_synthetic.csv` has 720 rows. Each panel uses 8,192
common noise draws, with half loss for a tie. Sign symmetry lets one
positive state represent both states. Paired Monte Carlo errors concern
the synthetic draws only. A zero count is not zero population error.
`rule_phases.csv` retains all 300 phase, budget, order and score summaries.
The linear field scores use unit or prescribed coupled weighting; the
coupled weights are deliberately misspecified under independent noise.
For the additive probe-only drift, `nearest_flip_abs` is the infimum for
a strict reversal. Empty entries distinguish `start_tie` and `never`.
The attainable min/max use a **single** scalar within a given probe set,
not one global perturbation over every survey or all budgets. These
outcome-dependent envelopes are not recommendations to change readings.
`audit_extra.py` verifies the MAE score directly from the two losses,
independently recovers the finite crossings using scalar root searches,
checks the inverse-covariance weights using a nuisance-space solve and
replays the paired experiment. `extra.tex` reports the failure of the
matched-ranking benefit to transfer to the clipped score.

The statistical ingredients are standard; no novelty is claimed for the
Gaussian detection formula, sensor selection by conditioning, or variable
projection. `anomaly.bib` names the related detection and estimation
literature separately. The application-specific contribution is to check
the limits of each statement on this fixed geometry, not an optimality
claim for greedy acquisition or a new field design.
