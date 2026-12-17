# Fixed rankings, changing actions and observed water utility

This is a **post-outcome** check of the 2002 Cape Cod replay in records
07, 09 and 10. The original fits, all reported outcomes and the first
pair repeat were known. Nothing here selects a new fit, split, precision
or sampling schedule. All dates below refer to water targets unless
explicitly described as decision dates. Unless marked signed, the outcome
is the nonnegative increase of the next calendar day's median above the
pooled reference, with the maximum taken over selected ports **before**
averaging over ties. Shortfalls and utility differences are in µS/cm.

**Result.** A single non-updated ranking from the existing two-layer
family matches Z's expected utility on 43 of 45 date--budget cells and
improves it on two. It matches the *selection distributions* on just
39 cells. At four ports no static distribution, even outside that model
family, can match all dated utilities. The distinction matters: failure
to reproduce the exact outcome sequence is not evidence that changing
the ranking helped. These are comparisons on this archive, not claims
about a prospective decision, independence of dates or ERT in general.

## 1. What can be identified?

Let \(Q_{tk}\) be a probability distribution on labelled \(k\)-subsets,
\(U_t(A)=\max_{j\in A}w_{tj}\) and \(U_t(Q)=\sum_A Q(A)U_t(A)\).
Comparing expected shortfalls reverses utility differences. We distinguish:

1. **Action equality**: every labelled set has the same probability.
   Since the uniform completion rule gives equal probability to all
   maximizing sets, equality is tested on full supports, not one winner.
   This is equivalent to equal expected utility for *all possible*
   nonnegative profiles. For a specified set \(B\), let \(w_j=0\) on
   \(B\) and 1 off \(B\). Only the set \(B\) fails to hit a 1, so expected
   utility is \(1-Q(B)\). This yields each probability separately.
2. **Replay equality**: expected utility is identical on the 15 recorded
   dates. This is weaker, but is equivalent to equality under every
   reweighting of these dates: include the point masses. In contrast, at
   \(k=4\) three deterministic sets match the mean but none match all dates.
3. **Never worse**: expected utility is at least as high on every recorded
   date. This is equivalent to a weak advantage for every reweighting,
   allowing strict gains. It does not imply replay equality.

Here a fixed lottery means a distribution with the **same marginal law
on each date**, whether drawn once or repeatedly. No equality of realized
random samples or of joint laws over time is asserted. A date-dependent
rule that uses the calendar rather than ERT is not ruled out by any
impossibility result for static rules.

## 2. Checking a common order

For a fixed score \(h\), all maps \(x_{tj}=f_t(h_j)\) with strictly
increasing \(f_t\) preserve its weak order, including equality. Conversely
the same weak order implies such a representation: assign the observed
scores to the ordered distinct levels of \(h\) and interpolate strictly
between levels. This covers a positive slope plus intercept or a positive
multiple of one coefficient direction. Agreement on selected budgets
alone need not identify the full order. Additional rounding is not a
strictly increasing map.

**General feasibility test.** For each proposed uniform top-\(k\)
support take its intersection \(M\) and union \(B\). First verify the
support consists of all choices of \(k-|M|\) members of \(B\setminus M\)
added to \(M\). For a non-singleton support impose
\(M\succ B\setminus M\succ B^c\), with all members of the middle tier
tied. For a singleton impose just \(M\succ M^c\). Add the strict
comparisons required by the base ranking if only its ties can be
refined. Merge required equalities across budgets and dates. A common
weak order exists exactly when no strict edge lies within a merged class
and the remaining strict graph is acyclic. Necessity follows from order;
a topological sort of the classes proves sufficiency. A strict refinement
cannot generate a non-singleton lottery under uniform boundary completion.

Here the four-way top tie of K is fixed. The script exhausts its 24 strict
orders and 75 weak orders (ordered partitions, including the unrefined
tie). The strict orders give 12 different triples of laws for budgets
1/2/4, the weak orders 39. Three weak orders reproduce both of Z's
one- and two-port dated utilities. All tie 10.85/12.77 m at the top
and differ only below them. Nine weak orders reproduce just the
two-port utility, including four strict orders. At four ports the K
completion is forced, agreeing with Z's distribution on three days
and its utility on eight. No refinement of that tie adds 7.26/9.09 m.

## 3. Common two-layer direction

Enumerate pairwise equality rays, both coordinate axes, intervening
sectors and the origin using the eight-decimal vertical features as
integers. Adjacent rays have positive determinant; summing them gives
a strict interior direction. Scores and ties are exact on that grid.
The 26 rays yield 21 distinct triples of laws, 10 of them attainable in
the closed nonnegative quadrant including the origin. These are *not*
the Cartesian product of the three single-budget catalogues.

An independent check explains the count. Write \(H_k\) for the convex
hull of the size-\(k\) subset sums. In a common direction the support
value of \(H_1+H_2+H_4\) is the sum of the three support values; a
decomposition reaches that maximum exactly when every summand does.
Thus the exposed face of the sum specifies the three exposed faces:
the points in each summand occurring in decompositions of this face
are precisely its own maximizing points. Conversely the three faces
determine their sum. For the 6, 21 and 95 distinct subset points this
Minkowski sum is a decagon. Its 10 vertices, 10 edges and the complete
tie give 21 triples. Reinstating every labelled subset at the maximizing
points recovers exactly the same 21 triples as the rank sweep.

| Budget | Number of two-layer laws | Distinct Z laws | Best static action matches | Best static utility matches | Never-worse laws |
|---|---:|---:|---:|---:|---:|
| 1 | 11 | 2 | 14 | 15 | 1 |
| 2 | 11 | 2 | 14 | 15 | 1 |
| 4 | 15 | 3 | 11 | 13 | 1 |
| 1, 2 and 4 jointly | 21 | 3 | 11 | 13 | 1 |

Joint matches require agreement in all three budgets on that date.
Among the 21, only the triple produced by the upper template is never
worse. The law, not the direction, is unique: for coefficients \((a,b)\)
the same triple results whenever
\[
a>0,\qquad -702133/13627 < b/a < 11894291/16904611 .
\]
These strict inequalities put the 10.85/12.77 m group first and
7.26/9.09 m second, above every other group. They follow by comparing
the two groups with one another, the zero group and all lower groups;
the script checks the characterization on every ray and sector.
The coordinate axes are shown separately in `comparisons.csv`; the
lower template does not share this result. No angular prior is assumed.

For Z the upper rule and daily decisions agree in utility for every
date at one and two ports. For four ports the upper rule improves
31 July and 4 August by 5 and 16; average shortfall is 27.1333 rather
than 28.5333. If clipping is removed at two ports, it improves 4 August
by 8 and ties otherwise. The finding is not universal: ZK outperforms
this static template by 2/3 and 4/3 at one and two ports on 17 July
and ties on the other 14 dates. At four ports it wins twice and loses
three times. Two distinct catalogue rules suffice to cover Z's exact
joint replay if allowed to switch with hindsight, versus three distinct
triples needed to reproduce the actions. This is a coverage statistic,
not an available choice schedule.

## 4. Exact bounds for arbitrary fixed lotteries

Write \(d_t(A)=U_t(Z)-U_t(A)\), indexing Z by the budget in question.
A fixed lottery \(p\) reproduces the replay iff
\(\sum_A p_A d_t(A)=0\) on every date with \(p\ge0,\sum_Ap_A=1\).
For dominance replace equality with \(\le0\). The following post-hoc
certificates use rational arithmetic on the supplied decimal records;
they are not fitted predictors.

* **One port.** All 13 choices satisfy
  \(29d_{\mathrm{21\,Jul}}+94d_{\mathrm{22\,Jul}}\ge0\), with equality
  only at 10.85 and 12.77 m. These have opposite, nonzero residuals on
  21 July. Exact matching therefore forces equal mass, which works on
  all dates. Even a never-worse fixed lottery must give the same law.
* **Two ports.** On 22 July all 78 residuals are nonnegative, leaving
  only 12 zeros eligible for an exact match. On 20 July these are all
  nonpositive, leaving 11. On 21 July these are all nonnegative, leaving
  only the 10.85/12.77 m pair. It works on every date. Without clipping
  the 22 July and 4 August constraints already exclude all 78 pairs.
* **Four ports.** Every one of the 715 sets satisfies
  \(16d_{\mathrm{29\,Jul}}-13d_{\mathrm{4\,Aug}}\ge128\). Linearity and
  the triangle inequality imply
  \(\min_p\max_t|\sum_Ap_A d_t(A)|\ge128/29\).
  Keep 9.09, 10.85 and 12.77 m and draw the fourth from 14.61, 16.43,
  25.61 and 27.46 m with probabilities \((19,1,1,8)/29\). The maximum
  absolute residual is exactly \(128/29\). This certificate is outside
  the fixed-direction restriction. It also attains the bound jointly
  across all 45 cells: randomize the first two positions uniformly
  between 10.85 and 12.77 m, put 9.09 m third, and use the lottery for
  fourth. Any order for remaining ports completes the randomized list.
  The certificate remains an impossibility of exact matching if the
  archived outcome entries change by less than \(64/29\) uniformly and
  the action laws stay fixed: the maximum, hence each expected utility,
  is 1-Lipschitz in the profile sup norm.

The last inequality excludes *equality*, not improvement: 20 individual
four-port sets are never worse than Z. The corresponding exclusion
traces for ZK at all three budgets are in `certificates.json`. Each
trace restricts support successively to zeros of a one-signed residual
on the remaining sets.

## 5. Resolution and reproducibility

All 15 unrounded K score profiles have the same weak order as the stored
unsplit template. Its leading blocks differ by only \(2.117\times10^{-13}\)
in the **stored decimals**. Profiles in the same eight-decimal bin,
preserving exact within-block ties, can put either group first or tie
them. For an unrestricted sup-norm perturbation of the two block
weights the first equality occurs at half their gap, by the triangle
inequality, attained by moving both to their midpoint. This is a
property of numerical resolution, not a field uncertainty estimate.
At the originally reported precisions 4, 6, 8 and 10 all rounded K
decisions are unchanged. At 12 decimals rounding the fitted scores
instead of the fixed feature changes the one- and two-port distributions
on one date. At 14 decimals or with no rounding both agree again, now
selecting the deeper pair rather than K's six-way lottery. The upper
template is not a refinement of the unrounded K order.

From `q1/` after stages 07--10 run
`python -B -X utf8 geometry/coarsening/fixed.py` (standard library,
Python 3.10+). The local water table is an input, not a distributed
output. No original scoring module is imported. `certificates.json`
records hashes and exact verification traces; port indices in that file
are zero-based, shallow to deep. `resolution.csv` distinguishes score
rounding from feature rounding. `matching.csv` reports date matches,
exact equality on means, equality on all dates, never-worse counts and
minimum covering rule counts. A blank cover entry means no collection
from that family can match all dates even with hindsight. Counts
refer to distinct laws, not interchangeable directions or permutations.
`comparisons.csv` gives aggregate contrasts for both existing axes.
`brief.tex` and `extract.tex` are optional main-text and supplement
passages, not both required.
