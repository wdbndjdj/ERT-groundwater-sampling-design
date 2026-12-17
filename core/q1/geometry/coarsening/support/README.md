# Independent checks of records 11 and 12

These are post-outcome calculations on the frozen 2002 Cape Cod replay.
No support, precision, tie rule or predictor was chosen here. The
original fits and scoring files are unchanged.

## What the fixed template does and does not reproduce

At eight decimals the upper interval, **read out anew on each support**,
is never worse than Z in the 270 date--budget--support comparisons.
This is a comparison to Z, not to every electrical model. It is not a
claim about 270 independent trials: there are only 15 target dates.

| Ports | Same distribution | Same utility | Upper better | Upper worse |
|---:|---:|---:|---:|---:|
| 1 | 74 | 90 | 0 | 0 |
| 2 | 72 | 90 | 0 | 0 |
| 4 | 56 | 71 | 19 | 0 |

In all 34 disagreements at one or two ports, both policies had
**zero clipped utility**, not zero shortfall. They occur only on water
dates 29 and 31 July, 2 and 4 August. At four ports the 19 gains are
repeated across supports on just five dates. The same upper interval
does not mean the same pair: the 4 m block readout takes 10.85/12.77 m,
the five other readouts take 9.09/10.85 m. Reusing the former pair
unchanged would lose to Z on 20 and 21 July in each of the latter five.
At the recorded four-decimal sensitivity setting, even the
support-specific upper rule loses to Z at two ports on those two dates
for the 4 and 2 m point readouts. Three upper scores there round to
one; Z selects a single pair rather than averaging over three.

## Why the three direction classes do not suffice

A positive or negative multiple plus an intercept preserves or reverses
the unsplit ranking **before rounding**. The 2 m block K coefficients
have positive slope on 14 decisions and negative slope on 21 July.
Among the 14, four ports tie at the top on eight decisions and five
on six (17--20, 22--23 July). Thus the three observed laws are not
the positive, negative and zero directions. Reconstructing the affine
profiles from the 14.61 and 29.23 m entries over all 90 K profiles has
maximum discrepancy below 8e-16. Rounding the reconstructed scores
recovers every K action. Using the rounded feature before this final
score rounding also recovers every K action.

On the 2 m block grid the unsplit weight at 18.28 m lies about 2.17e-8
below the top value. Four other ports have weights that round to one.
For an exact projection of the split features, tying those four forces
equal upper and lower coefficients: the four split points are distinct
on the line with sum one. The next point has sum 0.99999998, so tying
all five would force the zero direction and a complete tie. But a
nonzero, small projected difference can enter the same score bin. The
six resulting five-way ties are outside both exact direction catalogues
at all three budgets. This is a scale and rounding effect, not evidence
of an additional vertical degree of freedom.

| Readout | Exact laws at two ports, one/two features | With score rounding and free scale/intercept |
|---|---:|---:|
| 4 m block | 3 / 11 | 9 / 29 |
| 2 m block | 3 / 13 | 15 / 158 |
| 1 m block | 3 / 11 | 13 / 139 |
| Point (each grid) | 3 / 11 | 11 / 137 |

All features in this table are the prescribed eight-decimal features.
Changing the spacing of the **output** lattice can be absorbed by
unrestricted scale/intercept in the expanded catalogue. This is not
true when fitted coefficients are held fixed, or when the feature grid
itself changes. At 4 m block support, allowing quantized scores changes
the two-port, date-specific hindsight minima from 70.2662 to 66.7167
and from 6.1460 to 4.6778 µS/cm. The best fixed values at this support
and budget remain 76.3444 and 45.5667. Neither catalogue is a bound
on all possible uses of measurements.

## Independent proof and numerical checks

At fixed budget, a uniform boundary tie is identified by the intersection
and union of its labelled sets. A deterministic set is both. To generate
the laws without sweeping directions, enumerate every union of coincident
feature groups. Test a proposed prefix S by requiring positive projected
differences for all pairs inside versus outside S. Test nested prefixes
M strictly contained in B by intersecting the two systems for the same
direction. With first coordinate normalized to +1 or -1, each inequality
is an open rational constraint on the second coordinate. Test the two
vertical directions separately. Add equalities inside the boundary
group for exact ties, retaining the origin for a full tie. When B already
has size k, strict separation of B alone suffices for its deterministic
law. The converse construction in `proof.tex` works for any positive
spacing. It concerns one budget at a time, not independent rounding
choices for several budgets under one fixed fit.

Across six supports and two feature families, 4,748 feasible pairs of
strict cuts were verified (counting identical point geometries at each
grid, but not repeating pairs by budget). The angular cross-check
verifies 34,406 direction--budget--block incidences before deduplication.
The independent catalogue agrees with all 2,924 recorded policies,
including 85,709 labelled set occurrences. Of 1,080 fitted actions,
18 fall outside their exact classes and none outside the expansions.
Adding the 270 upper controls gives 1,350 checked decisions.

The water check does not enumerate tied choices to compute expectations.
Sort the boundary pool by utility and choose r additional ports. Exactly
binomial(j-1,r-1) completions have largest selected rank j, counting
from one. For each rank take the larger of that value and the mandatory
maximum, then average with those multiplicities. Ties in water values
do not change this count. Exact rational arithmetic reproduces all 144
reported bounds and 960 score-summary fields to within 3e-14.

## Offline reproduction

From `q1/`, using Python 3.10+ without third-party modules:

~~~text
python -B -X utf8 geometry/coarsening/support/check.py
python -B -X utf8 geometry/coarsening/support/prefix.py
python -B -X utf8 geometry/coarsening/support/compare.py
~~~

1. `check.py` requires the five record 11 CSVs (features, actions, dates,
   scores, daily). Optional sibling seals are checked if present. It
   produces `audit.csv` and `checks.json`. No water table is needed.
2. `prefix.py` uses only features and actions for its independent
   construction, then checks counts against `audit.csv`. The `prefix.csv`
   hashes use sorted intersection/union bitmask pairs, one pair per line.
3. `compare.py` also needs the record 12 tables and certificate, the
   local water input and its existing score seal. It checks all laws and
   memberships before reading water. It produces only `bounds.csv` and
   `comparison.json`, no raw field data. `brief.tex` and `proof.tex`
   are optional text snippets.
