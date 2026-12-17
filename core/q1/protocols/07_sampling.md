# Would electrical information improve the choice of two sampling depths?

Internal retrospective extension, 16 December 2026. The electrical field results,
published response times, the record at 16.43 m, the full-profile and outlet daily
means and the overall phase pattern were already known. No comparison of this
port-selection decision has been run. This is not a prospective trial or a blind
recovery of the multilevel record. Report the full decision, including failure.
Do not choose a strategy, budget, lag, threshold, subset or tie rule by outcome.

## Information sets and action

The field inventory includes 15 multilevel ports. Select among the 13 within the
6--30 m vertical model domain (7.26--29.23 m). Ask which two distinct ports at the
central sampler would yield the larger increase in specific conductance in at
least one sample on the *following calendar date*. Two is a small fixed budget,
not a cost optimum. Each action is a pair of depth ports, not a borehole or a
reconstruction of mass. Include all unflagged monitoring dates, day 0 included.
There is no imputation across dates. Same-date replay is a timing sensitivity
only. Do not use a shot time. The next day is a nominal lead by calendar label,
not a guaranteed 24 h lead or proof of real-time processing.

For each survey, use the signed electrical observations passing the later pre-salt
and THIS survey's filters, independently of other surveys. Do not use the
multi-date common support. Fix the well interval, background, order/electrode
terms, and loss as before. Fit all eligible keys on the four boreholes, without
using water responses. For F, choose one of the same 117 locations by the mean
of six borehole-pair MdAEs (training on the complement pair and its single-hole
measurements). Average the full fit physical fields at tied optima within 1e-10.
For the distributed smooth model with two background directions, set the residual
precision by this same electrical validation rule and grid, including the limiting
background. In a matched fit give the residual well direction the previous
additional prior variance, leaving that precision fixed. Also report the full
isotropic smooth and separately tuned well-favoured models; use the largest
precision within 1e-10 of the best score. No outer electrical score is claimed
from this choice. It is the subsequent *water* observation which is withheld.

Average each physical field across the four cells touching (7,5) m horizontally.
Assign each port the value in its 4 m depth interval. Average survey signals
within the date, then favour the two largest signed bulk changes. Average utility
over all completions of the tied set at the budget boundary (round port scores
to 8 decimal places in 100-log units); no tie broken by depth or measured water.
This restrictive step function is intentional. K and F have almost no freedom
to represent a short vertical pulse; differing horizontal positions with the
same vertical profile need not yield different decisions. This is a test of the
practical reach of these very models, not all ways to invert time-lapse ERT.

## Water outcome and controls

For each port subtract its median on 11--15 July from the daily median (count all
finite samples, require at least one per port, report missingness). Clip below
zero **only for evaluating targeted detection of an increase**. Utility is the
larger of the two positive changes in microSiemens per centimetre. Regret equals
the best of 13 minus that value. Report mean regret over calendar decisions,
not independent confidence intervals. Include equality with the best and count
ties. Checks: no clipping; daily mean with mean pre-salt baseline; same date;
omit day 0; require at least three observations per port; budgets 1 and 4.
Report calendar records even when the best is zero; also give the nonzero count.

Compare with uniform sampling without replacement (enumerate all pairs), the
shallowest in-zone ports, the ports nearest the original delivery-interval
midpoint and persistence (rank signed water changes on the decision date;
this stronger control requires a full water profile on that date). Ties in
the latter use the same averaging rule. Report the retrospective best fixed
pair as a descriptive comparator only, not an available choice. No comparison
with the outlet as if it were a single port. Interpret all scores as an archive
replay under knowledge of site geometry, not a treatment or design guarantee.
Rebuild the water target from its own table only after freezing electrical
rankings. Re-test date isolation on a truncated copy of the electrical records.
