# Independent water-only depth check: Rifle, Colorado

After all Cape Cod outcomes and after inspection of the Rifle paper, file
metadata, sampling support, schedule and missingness, before computing
selection scores at Rifle. Not a public preregistration. Do not call this
an ERT inversion, a test of the injection-centred model, a one-day forecast,
a single-pulse experiment or validation of transfer of water conductance.
This is a boundary test for a fixed shallow preference versus updating
from previously measured water values; bromide is an independently measured
solute. Exclude other chemical, biological and radiochemical measurements.

Source: Long et al. (2015), 10.1594/PANGAEA.830258, CC BY 3.0,
SHA256 ca845843cc2e30001eddfc3141aa9dc5ee330ca56ab4ff4fb2d8427f61537aa2.
Use Br- [mmol/l], not total bromine [mg/l], at the three named multilevel
ports in each of CD-06 and CD-15 (4.04, 4.95 and 5.87 m below ground).
Require a complete three-port baseline before the first NaBr pulse, namely
6 August 2010; this excludes CD-12 and CD-13. Use one observation for each
label-day-depth; keep finite numeric zeros, do not infer zero from blanks or
censored strings. Do not assume that triplets are simultaneous. Compare
complete dates from the first pulse on 10 August at 16:03 to the end of
19 November, before a further 20 November pulse. Drop any release-day
triplet that is not known to follow the start. Report day gaps, within-day
spread, missing visits, censored values and dates lacking valid clock times.

For each well take the sequence of its eligible complete dates. For every
date from the second, use the immediately preceding complete date to make
a choice of two depths for the next complete visit. The target is each
port's positive Br- increment above its own 6 August baseline; shortfall
is the largest increment of the three minus the larger selected increment.
Aggregate visits equally within well and wells equally. Do not combine
these units with EC. Report the complete results separately by well.
Compare all three fixed pairs (upper two, outer two, lower two), uniform
over three pairs, persistence using the full previous signed profile, and
a policy seeing only its own two samples: start uniformly at the first
complete date, keep the larger signed increment (split ties evenly), then
draw a second port uniformly from the remaining two, including the dropped
port. Propagate exact probabilities; do not hand-pick a random seed. Use
the same complete visit dates for all rules. Also report best single
common fixed pair and separate best fixed pairs with hindsight. Include
the difference from the upper pair, the number of gain/tie/loss dates and
changes in policy relative to persistence at the first decision frozen
over all visits. Do not optimize a history parameter. Avoid inferences
from sample counts as independent replicates.

Sensitivity set: (i) require decision and target to be consecutive recorded
well visits with no intervening incomplete triplet, (ii) remove visits
with unspecified times or more than 60 minutes between depths, (iii)
score only one-calendar-day gaps when available (no imputation), (iv)
use signed rather than positive increases to score. Mark very small
supports. For restricted-date scores retain the original choice paths and
filter the scored transitions only. Exclude the baseline from time-quality
restrictions. If no data for a check, report n=0, not a zero loss.

Retain results of either sign. If analytically valid, the intended use is
a short extension in supporting information testing a general recommendation
to favour shallow depths or to update, not an additional electrical site.
Local code may read the full public archive; public summaries contain
only relevant aggregates. Preserve authorship, DOI and licence links,
identify data transformations and do not redistribute unrelated columns.
