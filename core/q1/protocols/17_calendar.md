# One utility, every retained sample: calendar fragility

Post hoc diagnostic on 16 December 2026; not a preregistration.
The record 16 certificates for the full Cape record are already known:
among the 13 policies only ZK (4/1215), smooth (1/210) and full-profile
persistence (1/6) had a positive empirical threshold-mixture advantage
against every fixed pair. Test only those three on this record; every
other policy already has no margin on the full sample. No refitting.

Can ONE common nondecreasing utility, with rewards in [0,1] and zero
at zero, preserve a positive mean advantage against EVERY fixed pair on
the entire record AND when one or more occasions no longer count?
Use the full empirical threshold set of protocol 16, including its
vacuous last column. For budget b=0,1,2,3,4, remove (a) any subset of
up to b target dates or (b) a run of up to b consecutive targets in
observed order, no wrap. For a given utility and static rival, compute
a paired gain per target, and average over the remaining targets only.
Maximize its worst such mean over rival pair and deletion set. Keep
the utility constant across all comparisons within a budget and removal
family. The static rival may depend on the deletion; it is not required
to pick one pair for all deletions. The all-record bound is recovered
at zero and the robust bound cannot increase with b. If implemented by
constraint generation, certify all omitted constraints by exact
separation: for each pair and deletion size, delete the largest gains or
the run with largest sum. Verify upper as well as lower bounds, without
rounding the calendars or reported certificates. Zero is allowed.

These are adversarial perturbations of the score, with the realized
sequence and full-profile inputs held fixed. They do not reconstruct
a new field history after a missing measurement. They are not confidence
limits, a prospective claim of benefit or a reason to select dates,
utilities, models, constraints or alternative primary endpoints.
