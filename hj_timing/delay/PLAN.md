# Electrical update timing: analysis specification

This is a retrospective supplement, not a preregistration or a prospective trial.
The core replay and its historical analyses already exist. Freeze this contrast
before running the supplemental water scoring; there is no outcome-driven
selection of schedules, model, subset of dates, or budget here.

1. Use the original 13 in-model ports, 30 eligible electrical monitor surveys
   on 15 dates, and methods K, Z, ZK, F and Smooth (core label smooth). Average
   the signed survey scores within each electrical date, check stored date
   profiles, round those averages to eight decimals, and select two ports.
   Give every completion of a boundary tie equal probability. Hold a
   *distribution* fixed, not a randomly drawn realization of a tied pair.
2. Omit 16 July 2002 from all arms because no earlier monitoring decision
   exists. For the same remaining 14 decision dates t, use: (i) scores from
   the entire eligible date t; (ii) scores from the immediately preceding
   eligible decision date, strictly before t, with no wraparound; and (iii)
   the first eligible date (16 July), unchanged. The reference is not a
   decision. Include all eligible repeats on the source date, never just its
   last survey. No within-day ordering or time of availability is inferred.
   Confirm that the previous-date rule has ten 1-day and four 2-day gaps.
3. Run an electrical-only choice stage first; seal its 210 assignments,
   script and input hashes before the water stage. Use no current, past or
   future water readings in any choice. Do not refit the electrical models.
4. Score each frozen distribution on t + 1 calendar day, not on the day
   following its source profile. Use the primary shortfall: maximum positive
   increase across ports minus the mean within-pair maximum positive increase.
   Increases are next-day port medians minus each port's pooled 11–15 July
   median, truncated below at zero. Use existing core data for scoring only.
   Check current estimates against the original daily scores; also check
   current and first-date means against the original alignment analysis if
   those outputs are available. Do not distribute raw observations.
5. For each method report equal-date means in microSiemens per centimetre,
   previous-minus-current and first-minus-current differences, the number
   of changed distributions, and counts of lower/equal/higher shortfall for
   current relative to each comparator (absolute tolerance 1e-9). Include
   the range of mean differences after dropping each single date in turn
   as a sensitivity check, not an interval estimate. Do not test significance.
   This is a timing contrast with fixed decisions and targets, not a water
   feedback intervention, an economic estimate or a causal benefit of ERT.
