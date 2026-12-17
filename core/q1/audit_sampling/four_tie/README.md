# Four tied depths: direct workbook check

This retrospective data check uses the archived 4 m electrical scores and the source workbook only. It does not read the water export, prior actions or production scores. Mean shortfall is in µS/cm over the same 15 decisions. The daily benchmark is always the best response among all 13 in-domain ports, including when the candidate pair is restricted to four.

**Reproduction.** From the q1 root, with Python 3.10+ and a fresh output directory:

    python -I -B -S audit_sampling/four_tie/check.py --q1 . --out LOCAL_RESULTS

The script pins protocols/13_completions.md, sampling/depth/dates.csv, external_na/biff8_read.py and the authorized local copy of external_na/raw/MLSdata2002.xls. Obtain the workbook separately under its original licence. No water measurements, daily outcomes or date-by-date choices are distributed. The BIFF8 reader only reads cells; macros and formulas do not run. Input and output hashes are in results/checks.json.

**Reconstruction.** The script recomputes K's tied leaders and Z's selected pair from the electrical columns rounded to eight decimals. It independently joins port labels to the “data” worksheet and builds dates from the month, day, hour and minute cells. At every port the reference pools five finite measurements over 11–15 July. For the next calendar date it subtracts this reference median from the port's daily median and clips negative changes to zero. Pair reward is the larger of the two resulting increases. The comparison uses the same pair weights on all dates unless explicitly labelled per-date hindsight.

**Aggregate results.** Let A, B, C and D denote 10.85, 12.77, 14.61 and 16.43 m, respectively. The six fixed shortfalls, in order AB, AC, AD, BC, BD, CD, are 45.567, 113.400, 78.600, 48.700, 30.500 and 141.300. The three equiprobable complementary splits AB|CD, AC|BD and AD|BC give 93.433, 71.950 and 63.650. Uniform choice over all six gives 76.344. Z gives 45.567 and matches AB's reward on every date.

Choosing the best complementary split in hindsight each day still gives 63.650: AD|BC is always among the minimizers. All three split scores tie on 11 dates and two share the minimum on the other four. Among single pairs BD is best on 14 dates including ties. Choosing afresh each day reduces 30.500 to 27.367, with three minimizers on nine dates and six on six dates. No single pair or complementary split is uniquely best on any date. Counts in results/choices.csv include ties and therefore do not sum to 15.

**Inclusion constraint.** The decision variables are six pair probabilities summing to one. Each of the four inclusion probabilities is constrained to the interval [1/2−d,1/2+d]. The script enumerates feasible vertices by exact integer elimination, without assuming an analytic envelope. In a separate program with d as a seventh variable, equality with Z's mean first becomes possible at d=1085/3978≈0.272750. The sole minimum-deviation vertex assigns AD, BC and BD probabilities (452,452,1085)/1989; the four inclusion probabilities are (452,1537,452,1537)/1989. This is a retrospective bound, not a prescribed sampling rule.

results/deviation.csv reports both extrema for a fixed distribution and both averages of the separate daily extrema. At d=0.25 the fixed minimum is 47.075, still above Z, while daily hindsight reaches 45.508. Those are different information sets. An additional floating-point HiGHS check of the 16 fixed extrema and the threshold differed by at most 2.85×10⁻¹⁴. A clean replay with just the script and the four pinned inputs reproduced the three output files byte for byte.
