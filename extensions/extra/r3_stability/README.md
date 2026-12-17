# R3: did small rank gaps explain the difference from Z?

**The five-day contrast arose without a switch.** For targets 20–24 July 2002, the archive rule chose the same two shallow ports (zero-based 0 and 1; 7.26 and 9.09 m) on all five preceding decision days. Its shortfall was lower than Z's for two targets and higher for three. The losses below are for the locked maximum endpoint, in µS cm⁻¹, not electrical ranking units.

| Target, July | R3 | Z | R3 − Z | Rank 2 − 3, 100 ln units |
|---|---:|---:|---:|---:|
| 20 | 0 | 54 | −54 | 0.589018 |
| 21 | 0 | 161 | −161 | 0.609654 |
| 22 | 761.5 | 0 | +761.5 | 0.699227 |
| 23 | 477 | 0 | +477 | 0.673042 |
| 24 | 215 | 0 | +215 | 0.629448 |
| Mean | 290.7 | 43.0 | +247.7 | |

The five paired differences sum to +1,238.5. Over all 15 targets the mean shortfall was 121.97 versus 45.57 (+76.40); the other ten targets averaged −9.25 in paired difference. The largest daily disadvantage in this window coincided with the **largest**, not smallest, rank margin.

**Three pairs, three switches.** Starting at (11,12), the unordered pair changed on the decision dates 17 July to (0,1), 30 July to (0,12), and 3 August to (11,12). The corresponding margins were 0.421964, 0.197003, and 0.662197. On 1 August the first two exchanged order without changing the pair.

**Small contrasts, not rounding ties.** The margin is the second minus third largest mean of 100 ln(reference/current), before rounding; it is dimensionless. Across 15 decisions it ranged from 0.160719 (1 August) to 0.699227 (21 July). This corresponds to only 0.161–0.702% separation between geometric-mean ratios, using 100[exp(margin/100)−1]. Even the minimum exceeds 16 million eight-decimal rounding steps. Rounding both scores can change their gap by at most one step. If archive tokens were also rounded to the nearest displayed digit, a conservative bound on gap error is −400 ln(1−e) < 0.006141, where e is the largest half-digit divided by its printed value across the cells used. This bounds formatting only, not measurement or inversion uncertainty.

**Reproduce.** From the extension package root, substitute the private
input directories defined in the top-level README. Run the R3 rank and
score steps first. The script checks the 15 choices before joining previously
scored shallow and Z results for the five specified targets only. Blank
losses elsewhere are intentional.

    python -IB extra/r3_stability/margins.py RAW/R3_inversions.zip LOCAL/archive_actions.json LOCAL/archive_summary.csv STUDY/audit_sampling/endpoint/results/daily.csv

Standard output is a locally generated CSV with zero-based port IDs.
The daily input table and margin report are not included in this package.
