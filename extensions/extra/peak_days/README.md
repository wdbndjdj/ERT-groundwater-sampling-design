# Cape Cod: where the five positive differences occurred

## Observed contrast

The largest rise among the 13 ports occurred at 9.09 m on 20–21 July and at 12.77 m on 22–24 July. Within Z's selected pair, 12.77 m gave the larger rise on four of those five dates; 10.85 m did so only on 21 July. On all five dates the mean positive rise was greater at depths corresponding to the upper half of the delivery interval than to the lower half (five-day means 364.55 and 93.82 µS/cm). On 19 July, by contrast, the rise at 16.43 m gave K an advantage over Z under the same scoring rule.

## What the comparison measures

These are **target dates** in 2002, not survey dates. For each of the 13 in-domain ports, subtract the median of five pooled readings from 11–15 July from the target day's median specific conductance. The score uses the positive part of this difference. K averages the best rise within each of six equally likely pairs from 10.85, 12.77, 14.61 and 16.43 m. Z selected 10.85 and 12.77 m on all five target dates. Both face the same daily maximum, so K's expected shortfall minus Z's equals Z's captured rise minus K's expectation.

| Target dates | Number | Upper mean positive rise | Lower mean positive rise | Mean shortfall reduction |
|---|---:|---:|---:|---:|
| 17–19 July | 3 | 0.75 | 4.80 | −11.67 |
| 20–24 July | 5 | 364.55 | 93.82 | +119.63 |
| Remaining targets, 25 July–4 August | 7 | 1.875 | 8.50 | −14.50 |

All values are in µS/cm. Average ports equally within each date, then dates equally within each period. The last group includes 25–27, 29 and 31 July and 2 and 4 August. The model's existing 14.6 m split places four sampler ports in 7.0–<14.6 m and five in 14.6–22.2 m, including 14.61 m in the latter. The other four in-domain ports remain eligible for the full-profile maximum. These are descriptive depth groups, not hydraulic boundaries or depth-integrated measurements. The table concerns positive rises, not signed differences: after 24 July both signed group means were negative.

On 20, 22, 23 and 24 July, 12.77 m led the four ports tied under K. On 21 July 10.85 m led. K included the daily leader in three of six possible pairs. For the other three pairs the difference depended on their own best port, so the gain cannot be attributed solely to the leading port. Over those five dates the mean captured rise was 584.9 for Z and 465.27 for K. The mean positive rise at 12.77 m was 575.5: the second port added 9.4 to the pair maximum on average. This arithmetic does not assess a separately fitted one-port policy.

## Why 19 July is consistent

The timing illustration compares nine readings at 16.43 m with the last pre-release reading at 06:34 on 16 July: the **mean** difference was +77.2 µS/cm. The 15-port mean over eight complete profiles was −5.6 µS/cm against that same reference time. Under the **median** scoring rule with the pooled reference, the 16.43 m rise was +70 µS/cm. Z captured zero; K captured 35 in expectation. This earlier response at a deeper port and the later upper-depth contrast coexist. They do not establish a transport direction, a concentration, a velocity or the cause of the contrast. The five dates were identified from the original comparison, not selected prospectively.

## Reproduction

Run **python -IB peak_days.py STUDY_Q1** with Python 3.10 or later. Replace STUDY_Q1 with the generated study/q1 directory containing external_na/derived/water.csv, external_na/derived/water_channels.csv and sampling/depth/actions.csv. The standard-library script checks the recorded two-port choices and prints aggregated JSON, using exact fractions before rounding. No raw observations are distributed.
