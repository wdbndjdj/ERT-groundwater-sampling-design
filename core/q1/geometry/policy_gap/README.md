# Frozen-law comparison

Run `python -B -X utf8 verify.py` here (standard library). The only data
inputs are `../../sampling/resolution/actions.csv` (selection sets) and
`../../sampling/resolution/features.csv` (public port geometry and upper
weights). The script checks the 270 upper-rule laws against the geometry,
uses exact integer hit counts and rational differences, and writes and
reopens the files below. See `DESIGN.md` for the scope locked before the
action table was opened. `insert.tex` is the one-page article fragment;
`preview.tex` wraps it for `tectonic -C preview.tex`.

* `instances.csv`: all support/date/budget contrasts. For a row labelled
  X-Y, set the depths in `left_worse_ports_m` to one and every other
  depth to zero to attain the largest shortfall of X minus Y. Use
  `right_worse_ports_m` for the reverse (a blank denotes an empty set).
  The first date is the decision date, the second is the next calendar date.
* `daily_shared.csv`: one profile per target date shared across six supports.
  The witnesses attain the two signed bounds for that day's mean.
* `summary.csv`: six individual supports plus one pooled row per contrast
  and budget. The range for the signed mean X-Y is
  `[-sharp_mean_right_minus_left, sharp_mean_left_minus_right]`. Multiply
  by the common upper bound on port responses. `mean_single_envelope`
  averages individual absolute suprema and need not be attainable for a
  signed mean with shared profiles. `worst_single` is the largest individual
  absolute supremum. `same_law` counts exact distributional equality.
  The suffix `reference_` compares a rule with its own 4 m block readout.
* `verification.json`: input and output hashes and counts.

The upper rule is a fixed ranking prescription, not a fixed pair across
supports. At two ports it picks 10.85 and 12.77 m on 4 m block means, but
9.09 and 10.85 m elsewhere. On the reference support K is uniform on the
six pairs of four tied ports. The signed daily K-minus-upper range is
$[-5/6,1/2]$; on each other support it is $[-1,1]$. As an independent
check, against any deterministic $k$-set $A$, the largest loss of a law
$\pi$ relative to $A$ is $1-\min_{j\in A}\Pr_\pi(j\text{ selected})$:
put the sole rise on a least likely member. The opposite extreme is
$1-\pi(A)$, attained by putting all rises outside $A$. All bounds here
condition on the frozen choices, not on a model of plausible water profiles.
