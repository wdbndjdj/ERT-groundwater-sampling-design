# Cape Cod: time of the electrical update

Use a completed, byte-identical core replay. Supply the directory ending in
`study/q1`, not the source release. Python 3.10+ and NumPy are required to
run the analysis; the independent verifier uses only the standard library.
Start with a **new** private output directory outside the study.

```sh
python -B delay.py --q1 study/q1 --out private-run --stage choose
python -B delay.py --q1 study/q1 --out private-run --stage score
python -B verify.py --q1 study/q1 --out private-run
```

Omitting `--stage` runs the first two stages in that order. The analysis
implements the retrospective specification in PLAN.md. It holds the decision
dates, next-calendar-date targets, port budget, tie rule and scoring rule
constant. It does not reconstruct the timestamp at which a field team could
have obtained any particular reading.

## Provenance and outputs

* The first stage verifies the survey roster and two core electrical locks.
  It reaverages signed profiles and enumerates tied optimal pairs by matching
  both ordered scores to the two highest rounded scores. Separately, the
  stored upper/lower-interval catalogue is used only as a lookup key: all
  75 observed distributions, including Smooth, match entries exactly. This
  is an empirical check and not a restriction on possible Smooth choices.
  The stage has no dependency on a water file or a water-derived score.
* The 210 assignments are written to `choices.csv` and sealed in
  `choices.json`. Pair indices count from zero in core geometry order. The
  source date is the only item varied within each model/decision. On ten
  decisions the preceding eligible date is yesterday; four have a two-day
  gap. All eligible surveys from the source date enter; none from later
  dates enter. For ten of the 15 source dates multiple surveys were eligible.
  The first-date profile uses both eligible 16 July surveys.
* Scoring first verifies the script, choice hash, and complete regenerated
  choice table. It then joins (decision, target, policy) to the core primary
  two-port shortfall table. It checks the 70 current scores against the
  original daily results and ten means against the earlier alignment study.
  `audit.json` records the score hashes and checks. The main script never
  reads raw or derived water observations.
* The independent audit reads original port choices and the core's derived
  water file **after** the run. It recomputes all shortfalls from rational
  medians, without using the score table, and checks every aggregate field
  to absolute tolerance 1e-9. It writes no water observations or daily scores.
  Input hashes in both audit records are relative to the q1 directory.
* Only `summary.csv` is intended as a public reference table. Keep generated
  assignments and local input files private. Shortfalls are in microSiemens
  per centimetre; lower is better. Each contrast subtracts current from the
  named comparator, so positive means the update helped. The `changed`
  counts compare full distributions, not their expected scores. The
  `current_lower`, `equal` and `current_higher` columns compare daily
  shortfalls. Drop-one ranges omit one target from the mean without changing
  that target's later role as a possible source date; they are not confidence
  intervals. The 14-date means should not replace full 15-date results.
