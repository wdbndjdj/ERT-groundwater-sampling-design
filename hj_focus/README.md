# Cape Cod: fixed depths and the value of later electrical updates

This offline supplement uses Python 3.11+ and only the standard library.
Extract to a clean directory without changing line endings. From that directory:

    python -B reproduce.py verify
    python -B reproduce.py run --q1 ../core-run/study/q1 --out ../focus-run
    python -B reproduce.py check --out ../focus-run
    python -B reproduce.py check --out ../focus-run --q1 ../core-run/study/q1

Replace the paths as needed. Use a **completed, checked replay** of
`WH_Reproduction.zip` (SHA-256
`b2fcc20e408324cb90749cc7fed5036520d4c6899a320fd66b1f341d9296f200`),
not the extracted source package. The destination must be new and outside
both trees. No download, installation, inversion or other add-on is required.

- `verify` checks the package manifest and selected aggregate identities only.
- `run` checks eight SHA-256 fingerprints, rebuilds the pair distributions
  from the stored electrical profiles, then scores them from derived water
  observations. It checks 45 primary daily scores against both exact core
  fractions and the core frontier table (absolute tolerance 1e-9). It also
  checks the upper pair and the best fixed one- and two-port scores on every
  target. All eight regenerated summaries must match `reference/` byte for byte.
- `check` reopens those summaries and the receipt. Adding `--q1` also
  recomputes the analysis. Keep the private run separate from the release.

## Reading the summaries

Decision dates are 16–26, 28 and 30 July and 1 and 3 August 2002. Each target
is the **next calendar day**, not the next survey. For each of 13 ports we
subtract the pooled median of five readings from 11–15 July from the target-day
median and clip negative rises to zero. Shortfall (µS/cm) is the largest rise
among 13 ports minus the largest rise captured. Tied pairs receive equal
probability after rounding each date-mean electrical score to eight decimal
places. Comparisons use exact fractions before display rounding.

- `singles.csv` and `pairs.csv` rank 15-target means, breaking display ties
  by port order. The anchor is the lowest-shortfall single port (12.77 m),
  identified **in hindsight**. `contains_anchor` is 1 for pairs including it.
  `omissions.csv` keeps this anchor fixed and drops one target at a time.
  The gap is the best mean without the anchor minus the worst mean with it.
- `stops.csv` keeps all decisions through the listed last update, then repeats
  that distribution over pairs. Positive gain means continued updates reduced
  expected shortfall. Wins, ties and losses compare scores on later targets;
  changed distributions need not change scores. Divide the summed gain by
  either the number of later targets or all 15 (zero through the stop).
  At the first ZK stop, these give 154.73 and 144.41 µS/cm, respectively.
- `timing.csv` compares current, preceding eligible and first distributions
  on the same **14** targets after the first. Drop-one ranges use 13 targets.
- `checks.json` gives the dates, input fingerprints and summary contrasts.
  Individual versus date-mean comparisons exclude the first decision date.
  Of 28 profiles, five are the only profile on their date. For the other 23,
  agreement is 23/23 for Z and ZK and 22/23 for K.
- `pairs_relative.csv` reranks the same pairs by the mean of the 15 daily
  shortfall fractions (0–1). Divide each shortfall by that day's maximum
  rise across the 13 ports, **before** averaging. All denominators are
  positive. Group membership still refers to 12.77 m, not the best single
  port under this alternative loss.
- `normalized.json` reports these means in percent and gains in percentage
  points over all 15 targets. The stop arrays follow `last_updates` in order.
  Changing the loss leaves the choices unchanged. Scaling each target by
  a positive constant preserves same-target ties but can change mean ranks.
  The separate `absolute_scale_omission` block uses µS/cm, not percentages:
  it reranks single ports and pairs on 14 targets after dropping 23 July,
  the only omission that removed strict separation on the absolute scale.

One sampler, one release. The pairs, dates and nested stops are not independent
experiments. These comparisons do not establish a field stopping rule, historical
availability, sampling costs, plume mass or transport.

## Source and rights

Kamini Singha (2019), *Data from Singha and Gorelick (2005), Saline tracer
visualized with electrical resistivity tomography: field scale spatial moment
analysis*, [HydroShare](https://doi.org/10.4211/hs.d2481d34e4414494a24a0be0f14bd3a1),
[CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). See the core
`DATA_AND_RIGHTS.md` and `q1/external_na/README.md` for terms and transformations.
This reanalysis provides derived summaries, not the original observations or
survey profiles. No endorsement or additional rights are implied.
