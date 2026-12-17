# Sampling-depth study: additional analyses and figures

Extract this package separately from `WH_Reproduction.zip`. Keep both
archives unchanged. From the directory containing this README, run:

    python -I -S -B verify.py

This offline, standard-library check verifies the file inventory, SHA-256
hashes and basic syntax. Compare the printed manifest hash with the separate
release receipt. It does not refit models or establish scientific validity.

For analyses use the main package's pinned Python 3.13 environment with
assertions enabled. First follow its README and data terms. In the commands
below **replace each uppercase path**: `CORE` is the extracted main package,
`RUN` its completed private run, and `STUDY` is `RUN/study/q1`. Use trusted
inputs: some checks import code from that study. Keep the inputs unchanged.
Use fresh output directories outside both packages and the completed run.

## Cape Cod scoring checks

    python -IB extra/tolerance/tolerance.py STUDY --check extra/tolerance/trial01
    python -IB extra/radius_verify/verify.py --study STUDY
    python -IB extra/controls/distributed.py STUDY --check extra/controls/summary.csv
    python -IB extra/fraction/fraction.py STUDY --check extra/fraction/summary.csv
    python -IB extra/peak_days/peak_days.py STUDY

The first two commands check the supplied scoring-radius certificates. To
solve afresh, replace `--check extra/tolerance/trial01` in the first command
with `--solve NEW_PROOFS`. The remaining checks cover distributed controls,
fractional shortfall and the July contrast. The dated notes record exploratory
choices, not public preregistrations or independent confirmations.

## Print figures and supplementary plots

    python -IB extra/graphics/redraw.py STUDY NEW_ART --check
    python -IB extra/portability/si.py CORE RUN
    python -IB extra/portability/si.py CORE RUN --redraw NEW_PLOTS

For the four supplementary plots from public tables alone use
`python -IB extra/portability/si.py CORE --redraw NEW_PLOTS`. Figure hashes
can depend on fonts and rendering libraries. See `extra/graphics/README.md`.

## Optional R3 archive analysis

This is a conditional reading of earlier inversion files, not a reconstruction
of the original inversion software or a new validation site. Cape Cod source:
K. Singha (2019), HydroShare, DOI `10.4211/hs.d2481d34e4414494a24a0be0f14bd3a1`,
CC BY-NC 4.0. See the main package's `DATA_AND_RIGHTS.md`. No original
observation files, inversion volumes or decision tables are included here.

Use a private directory `RAW` containing unchanged `geometry.zip`,
`ER_data_files.zip` and `R3_inversions.zip`. If permitted, this **network**
command fetches the main Cape Cod inputs plus the optional inversion archive:

    python -IB external_na/fetch_cape.py --raw RAW --include-inversions

Otherwise supply the files locally. Use one new private directory `LOCAL`
for the rank, score and check steps, in that order. Freeze choices before
reading water outcomes. Keep all generated files private.

    python -IB extra/r3/archive.py rank RAW LOCAL
    python -IB extra/r3/archive.py score RAW LOCAL --study STUDY
    python -IB extra/r3/archive.py check RAW LOCAL --study STUDY
    python -IB extra/r3_second_score/verify.py LOCAL/archive_actions.json STUDY/external_na/derived/water.csv --table extra/r3/expected.csv
    python -IB extra/r3_stability/margins.py RAW/R3_inversions.zip LOCAL/archive_actions.json LOCAL/archive_summary.csv STUDY/audit_sampling/endpoint/results/daily.csv
    python -IB extra/r3_open_layout/audit_r3.py RAW
    python -IB extra/r3_open_physics/check_r3_depth.py RAW

The independent score checker compares all seven settings against the
aggregate reference; add `--out NEW_CHECK` for exact tables and witnesses.
The margin check prints CSV. Compare the layout JSON with
`extra/r3_open_layout/expected.json` and depth diagnostics with the table in
`extra/r3_open_physics/README.md`. Neither of these last two checks reads
water outcomes. Stop on any error; do not bypass a changed input hash.
