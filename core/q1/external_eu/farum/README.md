# Farum: two injection campaigns, one cross-borehole ERT installation

This is a measurement and geometry package, **not** a fitted model or an independent survey of the source positions. It covers the nine stationary electrode boreholes at Hvedemarken, Farum, Denmark, and two nonrandom multiwell interventions. Use [ATTRIBUTION.md](ATTRIBUTION.md) for data rights and [EVIDENCE.md](EVIDENCE.md) for sources, timing discrepancies, persistence and quality limitations.

## Offline reconstruction

Run from this directory with Python 3.10+; the four commands below need only the standard library. The first checks file integrity and the next three write derived CSVs into a separate directory. The scripts do not download data, start subprocesses, evaluate archive software or extract arbitrary ZIP members to disk.

```text
python -B verify.py
python -B build.py --out rebuilt
python -B register.py --out rebuilt
python -B audit.py --data rebuilt --out rebuilt
```

Optional checks, using independently retrieved originals described in [EVIDENCE.md](EVIDENCE.md). The first two take the **complete** Zenodo input archive, not this subset. The last requires PyMuPDF, Pillow, NumPy and SciPy and the full-resolution paper PDF. A different PDF composition or image decoder may alter marker centroids; the supplied pixel table is enough for offline registration.

```text
python -B prepare_subset.py /path/to/inversion_inputs.zip --out rebuilt/selected_tx2.zip
python -B check_m15.py /path/to/inversion_inputs.zip --pairs rebuilt/pairs.csv --out rebuilt
python -B digitize.py /path/to/LEVY2022.pdf --out rebuilt/marker_pixels.csv
```

Local verification used Python 3.13.12. Optional marker extraction used PyMuPDF 1.28.2, Pillow 12.2.0, NumPy 2.4.6 and SciPy 1.17.1. Rebuilding directly from the complete Zenodo archive and the paper reproduced the 16 generated CSVs and the subset ZIP byte-for-byte on this installation. On other platforms compare member hashes rather than ZIP compression bytes. SHA256SUMS checks the distributed files before modification, not external source authenticity.

## Reading the files

1. `inputs.csv` maps line and integer round to calendar date, GQ/DQ status from the 2023 technical report, exact member, bytes and SHA-256. `selected_tx2.zip` contains unmodified AarhusInv-format field inputs, not raw instrument waveforms or recovered conductivity images. One file per qualifying round and transect; the published acquisition table, not the mere existence of other files, controls inclusion.
2. `electrodes.csv`: ID = 32 × (borehole number − 1) + level counted shallowest first. These are **local** IDs, not original instrument numbers. Use x east, y north relative to E7 (711332.500, 6191134.684 in the TX2 coordinate system), and z negative below the surface datum. Coordinates are in metres. No datum/zone conversion beyond resolving the two UTM-axis orderings is assumed. All 288 IDs occur in at least one input. Actual printed depths span 10.45–20.20 m; do not snap to a uniform 10 m top.
3. `sources.csv` uses the same horizontal origin, with depth endpoints **positive down**. F1 is from WRR Fig. 1d, F2 from Fig. 5. `F2_m01` … `F2_m14` are map-order labels, not a crosswalk to field IDs. No per-well dose is inferred. `sources_F1_alternative.csv` holds the entire Fig. 5 red-marker alternative. `marker_pixels.csv`, `registration.csv` and `registration_controls.csv` retain image inputs, leave-one-out diagnostics and alternatives. Coordinates are printed with extra decimals for reproducibility, not survey accuracy.
4. `measurements.csv`: one record per selected TX2 data line, including excluded rows. The line number is one-based, counting a blank or labelled first line. A/B/M/N and `res_ohm` retain **original order and sign**. `q_key` orders each dipole by increasing electrode ID without exchanging current and potential dipoles. Multiply the original resistance by `polarity` to use this canonical order. `family_key` also groups reciprocals. `rho_ohm_m` is the archive's apparent resistivity, not a model value. `dev` and `current_A` are the archived Dev and Current fields; current can be signed. Do not divide Res by current again.
5. `pairs.csv`: each contrast uses only same-transect joins on ordered current and potential dipoles. **Both A/B/M/N and signed resistances are already canonicalized** here. Within each contrast, repeated same-borehole keys across lines are retained once in fixed priority TZ, NS, DS; `also_lines` identifies other eligible lines. Reciprocal groups are not copied into one another. `configuration` is single-borehole (SB), current and potential dipoles in separate holes (AB-MN), or a shared pair of holes for both dipoles (AM-BN). `pair_counts.csv` gives individual lines before merging, then merged counts. `overlap.csv` distinguishes shared coordinates from identical readings.
6. `common_support.csv`: F1 (R3→R4) and F2 (R8→R9) both observed with the same four electrodes. **The control indicator here is key membership, not line identity.** Use `layout_support_audit.csv` with `manual_window=1` and `same_line_control=1` for a shared R3 reading across three contrasts. The audit table supplies normalized R3, R4, R8 and R9 values even for explicitly marked, excluded rows; apply an eligibility column before any logarithm.
7. `coverage.csv`, `audit_pairs.csv`, `audit_joint.csv` and `layout_support_audit.csv` report only measurement QC and common support. `m15_TZ.csv` supplies alternative archive flags for the F1 treatment-zone pair only. `events.csv` records conflicting source dates rather than treating nominal day labels as calendar measurements.

## Fixed decisions, before response analysis

- TZ: E6, E7, E8, E9. NS: E2, E5, E7. DS: E1, E2, E3, E4. Full-line variants were selected before additional residual-based pruning: early `f_LL_Ob`/unthresholded `fObStd` records, later `fObStd` or full-line `rebuilt` records. This does not imply that every acquisition or every processing step upstream is recoverable. No R2 input; no DS after R5 or NS at R6. For R10 NS use `HXB_E257_R10_rebuilt.tx2`, not a merged union of variants. No `_M_15`, `AutoProc`, electrode-removal or no-SB variant enters the primary join.
- All selected files have either the common header or a blank first line. For blanks, use the same positional DC fields as in the labelled files: xA…xN, dA…dN, UTMxA…UTMxN, UTMyA…UTMyN, sA…sN, Res, Rho, Dev, ResFlag, Ngates. Validate the complete field count (35 + 4 × Ngates), coordinates and sign. Early members reverse northing and easting compared with later ones. No time-domain IP gate participates in the DC selection.
- Of 74,981 readings, 68,714 meet both primary criteria: all four IDs in the named line, and ResFlag = 0. In the selected files this flag is exactly equivalent to the paper's 1–1,000 Ω m inclusive apparent-resistivity window. The 28 E6-only records in NS R8 are off-line; 20 would otherwise pass. All four electrode IDs must differ. All eligible printed resistances and currents are finite and nonzero.
- Full-space point-electrode geometry follows supporting information S1, Eq. 1. With D = 1/AM − 1/AN − 1/BM + 1/BN, g = D/(4π) and signed K = 1/g. `eta` is |D| divided by the sum of the four unsigned terms. It measures homogeneous-reference cancellation, not a measured error or a guarantee about heterogeneous sensitivity. Diagnostic counts at η < 0.001 and |K| > 10,000 m do not trigger exclusions. The archive's Rho is generally closer to a profile-distance reconstruction at TZ R3/R4 and to the 3-D UTM reconstruction at TZ R8/R9. `coverage.csv` gives the 95th percentile of |g Rho / Res − 1| for both, without using either to choose rows.
- At fixed geometry, log(|R_after|/|R_before|) cancels a constant nonzero K. A signed-resistance change is not a change in material resistivity at a point. `abs_log_discrepancy` compares the log ratios of printed Rho and signed normalized Res on positive, sign-consistent endpoints. Rounding and different geometric conventions preclude exact equality.
- QC masks are nested. `on_line`: both endpoints in the intended transect. `log_abs_defined`: additionally nonzero g and nonzero finite R at both endpoints. `sign_stable`: also no endpoint sign reversal. `positive_no_window`: both printed Rho and both normalized R/g positive. `manual_window`: also the 1–1,000 Ω m bounds. These are sensitivity inputs; do not pick a mask based on a layout result.

## Verified support

| Contrast | Merged keys | Reciprocal families | Not touching E7 |
|---|---:|---:|---:|
| R1→R3, pre-intervention variability | 3,900 | 3,900 | 2,296 |
| R3→R4, first intervention | 6,220 | 6,220 | 4,335 |
| R8→R9, second intervention | 11,101 | 9,566 | 6,586 |

Both intervention contrasts share 1,109 keys (602 TZ, 507 NS), without reciprocal duplication. Of these, 943 are cross-hole AM-BN and 166 SB. The SB entries reverse raw M/N between campaigns; canonical signs remove this ordering change. Within each of the three primary pair sets, no original ABMN order changes or sign reversals survive. The weakest |D|/sum ratio on the paired-event intersection is 0.007874 and maximum |K| is about 1,900 m; the corresponding cross-hole-only values are 0.09339 and 132.41 m. Individual, nonintersected panels contain substantially larger |K| and deserve separate checks.

The 883-key overlap with the negative control includes 36 single-hole keys from DS in R1→R3 but NS in the intervention panels. Of those, 35 have different R3 readings. **847** keys retain the same line and same R3 reading in all three (443 TZ, 404 NS). Excluding all E7-bearing keys from the two-event intersection leaves 476. The positive, unwindowed intersection has 1,135 keys, versus 1,201 with only nonzero |R|. Of those 1,201, 53 have a reversal within at least one event contrast. These changes in support do not establish the direction or robustness of any downstream layout test.

