## Farum: discrimination between two documented injection layouts

At Hvedemarken, Farum, Denmark, the second zero-valent iron campaign was redesigned after the first. We used the DC resistance fields of the archived inversion inputs (Lévy et al., 2022a), not recovered images. The first contrast spans 8–30 August 2019 (R3–R4), ending one day after the first campaign. The second spans 1 December 2020–15 January 2021 (R8–R9), with an already treated baseline. Published end dates for the second campaign differ by three days (19 or 22 December; Lévy et al., 2022b, 2023), implying a post-treatment lag of 27 or 24 days. The report flags degraded R9 data and possible shorting at E7. Neither contrast isolates layout from acquisition changes, treatment history, transport or the contributions of dissolved ions and electrically connected iron.

We registered the seven and fourteen injection markers in Figs. 1d and 5 of Lévy et al. (2022b) separately to nine electrode boreholes. The similarity transforms had root-mean-square residuals of 0.101 and 0.097 m; the largest errors at omitted controls were 0.342 and 0.293 m. These are registration diagnostics, not bounds on field locations: the two depictions of first-campaign point IP4 differ by 1.192 m. We assigned equal weights within each layout and used nominal depths of 13–17 and 13.75–16.25 m (Thalund-Hansen, 2023, §2.1.4). Neither these weights nor the smoothed depth profiles are measurements of delivered dose.

After correcting dipole polarities and applying the archived 1–1,000 Ω m window at all four endpoints, 1,109 quadrupoles matched on the same survey line. Half-space polarity and numerical checks retained 1,068, including 943 cross-hole observations. We withheld each of six borehole pairs once, excluding every observation touching either borehole from training. The 125 single-hole observations could enter training only. Requiring the same line for a pre-intervention comparison (15 July–8 August 2019; R1–R3) left 836 observations, 784 cross-hole. Matching only electrode numbers would have admitted 36 additional pre-screening matches from a different line, 35 with different R3 readings. R1–R3 measures pre-treatment variability, not a zero-change standard.

### Predictive comparisons

| Campaign and loss | Background | Recorded | Other layout, same depth | Other layout and depth | Selected shift | Mean of ten shifts |
|---|---:|---:|---:|---:|---:|---:|
| First, MdAE | 15.392 | 15.536 | 15.554 | 15.382 | 15.484 | 15.467 |
| Second, MdAE | 40.510 | 40.662 | 40.774 | 40.802 | 40.653 | 40.654 |
| First, MAE | 18.330 | 18.051 | 18.106 | 18.244 | 18.305 | 18.215 |
| Second, MAE | 64.721 | 64.739 | 64.838 | 64.935 | 64.760 | 64.749 |

Each entry averages six within-pair losses with equal weight. Errors are in units of 100 ln |R_late/R_early|. MdAE is the median absolute error; MAE is the mean absolute error. Shift selection used only outer-training observations and preserved relative positions and depth. The last column averages predictions before computing losses.

At each campaign’s specified depth, the recorded layout reduced MdAE relative to the other layout by 0.018 and 0.113 units. Neither recorded template improved on the background or the selected translation by this criterion. The first campaign’s advantage over the alternative layout reversed on the three-contrast subset (−0.156), without electrode gains (−0.028), and after deleting E7 (−0.158). The second campaign retained its advantage in these comparisons (+0.192, +0.050 and +0.424). E7 deletion left only two pairs and 326 cross-hole observations. MAE favoured the recorded template over the background in the first campaign but not the second. The observed ranking therefore depends on the comparator, support and loss. It does not establish that the injection locations or reagent concentrations were recovered.

### Computational verification

A separate implementation reconstructed the quadrupoles from the TX2 members and registered the supplied marker centroids. It evaluated block averages by Gaussian quadrature and fitted the Huber objective by BFGS with centred redundant electrode columns, checking each solution against the linear equations of its final Huber region. It reproduced the 81-shift rankings for every event–pair combination, with a maximum discrepancy of less than 10⁻¹² in pooled validation MdAE. This verifies preprocessing, projection, estimation and selection conditional on the supplied sensitivity matrices, not an independent solution of the forward problem.

### Sources

- Lévy, L., Thalund-Hansen, R., Bording, T., & Fiandaca, G. (2022a). *Quantifying reagent spreading by cross borehole electrical tomography to assess performance of groundwater remediation* [Data set]. Zenodo. DOI: 10.5281/zenodo.7014792.
- Lévy, L., et al. (2022b). Quantifying reagent spreading by cross-borehole electrical tomography to assess performance of groundwater remediation. *Water Resources Research*, 58, e2022WR032218. DOI: 10.1029/2022WR032218. See Figs. 1d and 5 and Table 3.
- Lévy, L., Thalund-Hansen, R., Bording, T., Christiansen, A. V., & Bjerg, P. L. (2023). *Cross-borehole DCIP monitoring of ZVI in-situ distribution. Hvedemarken 3-5, Farum*. Region Hovedstaden. See pp. 3, 9 and 20–21.
- Thalund-Hansen, R. (2023). *Cross-borehole Geophysics – Development of a New Method for Documentation of in situ Groundwater Remediation*. PhD thesis, Technical University of Denmark. See pp. 9–12.
