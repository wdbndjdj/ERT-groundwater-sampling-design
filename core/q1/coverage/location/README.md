# Fixed far validation: local prediction versus specifying a location

[Decision record](PLAN.md) · [geometry and split counts](inputs/support.csv) · [outer risks](results/risks.csv) · [signed coverage contrasts](results/contrasts.csv) · [choices](results/choices.csv) · [independent audit](validation.json) · [LaTeX insert](../si/location.tex)

## Question and result

Does losing near-well training keys remove the ability to benefit from a **searched local component**, or the **additional advantage of specifying the centre**? This retrospective extension of the original [coverage experiment](../README.md) fixes both the far-test targets and the inner far-validation targets when it changes training coverage. The earlier all-key location-selection results cannot substitute for the full-training side of this comparison: their inner validation also used near keys.

B is uniform plus shallow. K includes the known screen. F adds one translated copy selected by inner cross-validation. All three share the same signed response model and order/electrode terms. R denotes the unweighted mean of within-fold median absolute errors; all gains below are in units of change in 100 ln|R|. Use L = R_B − R_F, P = R_F − R_K and G = R_B − R_K. A positive P favours committing to the documented site rather than selecting among translations. In each window, Δ denotes full training (T) minus near removal (N), with the same far tests. Thus ΔG = ΔL + ΔP exactly.

| Population | ΔG fixed | ΔL fixed | ΔP fixed | ΔG scaled | ΔL scaled | ΔP scaled |
|---|---:|---:|---:|---:|---:|---:|
| Common t03 | .24153 | .16770 | .07383 | .22945 | .14310 | .08635 |
| Common t04 | .19394 | .18173 | .01220 | .17494 | .21418 | −.03924 |
| Common t05 | .00371 | .01170 | −.00799 | .00229 | .01187 | −.00958 |
| Common t09 | −.07654 | −.01690 | −.05963 | −.09027 | .17712 | −.26738 |
| Common t10 | −.03053 | .08270 | −.11323 | −.02493 | .08217 | −.10710 |
| Common t11 | −.02142 | .04573 | −.06715 | .00293 | −.00405 | .00698 |
| Common t12 | −.01729 | −.02342 | .00613 | −.00931 | .00820 | −.01750 |
| Endpoint t03 | .24681 | .20995 | .03686 | .23929 | .22113 | .01816 |
| Endpoint t09 | .00296 | −.32378 | .32673 | −.02077 | −.34330 | .32253 |

Contrasts are computed before rounding. Report a percentage-point decomposition only by dividing every term by the **same** R_B(T) and multiplying by 100. For example, under fixed penalties at common t03, ΔL and ΔP are 28.96 and 12.75 points. These are not fractions of total loss, which may be small or negative.

* **Early windows.** At common t03/t04 and endpoint t03, ΔL is the larger term under both penalty policies. The result describes the net benefit over B. For example, with fixed penalties at common t04, N improves B by .16101 and worsens F by .02072, jointly creating ΔL of .18173. It is not correct to attribute the entire loss to F deteriorating. Under scaled penalties at common t04, P actually increases on removal: F has higher median error than B in N. Mean absolute error also gives the larger term to ΔL at these early windows. The 90th percentile differs: at common t03 with fixed penalties, ΔL is .04301 and ΔP is .34459.
* **No universal or unique attribution.** In common t03 and t04 every leave-one-fold-out ΔL is positive (fixed: .11900–.23168 and .15252–.21536; scaled: .09745–.20715 and .16747–.26108). At endpoint t09 the small net change conceals large opposing terms and unstable fold dependence. A positive P can reflect selection error, changes in leverage, limited resolution or misspecification. F is defined by a fixed search and cannot represent every local field. Even the far mask uses the surveyed well; this is not blind localisation. The original matched deletion controls are B/K contrasts and do not independently remove sample-size confounding for ΔL or ΔP.
* **Equal-budget replacement.** F+ replaces, rather than augments, the closest same-depth grid centre, zero-based slot 546 = (10,11,1.75) m, with the documented centre. F and F+ share 727 candidates and each selects one of 728. Only 3 of the 135 paired selections changed: common t03 fold 3 changed from slot 546 to 549 = (10,12,1.075) m; common t04 folds 1 and 2 changed from 546 to K. All were T; none was N. R_F − R_F+ was .01159 and −.00022 for those T windows and zero for all other cases. The small net difference is not evidence of zero location value: offering a centre as an option is not committing to it. In particular the one t03 change followed removal of the original winner, **not** selection of K.
* **Geometry.** For the H-normalised, base-residualised local signature z, the profiled quadratic curvature q = z'Cz and fraction q/(q + τ) use unit data weights and condition-specific precisions as defined in the decision record. On the common outer training sets this fraction spans .609–.792 for T, .021–.376 for N fixed and .037–.575 for N scaled. The absolute C-cosine between the surveyed and replaced signatures exceeds .98 throughout. These are design sensitivities, not fitted Huber weights, recovered locations or detection probabilities.

## Reproduce

The four stages use only read-only project inputs. From this directory with the supplied numeric environment:

~~~text
python -B seal_inputs.py --out rerun/inputs
python -B fit_search.py --inputs rerun/inputs --out rerun/fits --workers 2
python -B score.py --inputs rerun/inputs --fits rerun/fits --out rerun/results
python -B audit_search.py --inputs rerun/inputs --fits rerun/fits --results rerun/results --out rerun/validation.json
~~~

Each output path must be new. Use `--source` when the study is not in `../../../ert_stage2` (seal, fit, audit), `--parent` to point to the original coverage `frozen` directory and `--prior` for its `fits` directory (score only). The audit uses the independent IRLS and direct raw-resistance routines in `../si/audit.py`. Both parent and new geometry hashes are pinned. A different numerical build may alter bytes; do not skip a failed seal check. Two fitting workers and one driver run with one BLAS thread each. No repeated search over the 512 matched deletions is part of this design.

## Audit trail

* The [input manifest](inputs/manifest.json) seals geometry and the decision record before the new searches. Its SHA-256 is `fb39cb31cade2e5f68e80845377279f2f682e345e3df43699a4a01ec41bbbbd8`. The new masks use the parent strict purges before QC and proximity rules at both levels. The common inner validation counts range from 44 to 161; each far-only outer training key is validated once. N scaling always uses the actual inner or outer sample ratio, not a global value.
* [Fits](fits/manifest.json) archive 394,200 inner solves (45 × 3 × 4 × 730) and 406 distinct outer solves. Repeated predictions are reused when the selected physical columns coincide. The highest relative gradient was below 10⁻⁸. In each fold file the first axis indexes T, N fixed, N scaled. `loss` contains four validation groups and 730 columns: 0–727 translations, 728 K, 729 B. Only the 728 translations enter the F search; F+ makes exactly one substitution. `selected` and `predictions` use B, K, F, F+ order; index 728 in a selection denotes the actual K, never original grid slot 546. `details` contains the first two slot indices, the two losses and the count within 10⁻¹⁰ of the minimum per library. The first index refers to the **slot** before translating a winning F+ substitute to K.
* [Score checks](results/manifest.json) compare 32,544 B/K predictions, with maximum difference 7.11 × 10⁻¹⁵ against the earlier coverage results. [Fold risks](results/by_fold.csv), [fold contrasts](results/by_fold_contrasts.csv), [omit-one-fold contrasts](results/omit_fold.csv) and [switch counts](results/switches.csv) retain all windows, not just early successes.
* [Independent audit](validation.json) recreates geometric splits using explicit electrode sets, constructs the Gaussian dictionary as a product of one-dimensional factors, checks 270 selections against all saved inner losses and recomputes the profiled forms using the residual-plus-penalty identity. The smallest winner-to-runner-up gap was 1.08 × 10⁻⁴. IRLS with centred redundant electrode columns, a different solver and basis from the production Newton/Helmert implementation, uses responses recomputed from raw resistance ratios. It checks 3,232 inner witness fits (not every candidate) and all 540 outer model entries including duplicates. Maximum differences were 5.43 × 10⁻¹¹ in inner median error and 1.48 × 10⁻¹⁰ in outer predictions.
