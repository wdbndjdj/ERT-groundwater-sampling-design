# Maryland: how much of the far-test gain depends on near-well training coverage?

**Scope.** This is an internal, retrospective stress test of one field experiment. It holds the far-test targets exactly fixed while changing the training rows. It does not identify a causal effect of well proximity, recompute a survey without those electrodes, or establish physical localisation. See [DESIGN.md](DESIGN.md) for the decisions made before scoring the new deletion masks. Earlier field results were known.

## Findings

For each model take the equal-weight mean of the five within-fold median absolute errors (MdAE). Define signed gain G = risk(B) − risk(K), in units of 100 ln|R| change. B contains uniform and shallow terms, K adds the fixed screen signature; **both** contain the same order and electrode nuisance family. A positive gain favours K. Each test key has all four electrodes **>2 m** from the surveyed well centre. Full training (T) still undergoes the strict electrode purge. Near removal (N) also excludes every training key touching an electrode at ≤2 m. A control retains exactly the number of keys in N. E additionally matches its number of represented electrodes. “Scaled” multiplies all sum-loss penalties by retained/full training size in that fold; it does not scale the Huber threshold.

| Population, epoch | T | N fixed | N scaled | Uniform scaled | Stratified scaled | E scaled | E − N scaled |
|---|---:|---:|---:|---:|---:|---:|---:|
| Common t03 | .25804 | .01651 | .02860 | .23507 | .23330 | .21477 | .18618 |
| Common t04 | .20808 | .01415 | .03314 | .19925 | .19961 | .17365 | .14050 |
| Common t05 | .00048 | −.00323 | −.00181 | .00159 | .00213 | .00214 | .00395 |
| Common t09 | −.04314 | .03339 | .04713 | .03604 | −.00201 | .04045 | −.00668 |
| Common t10 | −.02501 | .00552 | −.00007 | −.01006 | −.00098 | −.01006 | −.00999 |
| Common t11 | .00178 | .02320 | −.00115 | .00180 | −.00760 | −.01755 | −.01640 |
| Common t12 | −.02372 | −.00643 | −.01441 | −.01372 | −.01701 | −.01721 | −.00279 |
| Endpoint t03 | .24317 | −.00364 | .00388 | .22320 | .20971 | .21268 | .20881 |
| Endpoint t09 | .00592 | .00297 | .02669 | .03324 | −.01310 | .03262 | .00593 |

Control columns give means over 512 draws; contrasts use unrounded values. The common population comprises 1,810 eligible keys in every window (591 far). The t03 and t09 endpoint populations contain 1,932/1,947 eligible keys (638/649 far). They overlap the common panel and are not replications.

**Early-window gain is coverage-dependent.** At common t03/t04 the full gains of 44.57%/50.00% fall to 3.68%/5.54% after near removal with fixed penalties and to 5.86%/12.11% with scaled penalties. On the signed scaled path, the generic row-reduction terms are .02297/.00883, and the extra effects of keeping penalties numerically fixed are .01208/.01899. The remaining structured-control contrasts (.18618/.14050) are the largest terms and are also positive on the fixed path (.16177/.13027). The latter two paths allocate the loss differently; the terms are not causal fractions.

At common t03/t04 and endpoint t03 the targeted MdAE gain was below all 512 gains for each of the three controls under both penalty rules. For example, the central 95% of E gains under scaled penalties spanned .10246–.31667 and .11256–.24917 at common t03/t04. These are **conditional mask distributions**, not confidence intervals or p-values. Omitting any single fold leaves scaled E − N in .14761–.22498 and .11463–.16760. MAE gives the same direction. **The tail is less stable:** at common t04 the p90 residual contrast (.04506) is smaller than the penalty term (.07352), with omit-one-fold contrasts from −.00198 to .09662.

**Loss of incremental gain is not the same as failure of K.** Under fixed penalties, common t03 B improves from .57901 to .44812 and K worsens from .32097 to .43160. At t04, B improves from .41618 to .25517 while K worsens only from .20809 to .24102. Relative to E under scaled penalties at t04, near removal actually improves K by .01547, but improves B by .15597. This is a contrast of predictive advantages, not a demonstration that near-electrode observations always improve prediction.

**No universal time effect.** Common t09 changes sign under near removal, whereas endpoint t09 has little initial MdAE gain. In the scaled t09 E distributions, 55.08% (common) and 47.46% (endpoint) lie at or below the corresponding N gain. Common t09 MAE and p90 do show positive E − N (.04431 and .20933); the MdAE finding is not interchangeable with a statement about tails. For common t03 minus t04, the scaled E gain difference averages .04113 with a central mask range of −.04748 to .12124. The masks are paired over time; these results do not order the two early epochs reliably.

## What matching does and does not control

* Twenty-one of 96 electrodes are within the threshold. Common folds test 87, 178, 59, 73, 194 far keys. Before/after training counts are 1058/389, 1085/335, 859/280, 749/340 and 640/221. Active counts are 77/62, 78/59, 71/54, 70/57 and 57/43. Near removal leaves one additional, non-targeted ID inactive in folds 2, 3 and 5. E matches the **final** active count. The parent fold purge uses all original fold electrodes before QC or distance restrictions.
* Each of 15 population-fold cells supplied the required 2,048 distinct whole-electrode candidates without fallback. The closest 512 by pre-specified ten-feature RMS were retained and shuffled by fold. All five independently generated folds contribute to each draw. No draw represents one common set of globally removed electrodes.
* On the common panel E retains, on average, 11.23 near IDs and 187.69 near keys per fold-draw (minimum 85 near keys). E retains an average 32.87% of T's raw squared screen-column norm, versus 7.48% for N (fold range 0.49%–16.71%). This is a descriptive, **unprojected** sensitivity measure, not conditional information or the matching criterion.
* Geometry is not balanced exactly. The mean RMS of ten standardised differences from N is .232 for E (maximum absolute single-feature imbalance .678). Mean differences in log(1 + dipole midpoint separation) and log span are +.354 and +.352 training SD. Stratified rows reduce mean RMS to .069 but do not match active IDs. Thus size and numerical regularisation alone do not reproduce the early pattern, yet contiguous coverage loss, aperture, leverage, model misspecification and local error structure cannot be separated by these controls.

## Reproduction and files

Run from this directory, in the supplied Python environment (NumPy 2.4.6; see [fit manifest](fits/manifest.json) for the full numeric stack). The default source is `../../ert_stage2`. The source and old predictions are read-only. The shortest exact check is:

~~~text
python -B replay.py --out my_replay.json
~~~

This recomputes the stages in a fresh temporary child directory, checks every archived numeric file byte-for-byte and every text file after LF normalisation, and writes the requested replay record. Output writers refuse to overwrite existing files. A separate retained reconstruction can use:

~~~text
python -B freeze.py --out second/frozen
python -B run.py --frozen second/frozen --out second/fits --workers 2
python -B summarise.py --fits second/fits --out second/results
python -B verify.py --frozen second/frozen --fits second/fits --results second/results --out second/check.json
~~~

If relocated, pass `--source` to freeze, run, verify and replay. Verification and replay can also take `--baselines` (the intersection/endpoint B and K predictions) and `--nuisance` (the earlier endpoint predictions). The original hashes and numerical environment are intentionally strict: different input bytes, dependency versions or numeric builds can break exact replay. A manifest hash documents a reproducible design, not a trusted external timestamp.

* [Frozen manifest](frozen/manifest.json) binds [coverage counts](frozen/coverage.csv), [balance statistics](frozen/balance.csv), geometry, packed masks and 12 source hashes. The manifest SHA-256 is `9d4d27d0028d63e123e5e10b9c985f27f92797323ea9681a6e491d08132f74ae`. Unpack a mask array `d` as `np.unpackbits(d["keep"], axis=1, count=len(d["tr"])).astype(bool)`. The selected training rows are `d["tr"][mask]`. Indices 0, 1, 2:514, 514:1026 and 1026:1538 index T, N, uniform, stratified and E. Rows and electrode IDs in arrays are zero-based.
* [Fit manifest](fits/manifest.json): 276,750 fitted models. Full training is solved once per model/window/fold and shared across the two identical penalty settings. Archives contain all fold scores, centres, gradients, iteration counts, tail counts and all coefficients necessary for **every** held-out prediction. `risk` axes: epoch, mask, penalty (fixed, scaled), model (B, K), metric (MdAE, MAE, p90). `coef` replaces the metric axis with the eight prediction terms (three physical, five centred acquisition-order columns). Unseen test electrode effects are identically zero. Use `run.predict` and `fits/labels.npz` for denser audits.
* [Risks](results/risks.csv) reports mean B and K risks, mean gain, ratio of mean gain to mean B risk, gain quantiles, and the empirical fraction at or below N. [Path](results/path.csv) gives signed terms and normalises each by the same full B risk for that row. [Penalty](results/penalty.csv) reports paired shifts. [By fold](results/by_fold.csv), [omitted-fold risks](results/omit_fold.csv), [omitted-fold paths](results/omit_path.csv), and [paired chronology](results/chronology.csv) include every window and metric. No control or negative result was discarded on performance.
* [Validation](validation.json) recounts all 23,070 masks, rebuilds all fold risks, compares full predictions on 5,424 far-test observations with the earlier B/K fits and 1,287 with the earlier endpoint audit, and checks 1,440 refits with held-out labels erased and the electrode basis reversed. Maximum discrepancies were below 2 × 10⁻¹⁴ for all three prediction/score comparisons, and all fitted relative gradient norms were <10⁻⁸. [Replay](replay.json) lists the independent rerun hashes.
