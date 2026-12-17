# Cape Cod: moving a training well in the model

This is a retrospective sensitivity calculation, not a new experiment.
The [design record](PLAN.md) and [digest](PLAN.sha256) were saved before
computing the perturbed scores, with the earlier field results already
known. We displace whole training wells on the original 1 m mesh using
its trilinear contact interpolation. This tests sensitivity of the fitted
discrete model, not sub-grid accuracy, the true well coordinates or the
aquifer. Rotating the plane defined by two vertical wells breaks the
original pairing without removing the geometric fact of coplanarity.

For the derivation and compact table see the [SI fragment](../reflection_theory/si.tex).
The 30 unflagged monitoring files are repeated observations, not 30
independent replications. Ratios below are medians of individual ratios.
All 33 contrasts, including the pre-salt and two flagged controls, are
reported separately in [cases.csv](cases.csv); [geometry.csv](geometry.csv)
records the union of the retained keys for each fold and offset.

* For the two current designs $X_j,Z_j$ (training and test), use the
  numerical optimum of the first member as the common trial vector $b$.
  Set $h_j=\widehat\beta_j-b$. D is half the mean absolute separation
  of the two refitted test vectors; D0 uses $(Z_1-Z_0)b$ instead.
  The column **actual** is the mean absolute magnitude of
  $Z_1h_1-Z_0h_0$, not $2|D-D_0|$. **ridge** and **refined** are sums
  of the two individual bounds at zero and eight curvature refinements.
  **ratio** denotes refined/(2 D0) as a fraction. **sig_rel** denotes
  the training-column difference norm divided by the first local norm.
* At +10 cm the median relative half-width fell from 66.15% to 3.96%
  for fold 1 and from 16.33% to 5.61% for fold 6. A positive lower
  bound survived in all 180 nonzero-offset comparisons for unflagged
  monitoring files versus 174 from the penalty alone. The 18 other
  nonzero-offset controls also had positive refined lower bounds. This
  certifies a separation of forecasts, not correct identification of a
  location. The largest relative half-width in fold 6 was 55.73%; the
  largest refined/actual value in fold 1 was 29.26. Ratios to the actual
  correction can be large when that correction is small.
* Across the 264 cases (528 fits), the largest discrepancy from archived
  zero-offset forecasts was $1.13\times10^{-12}$ or less. No new screen
  failure or sign flip arose on fixed training keys. The same test
  columns were recovered within $6.31\times10^{-14}$. Maximum relative
  gradient was below $1.7\times10^{-15}$. The summed estimated MAE
  effect of solver residuals was below $5.7\times10^{-14}$. No numerical
  bound was exceeded even before adding the audit tolerance. These are
  floating-point checks, not directed-rounding interval arithmetic.
* The JVP and an edge-based Gram contraction independently compute the
  four directional derivatives. The primary bound uses Cholesky factors;
  the cross-check uses direct metric solves and a symmetric generalised
  eigenproblem for all 4,752 evaluated MAE bounds. **max_cross_error**
  scales each discrepancy by the larger of one and the independent bound.
  The independent implementation uses the same inputs and mathematics;
  it is not an independent field validation.

## Inputs and commands

Use the original Cape Cod archive published by K. Singha (2019),
HydroShare DOI 10.4211/hs.d2481d34e4414494a24a0be0f14bd3a1, CC BY-NC
4.0, associated with Singha & Gorelick (2005), DOI 10.1029/2004WR003460.
Retrieve and prepare the derived files via ../../external_na. The primary
operator and 66 saved fold-1/fold-6 predictions must already be present
under ../../cape/operators and ../../cape/runs/fixed_primary_1.25_nested.
The manuscript audit also reads the corresponding orbit summaries.

From this folder, run with Python, NumPy and SciPy:

~~~text
python -B -X utf8 run.py
python -B -X utf8 verify.py
python -B -X utf8 ../reflection_theory/audit.py
~~~

The first command computes four directional derivatives per geometry
in memory rather than rebuilding 289-column operators or repeating the
117-location search. It checks [input hashes](checks.json) before and
after. The second verifies those hashes and independently recomputes
the [summary](summary.csv) and interval checks from stored results.
The third checks the SI numbers, orbit counts and bibliography. Optional
argument --tex compiles both fragments in a temporary wrapper; it
requires cached Tectonic packages, Times New Roman and PyMuPDF. Add
--save-proof to render the page with the table.
