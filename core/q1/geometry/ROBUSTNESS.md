# Electrode-cluster sensitivity of paired field forecast errors

## Short methods and results for the manuscript

**Methods.** We assessed a failure mode of electrode-purged evaluation: an electrode shared by all test folds can influence many scores while contributing no training responses. Electrode 5 was the only such electrode. On the seven-window intersection it occurred in 456 of 1,810 pairs (161/417, 170/428, 25/227, 25/287 and 75/451). We compared the baseline (B), surveyed-screen model (K) and training-selected translated model (F) after deleting these pairs from scoring, adding one common offset to their responses, or replacing their responses individually. The quality-control mask, fold identities and features were fixed. No response involving electrode 5 entered any inner or outer fit. Consequently, these interventions require no refitting under the stated protocol. The common offset represents a change in log gain between endpoints, not a static gain, which cancels. We computed all possible rank-changing offsets rather than inspecting a grid. For arbitrary replacements we used the exact paired MAE extrema and order-statistic bounds with explicit witnesses for MdAE. Comparisons are conditional on this survey, not significance tests.

**Results.** On common support in t03, both K and F beat B in mean fold MdAE at every common offset (minimum B−K and B−F margins 0.24033 and 0.23826). The smaller F−K advantage, 0.06318, fell to 0.01605 when electrode 5 was removed and reached zero at an offset of +0.62560 in 100-log units, a +0.628% change in the corresponding resistance ratio. In contrast, the minimum F−K MAE margin was 0.02703. The t03 F−K MdAE advantage also persisted for all common offsets on the larger endpoint-only support (minimum 0.02581). Thus support selection affected the robustness of the incremental value of prior location knowledge. In t04 both models beat B even under arbitrary replacements on electrode 5 (MdAE lower bounds 0.04892 and 0.00891). In t09 the known site outperformed the searched model and B outperformed the searched model for every common offset, yet B−K reached zero at −2.24240. These are conditional stress tests, not measurements of electrode malfunction.

## Definitions and limits

The endpoint label is

$$
y_i = 100\log\!\left(\frac{\sqrt{|R_{+,1}R_{+,2}|}}
                              {\sqrt{|R_{-,1}R_{-,2}|}}\right).
$$

The logarithm is natural; the sign and current/voltage eligibility checks precede this calculation. Let $D$ denote the affected rows in a fold. For a fixed prediction vector $f$ (right model) and rival $g$ (left model), define the advantage

$$
A_T=T(|y-g|)-T(|y-f|),\qquad
\bar A_T=\frac15\sum_{k=1}^5 A_{T,k},
$$

where $T$ is mean or sample median and a positive value favors the right model. Equal weights apply to folds, not to all pooled keys. For example, F−K means the loss of F minus the loss of K, not their prediction difference. Neither overlapping folds nor repeated windows are independent replicates.

* **Deletion:** exclude $D$ from the score in every fold. Do not redraw folds, remove electrode 5 from the original template, or recalculate eligibility.
* **Common offset:** $y_i(h)=y_i+h\,1\{i\in D\}$ for the same real $h$ across all five folds of a window. This corresponds to multiplying the ratio of endpoint geometric means by $\exp(h/100)$. If each occurrence receives the same multiplicative factor at both endpoints it cancels. If only one of the two reciprocal measurements changes, the corresponding raw factor must instead be $\exp(2h/100)$. Roles, signal levels, contact effects and current regulation can violate the common-offset model. The ranges $[-1,1]$, $[-2,2]$ and $[-5,5]$ are illustrative envelopes in 100-log units, not estimated uncertainty intervals.
* **Arbitrary replacements:** each affected label can vary freely. The *same* perturbed label must score both models. Different pairwise comparisons may use different adversarial labels. These estimates do not model a particular electrical fault or show that a single physical event can produce all reported reversals.
* **Scope:** all claims condition on eligibility, geometry, acquisition order, fold membership and the declared model-fitting rules. A fault changing raw signs, currents, validation masks or the split is outside the claim. A globally shared training response on another electrode would generally require a new fit. No control proves an instrument error, uniquely identifies a source, or converts the seven windows into seven independent trials.

Tso et al. (2017), [doi:10.1016/j.jappgeo.2017.09.009](https://doi.org/10.1016/j.jappgeo.2017.09.009), established that ERT errors can depend on the combination of electrodes and developed an electrode-grouped error model. Here the question is different: how much can a *paired held-out loss comparison* change under specified deterministic perturbations? We do not estimate their covariance model.

## A. Exact common-offset envelope

For model $f$, the affected absolute errors are $|h-c_i|$ with $c_i=f_i-y_i$. Unaffected errors $d_j=|y_j-f_j|$ are constants. The only locations where an error changes slope or two unequal affine segments can exchange order are

$$
c_i,\qquad (c_i+c_{i'})/2,\qquad c_i-d_j,\qquad c_i+d_j .
$$

Between consecutive knots the mean and both central order statistics are affine; so are the median and the mean-fold contrast after taking the union of knots across folds and models. With fewer than half the rows affected in each fold, both central order statistics are constant outside the extrema. The MAE tails have identical slopes for both models and cancel in the difference. Hence the full real-line extrema occur at these knots. The implementation drops a crossing only if the ranks tied there cannot include a central order statistic, widening the tie tolerance for roundoff. For bounded envelopes the endpoints are included. Linear interpolation yields the crossing nearest zero **leading to an opposite ordering**; a touch without a reversal does not count. The reported boundary is the infimum of offsets needed for strict reversal. No offset sweep is needed for the extrema; the sampled curves file is for plotting.

## B. Arbitrary unilateral label replacement

For $i\in D$ let $\delta_i=|f_i-g_i|$. The reverse triangle inequality bounds the paired absolute-error difference between $-\delta_i$ and $+\delta_i$. Both limits are attained at $y_i'=g_i$ and $y_i'=f_i$, respectively. Thus

$$
\min A_{\mathrm{mean}}=\frac{1}{n}\left[
 \sum_{i\notin D} (|y_i-g_i|-|y_i-f_i|)-\sum_{i\in D}\delta_i\right].
$$

The maximum replaces the minus sign before the second sum by a plus. Arbitrary response errors therefore cannot produce an unbounded change in paired MAE at fixed forecasts even though the two MAEs themselves can be unbounded.

**Order-statistic result.** Write $m=|D|$, and take a one-based protected rank $m<k\le n-m$. Let $A_1\le\cdots\le A_{n-m}$ and $B_1\le\cdots\le B_{n-m}$ be the sorted clean rival and source absolute errors. Sort the affected gaps as $\delta_1\ge\cdots\ge\delta_m$. For $r=0,\ldots,m$ put $x_r=A_{k-r}$. Let $Q_k$ return the $k$th smallest element of a multiset. Then

$$
\min_{y'_D}\{Q_k(|y'-g|)-Q_k(|y'-f|)\}
=\min_{0\le r\le m}\left[x_r-Q_k\left(\{B_j\}_{j=1}^{n-m}
       \uplus \{x_r+\delta_i\}_{i=1}^{r}\right)\right].
$$

**Proof.** For arbitrary perturbed labels let $t=Q_k(|y'-g|)$ and $r=\max(0,k-\#\{j:A_j\le t\})$. At least $r$ affected rival errors are at most $t$, and $x_r\le t$. Subtract $t$ from the source errors. The selected $r$ affected quantities are bounded above by their respective $\delta_i$; their sorted values are therefore dominated by the largest $r$ gaps. All other affected quantities may be bounded above by infinity. Replacing each clean $B_j-t$ by $B_j-x_r$ only increases it. The resulting $k$th order statistic bounds the original source order statistic minus $t$ from above. For sharpness assign rival error $x_r$ to the $r$ largest-gap rows and a value larger than every clean error to the others, using

$$
y'_i=g_i+s_i a_i,\quad a_i\in\{x_r,\text{large}\},\quad
s_i=\begin{cases}1,&g_i\ge f_i,\\-1,&g_i<f_i.\end{cases}
$$

Then the source error is $a_i+\delta_i$ and the rival order statistic equals $x_r$. A finite large value suffices because at least $k$ clean observations remain. This attains each candidate in the expression. Swapping $f,g$ and changing the sign gives the upper extremum. Ties need no uniqueness convention.

**Even sample sizes.** For odd $n$, use $k=(n+1)/2$. For even $n$, averaging the two central minima gives a valid lower bound on the minimum MdAE contrast; it is not generally sharp because different replacements may minimize the two ranks. Evaluate the two rank optimizers and $y'_D=g_D$ on the actual median to obtain an attainable upper bound on that minimum. Swap the models for the opposite direction. We report both the outer bounds and these witnesses. Within a window each pair belongs to exactly one held-out fold, so arbitrary replacement witnesses from different folds can be realized simultaneously. A *common shift* cannot be minimized separately by fold.

## C. Common-support results

The table gives signed MdAE margins. Brackets are the **full range over one shared offset**, not confidence intervals. A dash means no strict reversal for any common offset. The last column is the lower bound on the arbitrary-replacement minimum and upper bound on the arbitrary-replacement maximum, not necessarily an attainable interval. Full precision, witnesses and MAE results are in [bounds.csv](challenge/bounds.csv).

| Window | Loss contrast | Observed | Delete 5 | Common-offset range | Nearest zero | Arbitrary outer bounds |
|---|---|---:|---:|---:|---:|---:|
| t03 | B−K | +0.36454 | +0.35376 | [+0.24033, +0.45943] | — | [-0.10375, +0.68205] |
| t03 | F−K | +0.06318 | +0.01605 | [-0.02940, +0.07009] | +0.62560 | [-0.31724, +0.33996] |
| t03 | B−F | +0.30136 | +0.33772 | [+0.23826, +0.45890] | — | [-0.17050, +0.71330] |
| t04 | B−K | +0.30691 | +0.28926 | [+0.20243, +0.35745] | — | [+0.04892, +0.45654] |
| t04 | F−K | +0.04113 | +0.04050 | [+0.02423, +0.04713] | — | [-0.07501, +0.13100] |
| t04 | B−F | +0.26578 | +0.24876 | [+0.16534, +0.31606] | — | [+0.00891, +0.42820] |
| t05 | B−K | +0.00228 | +0.00356 | [+0.00105, +0.01105] | — | [-0.03409, +0.04161] |
| t05 | F−K | +0.00120 | -0.00271 | [-0.00458, +0.00646] | +0.02517 | [-0.04532, +0.04652] |
| t05 | B−F | +0.00108 | +0.00627 | [-0.00113, +0.01038] | -0.00791 | [-0.03869, +0.04359] |
| t09 | B−K | +0.16320 | +0.04825 | [-0.08533, +0.18784] | -2.24240 | [-0.72309, +0.79764] |
| t09 | F−K | +0.29491 | +0.22825 | [+0.07538, +0.31784] | — | [-0.68599, +0.92462] |
| t09 | B−F | -0.13171 | -0.17999 | [-0.22065, -0.03791] | — | [-0.58058, +0.47255] |
| t10 | B−K | -0.00167 | +0.00210 | [-0.07927, +0.07128] | +0.03021 | [-0.37053, +0.35977] |
| t10 | F−K | -0.17484 | -0.11972 | [-0.19195, +0.00781] | -4.25104 | [-0.68967, +0.49979] |
| t10 | B−F | +0.17316 | +0.12181 | [-0.06644, +0.24335] | -3.28113 | [-0.48370, +0.71072] |
| t11 | B−K | -0.08785 | -0.08259 | [-0.12260, -0.01678] | — | [-0.27921, +0.18197] |
| t11 | F−K | -0.13435 | -0.15923 | [-0.32396, +0.01393] | -1.69683 | [-0.76887, +0.61048] |
| t11 | B−F | +0.04650 | +0.07664 | [-0.06215, +0.22853] | -0.30974 | [-0.62878, +0.68134] |
| t12 | B−K | -0.01627 | -0.00710 | [-0.02445, +0.02510] | -0.68175 | [-0.12689, +0.12597] |
| t12 | F−K | -0.02962 | -0.02524 | [-0.03797, +0.00851] | -1.23058 | [-0.12347, +0.10990] |
| t12 | B−F | +0.01335 | +0.01813 | [-0.00168, +0.02569] | +1.64428 | [-0.05852, +0.06845] |

Among these 21 descriptive contrasts, 6, 9 and 12 admit a strict MdAE reversal within ±1, ±2 and ±5, respectively. The corresponding MAE counts are 2, 3 and 6. The smallest MdAE boundary across all windows was −0.00791 (B−F in t05), but the unshifted margin was already only +0.00108. An unrestricted electrode-5 replacement admits an explicit reversal in 19 of the 21 MdAE contrasts and 15 of 21 MAE contrasts. The remaining contrasts are protected by their respective bounds. Counting comparisons is not counting independent replications.

## D. Files and verification

* [challenge_bounds.py](challenge_bounds.py) reads the full nested-challenge table, fold archives, choices and mean reference scores. It rechecks the test keys, zero training overlap with the affected ID, the training-only argmin and all published B/K/F scores. [checks.json](challenge/checks.json) records the exact reference-table hashes and numerical residuals.
* [inner_access.csv](challenge/inner_access.csv) records a separate reconstruction of the purges before quality screening. All 720 index-hash comparisons matched across 45 outer and 180 inner splits. Masking every electrode-5 response left all outer training, inner fitting and inner validation labels unchanged. Adding K to the translated search changed the selection in two of the 45 outer cases; the other 43 retained F.
* [exposure.csv](challenge/exposure.csv), [means.csv](challenge/means.csv) and [bounds.csv](challenge/bounds.csv) cover both original endpoint windows and all seven common-support windows. [knots.npz](challenge/knots.npz) stores the exact piecewise-linear graph as rows (offset, MdAE contrast, MAE contrast); names are population_epoch_contrast. [curves.csv](challenge/curves.csv) contains only display samples. [witnesses.csv](challenge/witnesses.csv) stores one row per affected pair and extreme, with separate feasible labels for MdAE and MAE. Never combine the labels optimized for different contrasts or statistics.
* [order_bound.py](order_bound.py) checks 414 individual rank minima against exhaustive subset enumeration on small tied examples. [shared_shift.py](shared_shift.py) verifies interpolation at 50,189 random and midpoint inputs (including ties). Direct recomputation at all reported nearest-zero boundaries gave a maximum residual below 9 × 10⁻¹⁶; model scores reproduced the nested reference exactly at stored precision.
