# Scope of the four-probe check (16 December 2026 UTC)

This is a numerical audit of an existing baseline, not a new prediction rule.
The parent decision record, implementation and aggregate scores have already
been inspected. Keep primary / uniform / four probes only. Retain 33 Cape
contrasts × four directions, displaying the two flagged contrasts but omitting
them from the same phase summaries as in the original analysis. No model,
orientation, threshold, split, budget or survey choice is open for tuning.

Recover the frozen training-only templates, confirm original split hashes, and
form probe losses |y-P| minus |y-I|. Count all distinct four-element subsets.
Use I for mean loss difference above 1e-10, P below -1e-10 and the prediction
midpoint otherwise. Retain the existing 1,024 PCG64 draws per direction and
probe count; report Monte Carlo minus exact probabilities and expected final
MAE. Aggregate as before (equal survey/direction weights within date, then
equal dates). The subsets are not independent acquisition trials.

CPU reference: compare exact dyadic sums by pair inclusion-exclusion over
distinct indices. GPU check: explicitly enumerate increasing quadruples in
small FP64 tiles, including midpoint decisions. Check arithmetic proximity to
both boundaries, total counts, synthetic cases, reproducibility of draws and
final MAEs. CPU must run without PyOpenCL or a GPU. Write only in this folder.

