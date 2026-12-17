# Tank amendment 01 | acquisition identity, 2026-12-16 UTC

**Disclosure.** This is post hoc, not a revision of the original locked comparison.
All original outcomes and the anomalously large injection-period error are already
known. A sign-failure investigation motivated a *separate* acquisition audit.
The masked sensitivity has NOT been scored at this point. Keep all original data,
code and results. Never infer grounds for exclusion from a benefit to any model.
Original protocol SHA-256:
7d7dfc23e28ac6dd8a2016b2477e6d9e9db4f9b5417c50d92877580ed2022de0

## Contradiction and frozen mask

Use only 165-row scan boundaries in the workbook sequence, source A and B from
the finalized sequence, actual channel (instrument column V), and timestamp
(column Z rounded to integral seconds). No potential, current, polarity, predicted
or measured change, fitted error, FEC or published result is an argument of this
mask. A valid within-scan simultaneous group must have one drive A/B, channels
1,2,... in sequence beginning at 1. Distinct timestamp groups may use the same
drive. A nominal scan's first channel must be 1. Quarantine a whole nominal scan
if any channel skips its expected value, a same-second group changes drive, or
a same-second group crosses a scan boundary (both nominal scans in that case).
Report all three diagnostics and the first conflicting positions separately.
No rows are shifted or spliced. Detection of an inconsistency is not a unique
reconstruction of missing, duplicated or offset records.

This structural check was run before the supplementary sensitivity: 1,194 adjacent
within-scan same-time drive conflicts in 46 scans; the exact same 46 have invalid
channel starts/progression. There are 45 cross-scan simultaneous groups. These
are nominal scans 374–419 inclusive, regardless of sign or amplitude. Scan 374
first skips a channel near the start of the (3,4) drive. The other 45 start at
channel 2. Time extent 47.7344 to 55.6186 h relative to injection. Two midpoint
assignments fall in bin 4 and 44 in bin 5. Another 587 scans change assignment
only within #35–39 relative to the first scan, splitting a drive over more than
one timestamp; retain them if both timing and drive/channel checks pass. Record
every scan's status, including passive non-baseline layout flags.

## Analyses frozen before computing corrected scores

1. **Same-key isolation.** Exclude contradictory scans in their entirety, using
   the original 148 common surface keys if still eligible. Report any lost
   original keys. Every other quantity (signed derivative, 99 pre scans, time
   origin, both straddler exclusions, all 25 bins and boundaries, per-endpoint
   80% validity among retained scans, within-bin median, held lines, candidate
   order, selection, aggregation and model variations) follows the initial record.
2. **Eligibility recomputed.** Repeat on common keys recomputed across corrected
   bins under the same pre-existing 80% rule. Do not fill or extrapolate missing
   bins. Report both analyses even when they disagree. Abort if any bin is empty,
   or any common line has fewer than five eligible keys. Report the empirical
   timing of retained scans in every bin: bin 5 is particularly truncated.
3. Re-evaluate the original two independent-channel checks, using the same mask
   on the embedded quadripoles for the +/-15 min matching. Never delete a fluid
   sample solely because it occurs in the gap. In the spatial comparison, retain
   the fixed surface bin of each EC sample even where the within-bin time support
   is poor; explicitly flag that coarsening. Never infer instantaneous agreement.
4. Require exact predictions for unmodified bins on unchanged support (tolerance
   1e-10); the same-key pass is designed to isolate only bins 4 and 5. Report
   all phases. Do not relabel this post-outcome check as prospectively primary,
   and do not select the run with the best performance.

## Reference hashes recorded before the new run (SHA-256)

- compare.py: ea41df926b65be633bccef6468c0d590efb7e250b8a9007706feb377cdeefb46
- fluid_check.py: 475489d2516560c8e5359c8b7b05f0808d0024b0510cc997aba9c05c9be9664a
- comparison/decomposition.csv: e4f18a735fc41bc8306dbb004dc987b6bc2a0010c67daa8d8ebfb113f1880c77
- comparison/sealed_predictions.npz: 1d834d33902621650abe5b085ff469f180b26910cd6578daec0f2430ab9c14eb
- fluid/embedded_channels.csv: cd782f81b24c4966dc71fe27fd2977b808235810fc8a5ba2603e4d148ad20f44
- fluid/spatial_summary.csv: 0b02e3a9878248d22df09acde689722e3a521ab699a9de42ca7cf0b738725a7e

