# Figure 8: fixed pairs and updating at Cape Cod

The two ranking files and the update table are exact copies of the corresponding summaries under reference/ in WH_HJ_Focus.zip. They contain aggregate results, not field profiles. Regenerate them first with that package if checking the calculation itself. The source data for this analysis are those of Singha (2019), HydroShare, DOI 10.4211/hs.d2481d34e4414494a24a0be0f14bd3a1, CC BY-NC 4.0. No endorsement is implied. Review third-party rights before redistribution.

From a fresh extraction, run with Python and Matplotlib (tested with Python 3.13.12 and Matplotlib 3.10.9):

    python -B draw.py redrawn.pdf

The destination must not exist. Panel a ranks 78 pairs by mean shortfall and panel b ranks them anew by the mean fraction of each target's maximum missed. Row order within a tie is only for plotting. The identity of the highlighted single port (12.77 m) does not change between panels. The fixed upper pair at 10.85 and 12.77 m matches Z's score on each date. Its ranks are checked against the rank files. Panel c uses 15 targets throughout, including zero differences on decisions made through each cutoff. The ZK symbols coincide with Z at zero from 19 July. No optimal stopping date is claimed. The bundled PDF is the delivered figure. Other font or library versions may change its bytes.
