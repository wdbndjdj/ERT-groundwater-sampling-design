# Maryland clocks and independent observations of wetting

The two SI fragments, in order, are `chronology.tex` and `timeline.tex`. They
use no external packages or bibliographic keys. The short table can instead be
used in the main text. In that case cite Thompson et al. (2025), *Journal of
Hydrology* 646, 132313, doi:10.1016/j.jhydrol.2024.132313, and Thompson (2025),
Rutgers dissertation ch. 3, doi:10.7282/t3-6s06-9467. They report the same
experiment. USDA Ag Data Commons v1, doi:10.15482/USDA.ADC/28849928.v1, CC0,
provides the survey files, hydrological observations and field notes.

**Short text for the main paper.** The contrasts labelled t03–t05 all preceded
sprinkling. Both endpoints of t09 were acquired during sprinkling; water levels
in three observation wells rose by 0.376–0.719 m between these surveys. The
t10 and t11 contrasts span sprinkler shutoff and the following night. Both
endpoints of t12 postdate sprinkling, and the second is on 23 June, beyond
the period for which the investigators report no measurable natural rain.

## What fixes the event clock?

- No minute-resolved valve log was identified in the supplied files. The
  estimates below are graphical, not a conversion from a pressure threshold
  or a calculation from the tracer volume and injection rate. There is no
  assigned time zone or absolute clock calibration.
- In the same-study dissertation, Fig. 3.8a (PDF p. 76) labels 20 June 18:42
  at 0.2 h since injection began, implying about 18:30. Subtracting printed
  elapsed intervals from the six frame stamps gives approximately 18:30,
  18:33, 18:36, 18:36, 18:35 and 18:34 on 20 June. The shaded injection band
  in Fig. 3.3 (PDF p. 67) extends from about 0 to 3 h. Use **about 18:30–21:30**.
  WMD1, the closest pressure record, rises sharply between 18:28 and 18:33
  and falls sharply between 21:23 and 21:28 (source rows 8–9 and 43–44).
  These changes are consistent with the approximate injection interval, not
  independent measurements of valve operation.
- Fig. 3.3 has hour-zero and hour-24 ticks near x = 223 and 676 px. In the
  embedded 1434 × 712 raster, the rain band spans x = 519–718 at y = 420,
  or roughly 15.7–26.2 h after injection began. Fig. 3.4 (PDF p. 69) shows
  eleven hourly bars centred near hours 16–26. The archive's WTD_Precip.png
  (53937758) also shows eleven bars, centred near 0.67–1.08 days. Bar widths
  and centres do not specify valve times. With the recorded 11 h duration,
  a useful rounded guide is **about 10:00 start, 15:30 midpoint, 21:00 finish
  on 21 June**; the midpoint is arithmetic, not an observed transition.
  t08 and t10 bracket that midpoint but not the full event.
- The field notes (53936171, 53937890) describe an evening NaBr injection
  (110 L of solution, screened at 1.5–2.0 m) and 122 mm applied over 11 h,
  not the planned 12 h storm or the catalogue description. They report
  no measurable natural rain during 20–22 June and the preceding five days;
  no inference is made for 23 June. Sampling on the morning of 22 June is
  not time-matched to t11. One profile per reported positive location does
  not provide a measured background subtraction.
- Survey boundaries are taken from the archived Date column, not the
  graphical labels or the right-hand helper blocks on the pressure sheets.
  Fig. 3.8b gives the final minute of t06 (02:21), not its first (01:37);
  Fig. 3.8f gives 08:10 on 23 June, not the first raw stamp of 08:15.
  Three date-only t05 records are bracketed by fully timed minutes across
  midnight and cannot affect either endpoint. The Time field is an
  acquisition setting, not a clock: 150 throughout t02–t06, 250 or 500
  within t07, 200 throughout t08–t13.
- The dissertation PDF fingerprint used in this reading is SHA-256
  3d0ef57380f8e11a75869ee4dd7e0bd83f7195dc83e681a161db4a3f64a28c0d.
  No dissertation images are distributed.

## Source cells and limitations

The CC0-derived observations.csv includes the pressure-clock records at
WMD1–4 (1,902 rows) and the 5 cm TDR subset (1,152 rows). For a WMD entry,
the sheet is the station name, the clock is column C and the water level
in metres above mean sea level is P. For TDR, read sheet station + "_VWC",
columns A and B. The paired raw_cell refers to irrigation_umes_vwc_csv;
its columns D, E and F give year, day of year and clock as HHMM. The
reconstructed clock is one hour earlier than the workbook labels at every
selected timestamp. The two results are alternatives, not replications.
Pressure observations are 5 min apart; TDR records are 15 min apart. No
resampling, last-value extension or imputation is used.

The seven-row timeline.csv uses later minus earlier window medians. The
TDR statistic is the difference between the two across-site medians of
within-site medians, not the median of three stationwise differences.
TDR is a separate electromagnetic measurement, not a direct measurement
of water content at the ERT electrodes. No TDR coordinates are inferred.
The WMD4 values are retained in the file, but 3/6 of its t08 water columns
are nonpositive. Two of nine WMD1 t02 readings are flagged for steps larger
than 0.25 m. Excluding them changes the t02 to t04 fall from 0.861 to
0.873 m. WMD1 alone cannot distinguish a head change, local fluid redistribution
and salt effects on the electrical observations. There are no overlapping
well samples for t01, t12 or t13. Between t11 and t13 the shallow TDR median
changes by 0.0000 or +0.0245 m³/m³ under the two clocks. Do not claim an
observed return to baseline or attribute this contrast to sprinkling alone.

## Checks

Run from this directory, using Python 3.10 or newer:

```text
python -B timeline.py
python -B timeline.py --raw ../../../ert_stage2/data/raw
```

The first command checks the supplied extracts and recomputes all seven
rows. The second additionally checks the original survey file hashes and
all 67,262 Date and Time records, including when run on the metadata-clean
release. The downloaded original HOBO and TDR books (file IDs 53937746,
53937761) are optional. Point the --original argument at their directory
to check SHA-256, cell values and both clocks with openpyxl. File identifiers
and hashes are in provenance.csv. No raw hydrological workbooks or personal
metadata need to be distributed.

For maintainers with the earlier study, --study DIR compares against its
hydro/well_levels.csv, hydro/tdr_event.csv, hydro/epoch_summary.csv and
hydro_link/clock_bounds.csv without rerunning the study. --capture with
--study refreshes these extracts only. The packaging audit used both
--study and --original, matched all 13 summaries and the six t08–t10
sensitivity ranges, and checked all 3,054 hydrological records against
the deposited workbooks. Shifting both windows by −30, 0 or +30 min
gives ranges of 0.570–0.598 m (WMD1), 0.703–0.727 m (WMD2) and
0.295–0.449 m (WMD3); these are sensitivity ranges, not confidence limits.
