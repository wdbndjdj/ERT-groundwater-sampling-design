# Probe-budget and nonlinear stress figures

The two publication figures are `final/SI_probe_budget.pdf` (160 × 164 mm)
and `final/SI_nonlinear_stress.pdf` (160 × 116 mm). Both use vector paths
and embedded DejaVu Sans TrueType subsets. `figures_standalone.pdf` is a
two-page proof at 160 mm width with the English captions. S1 and S2 are
local proof numbers only. Include the PDFs and their matching caption files
directly, or load `si_figures.tex` after loading `graphicx`. When compiling
from another folder, define `\ProbeVisualPath` to be the path to the visual
folder with a trailing slash. The combined include uses the current line width.

## Reproduce or verify

From the extracted visual directory:

    python -B verify.py
    python -B render_tables.py
    python -B verify.py --folder from_tables

The first command checks the supplied PDFs and hashes offline. The next two
re-render from the three distributed CSVs and check the new figures; they
need no companion files. For another run, give `render_tables.py` a new
`--out` name. In the full project under `work/q1/audit_nonlinear/visual/`,
`python -B figures.py` additionally reconstructs the three tables from the
upstream aggregates and writes a new `reproduced/` directory. No code loads
NetCDFs, original measurements, electrode records or full simulation arrays.
The plotting scripts require NumPy and Matplotlib. PDF checking requires
PyMuPDF. Versions used: Python 3.13.12, NumPy 2.4.6, Matplotlib 3.10.9,
PyMuPDF 1.28.2. Exact PDF bytes can vary with library and font versions.

## Source and sign conventions

`final/sources.csv` gives paths relative to `work/q1/`, roles and SHA-256
digests. The four scientific inputs are the archived field phases and
dates, known-mean nonlinear risks and paired nonlinear scores. The two
remaining sources document the physical design and house style.

- `field_data.csv`: primary variant; two designs × four phases × five
  budgets. The shaded row is the ranked-rule MAE. Curves are the three
  comparator MAEs minus the ranked-rule MAE. Positive values favour
  ranking. Inputs are rechecked against the unflagged equal-date means.
  Budget four uses the original 1,024 draws, not the later exact audit;
  all configurations give identical ranked and uniform predictions.
- `screen_data.csv`: one sensitivity-ranked probe, fine mesh, independent
  noise SD 3. Known-mean correctness is one minus the error of the matched
  likelihood test on this same ranked probe, averaged over directions.
  The fitted frequencies and test MAEs average the two simulated sides and
  both directions within a design. Strong known-mean percentages round to
  99.99 and 99.97, not 100. The fitted rule is not the likelihood test.
- `body_data.csv`: the same one-probe design, noise and clean target, for
  five static short bodies. These are distinct spatial controls, not time
  steps. No true-side label is assigned. Blue shows B minus ranked and
  orange midpoint minus ranked. The tiny cross-hole loss against midpoint
  at 9.5 m is labelled explicitly. It changes sign on the coarse mesh.

## Verification

The original and table-only runs produced byte-identical PDFs. `verify.py`
recovers axis scales from the vector tick coordinates, decodes all 120
field markers, 16 screen markers and 20 bars, and checks the 40 absolute
field MAEs and 21 nonlinear labels. The largest absolute coordinate
disagreement was below 0.000001 MAE and 0.00005 percentage points.
Both figures and both captioned proof pages were rendered and inspected.
A draft clipped the late single-hole uniform comparison at budget 12;
the delivered figure uses expanded limits and checks the marker margins.
The proof compiled offline with `tectonic --only-cached figures_standalone.tex`.
No raster objects appear in the two figures or in the proof.

`PUBLIC_FILES.txt` is the add-on allowlist; `PUBLIC.sha256` covers every
listed file except itself. Temporary drafts, previews, font caches and
upstream source files are excluded.
