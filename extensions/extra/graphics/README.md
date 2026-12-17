# Print versions of Figures 5–7

Run after the main replay has completed. Use its Python environment and point the first argument at the resulting **study/q1** directory. The second argument must be a new directory outside that tree.

    python -I -B redraw.py STUDY NEW_ART --check

This one command produces three vector PDFs, three PNG previews and SHA256SUMS. With **--check**, all six hashes must match the reference rendering. Repeating the same command against an existing output directory checks the files without rewriting them. Without **--check**, the script writes the observed hashes and refuses existing output directories. Byte-identical rendering is tested in the supplied environment; fonts and graphics backends can affect the hashes elsewhere.

The standalone script verifies three plotting sources and nine CSVs before use, applies display changes in memory and leaves the completed replay unchanged. It does not require the original PDF files, other scripts from this supplement, an external PDF toolkit or a second model fit. The two-cutoff scatter is reconstructed locally from the completed water series and checked against its saved fixed-pair envelope. No individual water measurements are exported.

- Figure 5: the thin orange edge lies behind the grey points. All three orange diamonds are visible, one within the green outline.
- Figure 6: the extra number on 27 July is read from the existing K series; it distinguishes that marker from zero.
- Figure 7: a foreground dashed stroke reveals where the two steps coincide.

All data coordinates, tick positions and original label positions are retained. The print versions are alternatives to, not replacements for, the PDFs inside the completed study tree.
