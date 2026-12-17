# Reproducing the SI fragment

Run from the q1 analysis root; all paths below are relative to that root. The fragment has a section heading and its own table and figure captions. It replaces the separate electrical-input, feedback, endpoint and figure-caption inserts. Do not include them again.

**Typesetting only.** The two required files are audit_sampling/submission/main.tex and audit_sampling/decision_viz/decision_viz.pdf. Load graphicx and use \input{audit_sampling/submission/main.tex}. For an independent A4 proof use the included preview.tex from the root, e.g. in PowerShell:

    Get-Content audit_sampling/submission/preview.tex -Raw | tectonic --only-cached --keep-logs --outdir audit_sampling/submission -

This creates texput.pdf in the submission folder. The 12 pt proof uses 25 mm margins. Remove --only-cached if the TeX bundle is not already installed.

**Figure only.** The two required files are decision_viz/draw.py and decision_viz/values.csv under audit_sampling/. They use aggregate shortfalls only. The tested renderer is Matplotlib 3.10.9.

    python -B audit_sampling/decision_viz/draw.py --out audit_sampling/submission/redraw

**Full replay after the primary analysis.** Use a completed local reconstruction with authorized inputs. These scripts neither distribute nor download water records. The scripts require the original byte-preserving files under sampling/electrical, sampling/depth, sampling/water_score and external_na/derived/water.csv. They check the input fingerprints. Regenerate the primary tables first; do not substitute rounded manuscript values. Python 3.10+ suffices for the two water replays; their -I -B -S invocations need no installed packages.

* budget/: replay.py, controller.py, PROTOCOL.md and PROTOCOL.sha256.
* endpoint/: replay.py, loss_check.py, PROTOCOL.md, PROTOCOL.sha256 and LOSS_NOTE.md.
* decision_viz/: draw.py. The --rebuild mode reads only the exact feedback means, endpoint summary and loss coefficients produced below.

Use a fresh directory name instead of replay if it already exists. The temporary results are private: do not distribute the generated daily tables.

    python -I -B -S audit_sampling/budget/replay.py --q1 . --out audit_sampling/submission/replay/budget/results --compare
    python -I -B -S audit_sampling/endpoint/replay.py --q1 . --out audit_sampling/submission/replay/endpoint/results
    python -I -B -S audit_sampling/endpoint/loss_check.py --q1 . --results audit_sampling/submission/replay/endpoint/results
    python -B audit_sampling/decision_viz/draw.py --rebuild audit_sampling/submission/replay --out audit_sampling/submission/replay/figure

**Electrical checks.** In the complete research tree only, the optional aggregate checks use units/verify.py and units/mesh_join.py, the primary DC solver and archive reader, NumPy, SciPy, the local field and tank inputs, previously generated operators and held-out predictions, and the sibling ert_stage2 tree. They write diagnostics beside the unit scripts. Use Python 3.11+ for hashlib.file_digest.

    python -B audit_sampling/units/verify.py
    python -B audit_sampling/units/mesh_join.py

Neither the electrical checks nor the full water replay is needed to typeset the SI or redraw the graph. The allowlist is a list of source and artwork files, not a claim that underlying datasets are included.
