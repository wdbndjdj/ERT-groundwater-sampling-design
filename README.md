# Does time-lapse resistivity improve the choice of groundwater sampling depths after tracer injection?

Reproduction code, SHA-256 verification manifests, and derived summary tables accompanying the manuscript:

> **Hanlin Wu** (2026). *Does time-lapse resistivity improve the choice of groundwater sampling depths after tracer injection?* Submitted to *Hydrogeology Journal*.

## Repository layout

Each module is kept in its own subdirectory so every `MANIFEST.sha256` remains independently verifiable without path collisions:

- `core/` — Main reproduction archive (`590` manifest-verified files): field (Maryland, Cape Cod, Farum), laboratory (sand tank), Rifle water-only, and synthetic simulation workflows (`reproduce.py`).
- `extensions/` — Sensitivity analyses, exact perturbation-radius proofs, figure redraw scripts, and optional Cape Cod R3 archive checks (`31` manifest-verified files).
- `hj_analyses/` — Missing-profile controls, lagged persistence, and Cape Cod decision diagnostics.
- `hj_focus/` — Fixed-pair rankings across all 78 depth pairs (absolute shortfall vs. daily fraction missed) and survey update cutoff analyses (Fig. 8, Table S37).
- `hj_timing/` — Electrical timing and individual-profile vs. date-mean selection consistency checks.
- `location_source/` — Hydrogeological location map (Fig. 1) script and Natural Earth base data.
- `clock_source/` & `updates_source/` — Figure generation scripts for delayed-profile and update-cutoff figures.
- `DATA_AND_RIGHTS.md` — Provenance, citations, and licence scopes for all five upstream datasets.

## Quick offline verification (no refitting or network required)

```bash
cd core
python -B reproduce.py verify
```

```bash
cd extensions
python -I -S -B verify.py
```

## Upstream data licences & non-redistribution

Selected Maryland (CC0 1.0) and Farum (CC BY 4.0) inputs are bundled under their respective licences. The original Cape Cod (HydroShare, CC BY-NC 4.0), sand-tank (HydroShare, CC BY-NC 4.0), and Rifle (PANGAEA, CC BY 3.0) observations are **not** redistributed here and are fetched separately from their official repositories under their source terms (see `DATA_AND_RIGHTS.md` and `core/README.md`).

## Author

Hanlin Wu (`wuhl2325@mails.jlu.edu.cn`)
College of Geo-Exploration Science and Technology, Jilin University, Changchun 130026, China
