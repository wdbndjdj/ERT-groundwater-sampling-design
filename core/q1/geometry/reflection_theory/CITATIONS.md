# Integration

Use main.tex as prose and si.tex inside an existing SI section. They have no preamble or global macros. The SI assumes amsmath, amssymb, booktabs and natbib; the main fragment uses natbib. The references below are keyed to the other project fragments. Merge by DOI, not just by key.

| BibTeX key | DOI | Location and purpose |
|---|---|---|
| Voutilainen2010 | 10.1088/0957-0233/21/3/035107 | reflection.bib; prior mirror ambiguity in EIT |
| RobbinsPlattner2018 | 10.1016/j.jappgeo.2018.01.027 | reflection.bib; profile sensitivities and offset electrodes |
| SinghaGorelick2005 | 10.1029/2004WR003460 | ../../venue/nearest.bib; Cape Cod field experiment. Same DOI as Singha2005 in ../../external_na/sources.bib; use one, not both. |
| SinghaData2019 | 10.4211/hs.d2481d34e4414494a24a0be0f14bd3a1 | ../../external_na/sources.bib; HydroShare field data, CC BY-NC 4.0 |

Keep the field-study and dataset references in the main article's data and methods sections if they are not already there. The geometric argument is a specialisation of known physics to the nested comparison, not a priority claim for reflection nonuniqueness or the two-point minimax inequality. The noise and curvature statements are proved in the fragment. Additional context is in README.md and references.json.

Numbers come from checks.json, ../../cape/orbits/fixed_primary_1.25_nested/{checks.json,mirror_by_phase.csv}, and ../cape_perturb/{cases.csv,summary.csv,checks.json}. The displacement table summarises per-file numerical sensitivity, not per-phase field performance. Its medians must not be substituted for phase averages.
