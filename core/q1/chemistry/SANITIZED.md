# Offline chemistry validation: release variant

This copy of `chem_audit.py` and `check_all.py` adds one explicit input mode. With the
release data, run these commands from the chemistry directory; adjust the two
relative paths to the study root and baselines directory if necessary.

```text
python -B chem_audit.py --raw ../../ert_stage2/data/raw --sanitized --check
python -B check_all.py --source ../../ert_stage2 --baselines ../baselines --sanitized
```

The first command checks the slim USDA Ag Data Commons v1 catalogue by SHA-256
and the original 366-entry roster by its existing digest. Of the 21 data files
used by this audit, 19 are checked against original lengths and MD5 digests.
The two XLSX files are checked against SHA-256 digests of the actual derivatives;
these are **not** the original workbook bytes. The second command runs the same
audit and the remaining stored-fit, projection and scoring checks. It does not
refit unless explicitly requested. With the full original data, omit the switch
for the original source checks. Do not mix the two modes.

`tables/source_manifest.csv` describes the deposited files, not the packaged
derivatives. In release mode only, both workbook rows use the original v1
lengths and MD5 fields and the previously verified original SHA-256 references.
No workbook values or labels are supplied by these references. This preserves
the original table lock without claiming to have checked unavailable originals.
The console log identifies the actual files checked and labels source references.

`release_checks.json` records the separate packaging-time comparison with both
sets present. Only a path-only XML branch and two creator fields were removed
from each workbook. All worksheet, shared-string and other nonmetadata parts
were byte-identical. The sheets contained 230 numeric cells across both books,
with no formulas. The slim catalogue retains the same selected metadata for
all 366 entries. Rebuilding all eight audit files from each set yielded exactly
the frozen bytes. The report gives separate raw and release SHA-256 hashes for
both books, the catalogue and the two scripts. These are literal byte hashes:
do not convert line endings in the distributed files.
