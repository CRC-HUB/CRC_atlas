# CCLE pharmacological-screen exploration

Source: Broad Institute's legacy pharmacological profiling directory:
https://data.broadinstitute.org/ccle_legacy_data/pharmacological_profiling/

`CCLE_NP24.2009_Drug_data_2015.02.24.csv` is the source drug-response file.
Local SHA-256: `9dce1a7d4c27627bcb3b5c2e6d14873955aac2906e5d44ad344c265a491404e5`.
This checksum records the downloaded bytes; it was not compared with a
publisher-provided checksum. The accompanying profiling CSV lists compounds.

From `data_extraction`, run `python scripts/depmap/build_cell_lines_db.py --refresh-audit`
to recompute the CCLE model matches during the cohort audit. The builder prints
matching totals and stores the combined drug-screen coverage in SQLite.

The script matches the legacy `CCLE Cell Line Name` to the `CCLEName` field
of the official Broad DepMap 24Q4 `Model.csv`. When an exact CCLE name is not
available, it accepts a unique normalized match between the legacy primary
cell-line name and the Broad model name, and records the match method. Such
name-based links should be reviewed. The audit reports the count of unmatched
or ambiguous labels in its log.

Colorectal candidates require `OncotreePrimaryDisease = Colorectal
Adenocarcinoma` and `ModelType = Cell Line`. RNA availability is checked
against the Broad 24Q4 expression matrix and the previously extracted Sanger
merged RNA matrix. They are different data releases/sources and are not
automatically comparable or interchangeable. GDSC2 availability refers to the
October 2023 workbook; PRISM refers to the 19Q4 secondary-screen curve file.
Patient identifiers are Broad's `PT-...` IDs; multiple models may share a
patient. All model/drug and cross-release links should be reviewed.
