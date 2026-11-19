# Cell-line and tumor data

| Folder | Contents |
| --- | --- |
| [cell_line_inputs](cell_line_inputs/) | Four curated CSVs. The model metadata, log₂(TPM + 1), and IC₅₀ tables build the Cell Lines database. The RSEM expected-count table is for Celligner. |
| [geo_snapshots](geo_snapshots/) | Compressed catalog and sample SQLite databases for the app build. The source CSVs at the project root stay local. |
| [DepMap](DepMap/) | Broad, Sanger, PRISM, and CCLE audit scripts and source notes. Keep `comparison_summary.json` and `broad_95_colorectal_drug_screen_coverage.csv` under `DepMap/broad_depmap_24Q4` for the standard app build. |
| `ARCHS4` | Local H5 files. `colorectal_selected_with_verified_studies.h5` supplies the cohort for Celligner. `human_gene_v2.5.h5` is the full human expression archive used by the [extraction script](../scripts/ARCHS4/extract_colorectal_h5.R). |

Run `python scripts/atlas/build_cell_lines_db.py` from `data_extraction` to
build the app's Cell Lines database from the curated CSVs and saved reports.

For a full audit refresh, add `--refresh-audit`. This also needs the saved
Broad model and expression files, the Sanger model lists and RNA-seq
extracts, and the drug-screen data in the locations described in the
[audit README](DepMap/broad_depmap_24Q4/README.md). Keep these source files
in local or backup storage. Git ignores the source folders' data and caches.

The [Sanger extractor](DepMap/sanger_crc_rnaseq/extract_crc.py) writes its RNA-seq
and GDSC2 extracts under `DepMap/sanger_crc_rnaseq/results/all_crc`.
The curated inputs in `cell_line_inputs` supply the reviewed values used by
the current app and analysis scripts.
