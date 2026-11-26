# CRC Study Atlas workflows

The [Atlas app](app/README.md#start) displays saved GEO studies and sample metadata, the Cell Lines explorer, and the tumor analysis results. The application can be started with the [compressed SQLite snapshots](sqlite_snapshots/README.md) and the saved assets checked into this repository. Commands below are run from `CRC_platform`.

## Update GEO metadata

The [study catalog](Geo_studies_metadata.csv) has one row per GSE. The [sample metadata](geo_sample_metadata.csv) has one row per GSM and records its GEO series memberships. Study and sample records can be retrieved from NCBI GEO with [`fetch_geo_data.py`](scripts/api_scripts/fetch_geo_data.py).

Install the search dependency and use [`geo_search.yaml`](scripts/api_scripts/geo_search.yaml) to configure the species, assay, and search phrases. The following search merges up to 10 matching studies that are missing from the existing catalog.

```powershell
python -m pip install -r scripts/api_scripts/requirements.txt
python scripts/api_scripts/fetch_geo_data.py search --config scripts/api_scripts/geo_search.yaml --limit 10 --merge --output Geo_studies_metadata.csv
```

Supply the GSE accessions from the appended rows to merge their sample records. Replace the example accession with one or more of the newly added accessions.

```powershell
python scripts/api_scripts/fetch_geo_data.py samples GSE350441 --merge --output geo_sample_metadata.csv
```

For GSMs already in the CSV, the merge keeps saved metadata and adds any newly reported series memberships. After updating the CSVs, rebuild the app databases. Rebuild the similarity graph when the study catalog changes.

To screen count availability and refresh existing GSM-based evidence or previous `no_count_file_found` results, run:

```powershell
python scripts/api_scripts/fetch_geo_data.py files --classify-csv Geo_studies_metadata.csv --refresh-evidence
```

Count evidence now prefers matching supplementary filenames over sample descriptions. An archive or filename alone is not verification of the file contents; saved sample descriptions remain the fallback when a matching filename cannot be identified.

```powershell
python scripts/api_scripts/build_geo_dbs.py
python -m pip install scikit-learn
python scripts/api_scripts/study_similarity.py
```

Use `python scripts/api_scripts/build_geo_dbs.py --package` to refresh the compressed GEO snapshots for deployment.

## R packages

The ssGSEA and GDSC2 workflows were tested with R 4.5.1 and GSVA 2.2.0. Install the packages from an R session. The app export also uses `jsonlite`.

```r
install.packages(c("BiocManager", "digest", "nnet", "jsonlite"), repos = "https://cloud.r-project.org")
BiocManager::install(c("edgeR", "GSVA", "BiocParallel"))
```

## Hallmark ssGSEA

```sh
Rscript scripts/modules/run_crc_ssgsea.R
```

[`run_crc_ssgsea.R`](scripts/modules/run_crc_ssgsea.R) reads the [prepared ARCHS4 tumor counts](input_data/Models/celligner_crc_1000_input.rds). On the first run it downloads and verifies the two MSigDB 2026.2.Hs reference files. It writes 50 Hallmark scores per tumor to [`output/ssgsea_hallmark_crc_1000.csv`](output/ssgsea_hallmark_crc_1000.csv).

## GDSC2 neural network and ridge training

```sh
Rscript scripts/models/run_gdsc2_drug_response.R train
```

[`run_gdsc2_drug_response.R`](scripts/models/run_gdsc2_drug_response.R) reads the [saved Celligner-aligned expression](input_data/Models/celligner_crc_1000_logcpm.rds), [cell-line metadata](input_data/cell_line_inputs/cell_lines_metadata.csv), and [IC50 responses](input_data/cell_line_inputs/cell_lines_IC50.csv). It fits a neural network with 69 outputs and 69 ridge models using 48 cell lines with a GDSC2 response for each of the 69 drugs. The script saves the [fitted models](output/gdsc2_aligned_69_models.rds) and [cross-validation metrics](output/gdsc2_aligned_69_cv_metrics.csv). Training can run independently of ssGSEA.

## Tumor predictions and Hallmark associations

After training and ssGSEA, run the `hallmark` command to predict the natural logarithm of IC50 for the 1,000 tumors and test associations with Hallmark scores. Use `export` to refresh the analysis assets displayed in the Atlas.

```sh
Rscript scripts/models/run_gdsc2_drug_response.R hallmark
Rscript scripts/models/run_gdsc2_drug_response.R export
```

The prediction and association tables are saved as [`predicted_ln_ic50_crc_1000.csv`](output/predicted_ln_ic50_crc_1000.csv) and [`hallmark_drug_associations.csv`](output/hallmark_drug_associations.csv). The tumor IC50 values are model estimates. The pathway associations are exploratory.

## Source data and rebuilds

- [`extract_colorectal_h5.R`](scripts/ARCHS4/extract_colorectal_h5.R) builds a colorectal subset from a local copy of the ARCHS4 human v2.5 H5 and GEO series metadata.
- [`run_celligner.R`](scripts/modules/run_celligner.R) normalizes and aligns tumor and cell-line expression. The prepared count RDS is included. Recreating that RDS also requires a local ARCHS4 subset, [cell-line RSEM expected counts](input_data/cell_line_inputs/cell_lines_rsem.csv), and model metadata.
- The Cell Lines explorer can start from its [packaged SQLite snapshot](sqlite_snapshots/README.md). A fresh rebuild with [`build_cell_lines_db.py`](scripts/depmap/build_cell_lines_db.py) also requires local inputs, including the log2(TPM + 1) matrix and the saved cohort audit or the sources for a fresh audit. The [DepMap source notes](local_rebuild_inputs/DepMap/broad_depmap_24Q4/README.md) describe the upstream data.

Tumor expression comes from [ARCHS4](https://archs4.org/help). Cell-line inputs combine [Sanger RNA-seq](https://depmap.sanger.ac.uk/documentation/datasets/expression/), [Broad DepMap 24Q4](https://doi.org/10.25452/figshare.plus.27993248.v1), and drug-response screens including [GDSC2](https://depmap.sanger.ac.uk/documentation/datasets/drug-sensitivity/), CCLE, PRISM, and CTRPv2.
