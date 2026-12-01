# CRC Study Atlas workflows

The [Atlas app](app/README.md#start) displays saved GEO studies and sample metadata, the Cell Lines explorer, and the tumor analysis results. The application can be started with the [compressed SQLite snapshots](sqlite_snapshots/README.md) and the saved assets checked into this repository. Commands below are run from `CRC_platform`.

## Update GEO metadata

The [study catalog](Geo_studies_metadata.csv) has one row per GSE. The [sample metadata](geo_sample_metadata.csv) has one row per GSM and records its GEO series memberships. Study and sample records can be retrieved from NCBI GEO with [`fetch_geo_data.py`](scripts/api_scripts/fetch_geo_data.py).

The curated catalog contains 1,269 studies and 23,749 distinct GSMs. The catalog audit removed studies without a configured CRC phrase or with explicit non-colorectal cancer evidence. Species and experiment type mismatches from the audit remain in the catalog. It excludes GEO SuperSeries, studies whose `geo_experiment_type` contains `Genome binding` or `Methylation profiling`, and the 134 studies previously removed for being annotated only as `Mus musculus`. Each exported GSM has at least one membership in the retained catalog. The study catalog includes `seq_type`. The sample export includes `sample_class`, `cohort_group`, `biosample`, and `biological_material`. Eleven legacy extraction and provenance columns were archived locally.

Install the search dependency and use [`geo_search.yaml`](scripts/api_scripts/geo_search.yaml) to configure the species, assay, and search phrases. The following search merges up to 10 matching studies that are missing from the existing catalog.

```powershell
python -m pip install -r scripts/api_scripts/requirements.txt
python scripts/api_scripts/fetch_geo_data.py search --config scripts/api_scripts/geo_search.yaml --limit 10 --merge --output Geo_studies_metadata.csv
```

The search checks the Series title for the configured phrases first. A matching title completes the relevance check. The fallback accepts a configured phrase or the `CRC` abbreviation in the overall design or linked sample metadata when looking for colorectal cancer. It excludes the Series if a sample has an explicit non-colorectal cancer label. Explicit normal or non-tumor specimen labels take precedence over the donor's cancer diagnosis. A sample labeled as cirrhotic liver from a hepatocellular carcinoma patient still provides evidence of a non-colorectal cancer cohort. The sample check reads titles, source names, characteristics, and descriptions for phrase matches.

To audit an existing catalog, run `python scripts/api_scripts/fetch_geo_data.py search --audit --input Geo_studies_metadata.csv`. The audit checks the saved Series fields and sample metadata, fetches sample records from GEO when the saved membership is incomplete, and reports excluded and unverified studies. Use `--output` with a new filename to save the report as a CSV.

Supply the GSE accessions from the appended rows to merge their sample records. Replace the example accession with one or more of the newly added accessions.

```powershell
python scripts/api_scripts/fetch_geo_data.py samples GSE350441 --merge --output geo_sample_metadata.csv
```

For GSMs already in the CSV, the merge keeps saved metadata and adds any newly reported series memberships. After updating the CSVs, rebuild the app databases. Rebuild the similarity graph when the study catalog changes.

The `biosample` column stores NCBI SAMN accessions and uses one accession per line when a GSM has several links. The `biological_material` column uses submitted BioSample attributes such as the cell line and culture conditions or the tissue. It uses material reported in GEO when BioSample provides no material. [NCBI BioSample attributes](https://www.ncbi.nlm.nih.gov/biosample/docs/attributes/)

To backfill the BioSample columns for the GSMs already in `geo_sample_metadata.csv`, run the following command. Repeat the command to resume from its SQLite checkpoint.

```powershell
python scripts/api_scripts/fetch_geo_data.py samples --biosample-only
```

The study catalog's `seq_type` checks the GSE title, then the GEO Summary, then Overall design. The Summary can describe a publication's companion assays. The classifier checks the Series design for those discrepancies before assigning a label. It uses unqualified RNA-seq as a bulk fallback. If those fields identify no sequencing method, agreement across linked samples on `library_strategy = RNA-Seq` and `library_source = transcriptomic` supports `rna_seq_bulk`. When all linked samples report `library_source = transcriptomic single cell`, the script assigns `single_cell_rna_seq` and preserves an explicit single-nucleus label from the title or design. Specific library strategies such as miRNA-Seq, ncRNA-Seq, ssRNA-seq, RIP-Seq, and Hi-C can also supply a study label when the linked samples agree. Studies that use NanoString nCounter receive `bulk_rna_seq(nCounter)`. The backfill reads the linked sample CSV and retrieves GEO summaries when the title is inconclusive and the input CSV has no saved `geo_summary` for the study. Recalculate the saved catalog with the command below.

```powershell
python scripts/api_scripts/fetch_geo_data.py search --seq-type-only
```

Joint single-cell RNA and protein assays in the CITE-seq family, including ExCITE-seq, receive `multiomics`. Sample-level evidence combines a named assay with protein features such as antibody-derived tags. Sample hashing can accompany single-cell RNA-seq to identify multiplexed specimens.

A Series with separate sequencing assays can have multiple values in `seq_type`, separated by a semicolon. For example, `rna_seq_bulk; mirna_seq` records both bulk RNA-seq and miRNA sequencing in the same Series.

An explicit assay name ending in `-seq` can supply its own label, such as `POINT-seq` becoming `point_seq`. The classifier applies established assay labels first and also recognizes aliases such as `global run-on sequencing` for `gro_seq`.

When a sample’s structured library fields leave its assay unresolved, the script checks for an explicit `Library strategy:` declaration in the sample’s `data_processing` field. The declared label is used when it agrees with any assay named in the sample title.

To screen count availability and refresh existing GSM-based evidence or previous `no_count_file_found` results, run:

```powershell
python scripts/api_scripts/fetch_geo_data.py files --classify-csv Geo_studies_metadata.csv --refresh-evidence
```

Count evidence now prefers matching supplementary filenames over sample descriptions. An archive or filename alone is not verification of the file contents; saved sample descriptions remain the fallback when a matching filename cannot be identified.

For a full catalog audit, including studies that were previously classified, use:

```powershell
python scripts/api_scripts/fetch_geo_data.py files --classify-csv Geo_studies_metadata.csv --refresh-all --sample-cache geo_sample_metadata.csv
```

The sample cache is used only when its GSM membership exactly matches the current GEO series and the series lists its supplementary files. Otherwise the sample records are fetched from GEO. The audit records actual supplementary filenames, series-matrix filenames when no supplements are listed, or an explicit explanation when no count file can be identified. An unverified table or archive remains `needs_review`; `super_series` records identify their subseries rather than treating the aggregate record as a standalone count matrix.

For a faster file-evidence audit, add `--series-first`. This checks the current series supplementary listing and uses saved processing notes for matching GSMs (which may not cover every sample). When the series has no supplementary links, individual GSM listings are still retrieved. Use `--screen-limit` to checkpoint a bounded number of pending studies and resume without `--refresh-all`.

```powershell
python scripts/api_scripts/build_geo_dbs.py
python -m pip install scikit-learn
python scripts/api_scripts/study_similarity.py
```

Use `python scripts/api_scripts/build_geo_dbs.py --package` to refresh the compressed GEO snapshots for deployment.

## NCBI SRA gene counts pilot

The separate local pilot script, `../aws_test/fetch_sra_counts.py`, reads the five selected studies from `CRC_platform/Geo_studies_metadata.csv`. It retrieves GSM membership from GEO, maps the samples to SRA runs, and uses anonymous HTTPS access to `s3://sra-rnaseq-analysis/` for all gene expression counts. The pilot requires Python 3.11 or later and network access to NCBI and AWS on the first run. It uses the Python standard library. [AWS Open Data registry](https://registry.opendata.aws/ncbi-sra-rnaseq/) · [NCBI SRA documentation](https://www.ncbi.nlm.nih.gov/sra/docs/sra-rna-seq/)

These local commands require the sibling `aws_test` folder, which is separate from the `CRC_platform` GitHub sync. Run them from `CRC_platform`.

```powershell
python -B ../aws_test/fetch_sra_counts.py
python -B -m unittest discover -s ../aws_test -p test_fetch_sra_counts.py
```

The first run caches the roughly 606 MiB AWS index. Allow about 1.3 GB of temporary space while it assembles the index ranges. Repeat the same command after an interruption. The script resumes partial objects when their S3 ETags match and reuses downloaded counts after checking their index MD5. Use `--refresh-index` to check AWS for a newer index and `--refresh-metadata` to update the GEO, SRA, and BioSample records.

To add or update the biological material column in an existing pilot CSV, run `python -B ../aws_test/fetch_sra_counts.py --biosample-only`. The column uses the cell line and any reported culture context, or the reported tissue or sample source. [NCBI BioSample attributes](https://www.ncbi.nlm.nih.gov/biosample/docs/attributes/)

Outputs are saved in the local `../aws_test/pilot/` directory beside the script.

| Output | Contents |
| --- | --- |
| `pilot_studies.csv` | Five accessions, catalog evidence, and selection rationale |
| `sra_run_metadata.csv` | GSE–GSM–run mapping, library details, BioSample material, and duplicate-run flags |
| `sra_count_availability.csv` | Exact AWS keys and checksums, availability, download status, and SRA analysis metadata |
| `raw_runs/` | Original checksum-verified NCBI count files |
| `matrices/` | TSV matrices with `GeneID` rows and GSM columns |
| `aggregation_report.csv` | Per-GSM contributing runs, compatibility checks, and incomplete or excluded samples |
| `pilot_summary.csv` | Run and GSM coverage, matrix dimensions, and file sizes |
| `pilot_report.md` | Results, execution time, provenance, and limitations |

For technical runs, the script requires a shared SRA experiment and BioSample, matching library and analysis metadata, and identical GeneID sets. It sums raw counts by GeneID and preserves fractional values. A matrix uses the largest group of verified GSM profiles that shares a reference and GeneID set. A tie leaves that study without a matrix. Use `aggregation_report.csv` to inspect any exclusions before using the matrices.

### Pilot findings

The 26 November 2026 AWS snapshot covered 67 of 78 runs across 54 GEO samples. All 67 count files passed MD5 verification. The five study matrices have 59,068 GeneIDs each and contain 43 complete profiles. In GSE57961, all 12 GSMs were reconstructed by summing three technical runs apiece. GSE291823 contributed one profile because AWS listed a count file for only one of its 12 runs. That single-sample matrix cannot support within-study comparisons.

The resumed execution took 13 minutes 43 seconds. It transferred 47,959,434 bytes of counts and 550,489,423 bytes of the index, which was 635,424,079 bytes after assembly. An independent check matched the assembled index to AWS's full-object CRC-64/NVME checksum and reproduced every matrix value from the saved run files. The SRA analysis records identified assembly `GCF_000001405.40` and supplied workflow versions. They omitted separate annotation release identifiers, so the compatibility check also used exact GeneID sets. Review coverage and assay suitability before expanding beyond these five studies.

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
