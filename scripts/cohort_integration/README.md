# CRC tumor and matched normal RNA-seq pilot

Run from the CRC_atlas root. The workflow reads the Atlas snapshot, local NCBI raw integer gene counts, and saved SRA metadata. It does not access the network, write to the catalog or use a model API.

## Setup

Use Python 3.10+ with the packages in `requirements.txt`. Use R with Bioconductor packages `rhdf5`, `DESeq2`, `limma` and CRAN package `yaml`. The pilot was run with Python 3.13, R 4.5.1, DESeq2 1.48.1 and limma 3.64.3. Make sure Rscript can find the packages in its library paths.

```sh
python -m pip install -r scripts/cohort_integration/requirements.txt
python -m unittest discover -s scripts/cohort_integration
python scripts/cohort_integration/run.py --config config/pilot_cohort.yaml
```

Pass `--rscript` with the Rscript executable path if it is outside PATH. For a separate cohort, copy the YAML, set a distinct output directory under `output/`, and update the study labels, patient patterns and expected sample counts. Each numbered step can also be run from the repository root with the config path as its first positional argument.

## Required inputs

- The published `sqlite_snapshots/geo_studies_and_samples.sqlite.gz` with study condition lists and GSM assignments.
- Local files `input_data/GEO_count_files/<GSE>/<GSE>_raw_counts_GRCh38.p13_NCBI.tsv.gz`. The first column must be GeneID and the other headers must be GSM accessions. This pilot uses a common NCBI count source. A differently quantified cohort, including RSEM expected counts, needs its own import and normalization rules.
- Local `input_data/pilot_sra/batch_*.json` files containing arrays of SiftGeo SRA cache records. Each record contains gsm, status, reason, checked_at and runs. Each run can carry Run, BioSample, and ReadHash. The pilot uses a local subset of the December 11, 2026 Atlas SRA cache. Missing hashes are recorded as incomplete coverage.

## Selection and QC

The YAML maps exact study condition labels to Tumor and Normal, preserving each study's original label. The Normal group includes matched or native non-tumor tissue from CRC patients. GSE156451 labels this group Native tissue in [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE156451). The source does not specify an exact distance from the tumor. GSE50760 liver metastases and the separate GSE95132 crypt groups are excluded.

Patient IDs are scoped to their GSE. The pairing source is a submitted characteristic or a study-specific sample-title code. Pairings are inferred from metadata and are not genetically verified. Repeated arms or conflicting recorded ages or sex stop selection. The last four studies in the pilot configuration require complete pairs at selection. The other studies retain eligible singletons for exploratory analysis. All inferential comparisons use complete pairs only.

`selection_audit.csv` lists every source GSM and each exclusion. `sample_metadata.csv` is in the same order as the HDF5 columns. `study_summary.csv` includes input checksums. Shared populated SRA identifiers, exact repeated count vectors and empty libraries stop the run for investigation. Missing hashes do not establish independence. Comparisons are limited to selected GSMs.

## Outputs and analysis

The default local directory is `output/pilot_cohort/`. Re-running the workflow replaces its generated files. Only a successful full run creates `manifest.json`, with code, input and output SHA-256 checksums. Keep the local input files for reproducibility.

1. `raw_counts.h5` contains counts (GeneID by GSM), gene_id and gsm. Read with h5py or rhdf5 using native = TRUE. No missing gene is imputed.
2. The exploratory matrix retains genes with at least 10 counts in at least 10 samples. `normalized_counts.rds` uses DESeq2 positive-count size factors. Sample QC flags depth or gene detection below the study log2 median by more than the larger of one log2 unit or three scaled MADs.
3. PCA uses the 1,000 most variable log2(normalized counts + 1) genes. Study adjustment preserves the tissue group term and is used only for visualization. PC associations are separate marginal R-squared values. They need not sum to one.
4. Each study starts again from raw paired counts. Gene eligibility requires at least 10 counts in a minimum of three samples or half the number of pairs rounded up, whichever is larger. Within-study DESeq2 positive-count size factors define effective library sizes for limma-voom. The design includes a fixed effect for each patient and a tumor effect. Positive log2 fold changes indicate higher tumor expression.
5. `results/meta_analysis.csv` combines effects and moderated standard errors from at least half the studies (minimum three) using DerSimonian–Laird random effects and a modified Hartung–Knapp interval with variance scale bounded below by one. FDR uses Benjamini–Hochberg. Study-specific estimates are in `study_effects.csv`. I2, direction agreement and leave-one-contributing-study-out sign checks describe heterogeneity and stability.
6. The sensitivity analysis removes whole pairs if either sample is flagged by QC or lacks complete ReadHash coverage. The two analyses share samples. Agreement is a robustness check, not independent replication. Read `sensitivity_comparison.csv`, the plots and individual study estimates before interpreting gene-level findings.
