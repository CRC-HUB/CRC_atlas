# Colorectal analysis workflows

Run the commands below from `data_extraction`. For the study browser and
its SQLite snapshots, see the [Atlas app instructions](app/README.md).

## R packages

The workflows were tested with R 4.5.1 and GSVA 2.2.0. Install the packages
from an R session.

```r
install.packages(c("BiocManager", "digest", "nnet"), repos = "https://cloud.r-project.org")
BiocManager::install(c("edgeR", "GSVA", "BiocParallel"))
```

## Hallmark ssGSEA

```sh
Rscript scripts/modules/run_crc_ssgsea.R
```

The script reads `input_data/Models/celligner_crc_1000_input.rds`, which
contains the selected ARCHS4 tumor counts. On the first run it downloads
and verifies the two MSigDB 2026.2.Hs reference files. It writes 50
Hallmark scores per tumor to
`output/ssgsea_hallmark_crc_1000.csv`.

## GDSC2 neural network and ridge training

```sh
Rscript scripts/models/run_gdsc2_drug_response.R train
```

Training reads `input_data/Models/celligner_crc_1000_logcpm.rds` for
Celligner-aligned expression. It reads `crc_61_model_metadata.csv` and
`crc_merged_drug_response_61_models_ic50_filtered.csv` from
`input_data/cell_line_inputs`. It fits one neural network with 69 outputs
and 69 ridge models on the 48 cell lines with complete GDSC2 responses.
The fitted models and evaluation results are written to
`output/gdsc2_aligned_69_models.rds` and `output/gdsc2_aligned_69_cv_metrics.csv`.
Training can run independently of ssGSEA.

To predict responses for the 1,000 tumors and test Hallmark associations,
run both workflows above, then run:

```sh
Rscript scripts/models/run_gdsc2_drug_response.R hallmark
```

This command writes `output/predicted_ln_ic50_crc_1000.csv` and
`output/hallmark_drug_associations.csv`. The `export` command reads these two
files and `output/ssgsea_hallmark_crc_1000.csv` when preparing the Atlas assets.

## Data sources

Tumor expression comes from ARCHS4 human gene counts v2.5. The cell-line
inputs combine Sanger and Broad RNA-seq and model annotations with drug
responses from GDSC2, CCLE, PRISM, and CTRPv2. The training command uses
the GDSC2 rows. [ARCHS4 citation and terms](https://archs4.org/help) ·
[Sanger RNA-seq documentation](https://depmap.sanger.ac.uk/documentation/datasets/expression/) ·
[Sanger drug-sensitivity documentation](https://depmap.sanger.ac.uk/documentation/datasets/drug-sensitivity/) ·
[Broad DepMap 24Q4](https://doi.org/10.25452/figshare.plus.27993248.v1)
