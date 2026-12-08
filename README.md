# CRC Study Atlas

The Atlas catalogs colorectal cancer studies from NCBI GEO. It provides study and sample metadata, a study similarity map, cell-line expression and drug-screen data, and model-predicted drug responses for a 1,000-tumor ARCHS4 cohort.

- [Start the Atlas locally](app/README.md#start).
- [Browse saved analysis outputs](output/), including Hallmark scores, tumor predictions, and GDSC2 validation metrics.

The [Atlas app](app/README.md#start) displays saved GEO studies and sample metadata, the Cell Lines explorer, and the tumor analysis results. The application can be started with the [compressed SQLite snapshots](sqlite_snapshots/README.md) and the saved assets checked into this repository. Commands below are run from `CRC_platform`.

## Update GEO metadata

The [study catalog](Geo_studies_metadata.csv) has one row per GSE. The [sample metadata](geo_sample_metadata.csv) has one row per GSM and records its GEO series memberships. The command-line examples below use a local copy of `scripts/api_scripts/fetch_geo_data.py`. For discovery in a separate checkout, see [SiftGeo](https://github.com/CRC-HUB/SiftGeo).

The curated catalog contains 780 studies and 13,163 distinct GSMs. The catalog audit removed studies without a configured CRC phrase or with explicit non-colorectal cancer evidence. Species and experiment type mismatches from the audit remain in the catalog. It excludes GEO SuperSeries, studies whose `geo_experiment_type` contains `Genome binding` or `Methylation profiling`, and the 134 studies previously removed for being annotated only as `Mus musculus`. Each exported GSM has at least one membership in the retained catalog. The study catalog includes `seq_type`. The sample export includes `sample_class`, `cohort_group`, `biosample`, and `biological_material`. Eleven legacy extraction and provenance columns were archived locally.

Install the search dependencies and use [`geo_search.yaml`](scripts/api_scripts/geo_search.yaml) to configure the species, GEO experiment type, search phrases, and optional GSM library filters. The following search adds up to 10 eligible new studies and their complete GSM metadata to both existing CSVs. Configure the OpenAI classifier credentials described below before running it.

```powershell
python -m pip install -r scripts/api_scripts/requirements.txt
python scripts/api_scripts/fetch_geo_data.py search --config scripts/api_scripts/geo_search.yaml --limit 10
```

Configured discovery skips GSEs already in the study catalog. After a candidate passes the supplementary-file and eligibility checks, the retrieved GSE row and full GSM roster are retained in memory. The search stages both CSVs before publishing them, merges shared GSMs by accession, and restores the first CSV if publication of the second fails. Rejected and incompletely retrieved studies are not added. The accepted GSE's existing count-evidence fields record whether integer raw or RSEM expected counts were verified. Sample BioSample links already present in GEO are retained; additional BioSample enrichment and downstream sample classification can be run separately. An alternate `--output example.csv` uses `example_samples.csv` as its paired sample export instead of changing the curated catalog.

The study-level Boolean `same_condition` is computed during discovery from the complete GSM roster. It is `True` only when the reported biological and experimental conditions agree and the overall design does not describe contrasting conditions. Explicit patient/sample IDs, replicate labels and technical sequencing identifiers are ignored. `False` means that differences were found or a common condition could not be verified, including incomplete sample rosters. This is a conservative metadata-based flag, not proof that unreported conditions match. Review the saved studies with `search --classify-conditions` as described below.

The study-level `comparisons` column summarizes biologically meaningful groups in the sample metadata, potentially with several groups per axis and several axes per study (for example, `tissue: adjacent normal vs adenoma vs primary tumor; treatment: untreated vs drug`). The output distinguishes observed GSM groups, inferred mappings supported by overall design, and design-only comparisons without mapped samples. The `vs` notation lists group alternatives; it does not establish that the authors tested every pair statistically. Partial sample rosters and unresolved comparisons are labeled explicitly.

When structured GSM fields do not establish groups, the classifier can combine replicated sample-title codes with explicitly named interventions in the overall design. Such mappings are identified as inferred; unrecognized codes remain unresolved. Explicit design contrasts without mapped GSM groups retain the design-only marker.

### OpenAI-primary study annotation classifier

The configured search uses [`llm_condition_classifier.py`](scripts/api_scripts/llm_condition_classifier.py) as the primary classifier of **`same_condition`, `comparisons`, `sample_types`, `seq_type`, `contain_treatment`, and `treatment_type`**, in one structured request per study. The GEO species, experiment type, library, CRC eligibility, supplementary-file checks and `contain_cell_lines` flag remain deterministic. After a study passes eligibility, OpenAI receives the GSE accession, title, overall design, reported experiment type and expected sample count, each GSM's accession, title and characteristics, and compact summaries of the reported library profiles, instruments, and data processing notes. Existing inferred annotations, quantification matrices and private local enrichment columns are not sent.

The LLM uses the catalog's `sample_types` vocabulary and the exact GEO reported strategies in SiftGeo for `seq_type`. Multiple supported categories are separated by `; `. The study-level `treatment_type` column records deliberate intervention categories (for example, `drug_treatment`, `gene_knockdown`, `gene_overexpression`, `radiotherapy`, `clinical_therapy_unspecified`, or several categories). Routine preparation, negative controls alone, naturally occurring phenotypes and observational tissue differences do not qualify as active treatments. `contain_treatment=True` requires evidence of at least one reported active intervention in the profiled cohort. `treatment_type=none_reported` denotes no reported intervention, whereas `unknown` indicates ambiguity or an unidentified treatment type. An unresolved treatment presence is stored conservatively as `contain_treatment=False` with `treatment_type=unknown`. Each supported LLM label has source evidence in the structured cache. The legacy rules do not assign treatment modalities and leave the new field unclassified.

Create an API key in your OpenAI Platform account and enter it in the private `.env` file in `CRC_platform` (copy [`.env.example`](.env.example) to `.env` if it is missing). Do not paste your key into a chat, search YAML or Git commit. The `.env` file is excluded from Git and the Docker build context.

```dotenv
OPENAI_API_KEY=
# GEO_LLM_MODEL=
```

The classifier automatically reads this file from the project root, regardless of the working directory. Explicit environment variables override the file. The default model is `gpt-6.1-terra`; set `GEO_LLM_MODEL` in `.env` to another OpenAI model with Structured Outputs if needed. The API is a separate, billed service. Start with a small review batch, which does not overwrite either curated CSV:

```powershell
python scripts/api_scripts/fetch_geo_data.py search --classify-conditions --only-unresolved --limit 5 --output output/llm_condition_pilot.csv
```

Omit `--only-unresolved` to review any studies. `--limit` bounds the number of review records; the default is five. The review CSV contains only selected studies, not a replacement for the full catalog. It includes all six LLM fields and the new `treatment_type` column. The old study-level rule classifiers have been removed from `fetch_geo_data.py`. Historical rule-only backfills are preserved separately in [`legacy_geo_study_rules.py`](scripts/api_scripts/legacy_geo_study_rules.py) for reproducibility; they are never imported by normal discovery or LLM review and require an explicit output CSV. The independent `search --cell-lines-only` and GSM-level `samples --seq-type-only` remain available.

For the fixed ten-study expanded pilot, set `GEO_LLM_MODEL=gpt-6-luna` and run `python scripts/api_scripts/run_llm_condition_pilot.py`. It uses the same ten accessions as the original condition-only pilot but saves a new `output/llm_study_annotation_pilot_10.csv` with the old annotations, independent reference readings, all six LLM columns, status, token counts and estimated USD cost of new standard-tier requests (including cached input and cache writes). The original `llm_condition_pilot_10.csv` and its versioned cached responses are preserved. The expanded classifier requires new responses because the prompt, input and output schema changed. `--prepare-only` selects the ten cases without calling the API. Missing credentials leave the rows explicitly unexecuted. A local classification cache hit incurs no new API cost; a failed or unmetered request must be checked against API billing. After an interrupted process has stopped, `--resume` preserves previous results and costs and processes only unattempted studies; metadata fingerprints guard against changed inputs or schemas. `--retry-interrupted` explicitly permits one further attempt at an unmetered interrupted request, which might already have been billed. Use `--output` for a separate pilot report. Neither curated CSV is changed by the pilot.

The OpenAI response is schema-validated. GSM assignments must reference the supplied roster without duplicate membership within an axis, and source quotes must be present in the original metadata. The CSV `comparisons` field contains concise biological comparisons without bracketed LLM provenance; design-only and incomplete-roster warnings are retained when necessary. Complete group assignments, inference and pairing provenance, model and metadata fingerprints, and evidence are cached under `local_rebuild_inputs/llm_condition_cache/` for reproducibility and to avoid paying for identical inputs repeatedly. Resuming an older pilot also strips its previous bracketed LLM provenance without a new request. The classifier never silently falls back to rules after an API or evidence-validation failure. Missing or invalid credentials, incomplete API output, and unsupported assignments stop the run without writing the paired CSVs. Semantic interpretation still merits manual review before using inferred groups in differential expression analysis.

To configure and run accession-only discovery, use [GEOsift](streamlit_geo_search/README.md). From `CRC_platform`, run:

```powershell
cd streamlit_geo_search
python -m pip install -r requirements.txt
python -m streamlit run app.py
```

It initializes from `geo_search.yaml`, narrows the library-strategy menus using an editable [knowledge-based recommendation map](streamlit_geo_search/library_strategy_recommendations.yaml), previews the Entrez query and resolved GSM filters, and exports a draft YAML without changing the existing configuration or catalog. Show all strategies overrides the recommendations, which never change the backend's matching rules. Run GEO search executes ESearch and paginated ESummary, extracts GSE accessions, excludes those already in the saved study catalog, and displays downloadable new candidates. The optional second step, Check CRC relevance, retrieves complete GSE/GSM SOFT metadata, runs the evidence-validated [`llm_crc_relevance.py`](scripts/api_scripts/llm_crc_relevance.py) classifier, and separates included, excluded, uncertain and unverified candidates without modifying either curated CSV. **Prepare review tables (LLM)** displays read-only study and sample tables for included studies, with study annotations from `llm_condition_classifier.py` and count-file and GSM library eligibility checks marked pending.

The CRC relevance classifier permits CRC-derived metastases, genuine CRC models, healthy colorectal samples (including standalone cohorts), colorectal polyps and adenomas, and colorectal tissue, cells or organoids from familial adenomatous polyposis (FAP) cohorts, even without invasive CRC. FAP alone is not a disqualifying disease. Independent unrelated cancer/disease cohorts, separately profiled unrelated disease stages (including colitis-only samples in a CRC progression time course), and unrelated specimens remain excluded. It uses the existing `.env` and a separate validated response cache. Review the 24-study relevance pilot (`python scripts/api_scripts/run_llm_crc_relevance_pilot.py`; add `--run` for paid requests) before changing the production default. Configured CLI discovery can explicitly opt into the new gate with `--crc-relevance llm`; the existing species, assay, library, count availability and complete-roster checks still apply, and the default remains the legacy relevance rules while the pilot is being validated.

The optional `library_source` and `library_strategy` filters are applied to the reported GSM metadata after the GSE search, not sent to Entrez. They accept a single value or a list of values; `[]` or `null` disables a filter. For example:

```yaml
library_source: [Transcriptomic, Transcriptomic single cell]
library_strategy: [Conventional RNA-seq, Single-cell and single-nucleus]
```

The library strategy selector also accepts major categories (e.g. `Transcriptomics`), all documented subcategories listed in `geo_search.yaml`, or the individual GEO strategy names. Within each field, values are alternatives; at least one GSM must satisfy both enabled fields. All GSMs are still reviewed for CRC relevance and other cohort exclusions. The original `assay` filter still applies, and the inferred `seq_type` is independent of the reported library strategy. Records with missing metadata are not assumed to match; for example, `RNA-Seq` annotated at GSM level might actually be a single-cell experiment, and `OTHER` does not imply a missing value. These optional fields affect configured study discovery and catalog eligibility audits, not the separate accession-file CRC evidence audit.

CRC relevance uses both the Series title and overall design for cohort context, prioritizing the title when both fields establish relevance. CRC disease phrases match their singular and plural forms in retrieved metadata. Linked GSM metadata is used as a positive relevance fallback only if neither Series field is conclusive. An explicitly CRC-related Series can contain generically labelled tumor biopsies, plasma, paired normal tissue, or other specimens without repeating the diagnosis in every GSM; the design may identify the sampled cohort, including clinical labels such as `LARC patients` (locally advanced rectal cancer) and `mCRC patients` (metastatic colorectal cancer). The GSM fallback checks sample titles, source names, characteristics, and descriptions for configured CRC phrases, `CRC`, and the contextual clinical abbreviations. A colorectal/colon/rectal anatomical label together with an explicit tumor or carcinoma label in the same GSM establishes direct cancer evidence (including a standalone colorectal tumor description). Intestinal or colorectal anatomical labels such as `intestine`, `rectal biopsy`, and `normal colon` also provide anatomical evidence without requiring malignancy in the specimen; if the title and design are inconclusive, this evidence can be corroborated by the Series research focus in the title or summary, but it does not establish cancer by itself.

The offline [CRC cell-line reference](scripts/api_scripts/crc_cell_lines.csv) contains 104 named human colorectal cancer model records and their aliases, with Cellosaurus accessions and available Broad/Sanger identifiers. It was assembled from the project's Broad DepMap 24Q4 and Sanger 13 October 2026 colorectal model lists, excluding conflicting non-cancer annotations, HCC-56, SW527, and records without a Cellosaurus accession; five additional lines are linked to their Cellosaurus entries. The reference includes SW48, SW1463 and LS513. Names match across case and spacing or hyphen variants. Ambiguous names such as `GEO` and `C10`, and the historically misclassified SW626, require explicit cell-line context. This is a metadata recognition reference, not an assertion that every named model is an independently derived or authenticated culture. If the only evidence is cell-line provenance, the existing Series research-focus check still applies.

The cohort exclusions are independent of relevance: every linked GSM is still screened for explicit non-CRC cancer and unrelated disease cohorts, even when the Series title is conclusive. Explicit normal or non-tumor specimen labels take precedence over the donor's cancer diagnosis. A sample labeled as cirrhotic liver from a hepatocellular carcinoma patient still provides evidence of a non-colorectal cancer cohort. The existing overall-design cohort exclusion also remains in effect.

GSE154752 and GSE154753 were removed from the saved catalog after manual review of their full sample cohorts; their eight saved GSMs belonged exclusively to those studies. No permanent accession exclusion is configured for future discovery.

To audit an existing catalog, run `python scripts/api_scripts/fetch_geo_data.py search --audit --input Geo_studies_metadata.csv`. The audit checks the saved Series fields and sample metadata, fetches sample records from GEO when the saved membership is incomplete, and reports excluded and unverified studies. Use `--output` with a new filename to save the report as a CSV.

Supply the GSE accessions from the appended rows to merge their sample records. Replace the example accession with one or more of the newly added accessions.

```powershell
python scripts/api_scripts/fetch_geo_data.py samples GSE350441 --merge --output geo_sample_metadata.csv
```

For GSMs already in the CSV, the merge keeps saved metadata and adds any newly reported series memberships. After updating the CSVs, rebuild the combined GEO database. Rebuild the similarity graph when the study catalog changes.

The `biosample` column stores NCBI SAMN accessions and uses one accession per line when a GSM has several links. The `biological_material` column uses submitted BioSample attributes such as the cell line and culture conditions or the tissue. It uses material reported in GEO when BioSample provides no material. [NCBI BioSample attributes](https://www.ncbi.nlm.nih.gov/biosample/docs/attributes/)

To backfill the BioSample columns for the GSMs already in `geo_sample_metadata.csv`, run the following command. Repeat the command to resume from its SQLite checkpoint.

```powershell
python scripts/api_scripts/fetch_geo_data.py samples --biosample-only
```

The LLM infers `seq_type` from the GEO Series design and GSM library and assay metadata. It uses `OTHER` when the available evidence cannot establish a listed strategy. Use `search --classify-conditions` to review existing studies.

Joint single-cell RNA and protein assays in the CITE-seq family, including ExCITE-seq, receive `multiomics`. Sample-level evidence combines a named assay with protein features such as antibody-derived tags. Sample hashing can accompany single-cell RNA-seq to identify multiplexed specimens.

A Series with separate sequencing assays can have multiple values in `seq_type`, separated by a semicolon. For example, `rna_seq_bulk; mirna_seq` records both bulk RNA-seq and miRNA sequencing in the same Series.

The LLM returns standardized assay labels rather than inventing a different spelling for each study.

When a sample’s structured library fields leave its assay unresolved, the script checks for an explicit `Library strategy:` declaration in the sample’s `data_processing` field. The declared label is used when it agrees with any assay named in the sample title.

The dedicated [supplementary file checker](scripts/api_scripts/supp_file_checker.py) verifies downloadable integer raw counts and RSEM expected counts for bulk RNA-seq studies. Its available options are listed by running `python scripts/api_scripts/supp_file_checker.py --help`.

Downloaded GEO count and supplementary files are consolidated in `input_data/GEO_count_files/`, with one subfolder named by GSE accession for every curated study. An empty study subfolder indicates that no local source file is currently stored for that study, not that GEO has no downloadable counts. The file inventory at `output/geo_count_files_inventory.csv` records each consolidated file's original location and SHA-256 checksum. The download commands and count-matrix preparation script use this directory by default; their explicit output or download-directory options can still override it. The processed matrix builds, metadata and evidence reports remain separate from the downloaded source files.

Configured study discovery calls the checker's strategy-specific `check_rna_seq(gse, pace)` entry point immediately after obtaining each candidate accession, before CRC relevance screening. A candidate proceeds only when a downloadable integer raw count or RSEM expected count file is verified; normalized-only or unverified evidence does not pass. For now, set `library_strategy: [RNA-Seq]` in the search configuration. Other selected strategies have no checker yet and cannot qualify; a category containing RNA-Seq is restricted to that implemented strategy during discovery. Explicit accession-file metadata imports and the metadata-only catalog audit remain separate workflows. The file gate verifies study-level availability, not complete sample-by-sample coverage.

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

Use `python scripts/api_scripts/build_geo_dbs.py --package` to refresh the compressed snapshot of the combined GEO database for deployment.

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

The analysis commands below use scripts kept in a local checkout.

```sh
Rscript scripts/modules/run_crc_ssgsea.R
```

`run_crc_ssgsea.R` reads the [prepared ARCHS4 tumor counts](input_data/Models/celligner_crc_1000_input.rds). On the first run it downloads and verifies the two MSigDB 2026.2.Hs reference files. It writes 50 Hallmark scores per tumor to [`output/ssgsea_hallmark_crc_1000.csv`](output/ssgsea_hallmark_crc_1000.csv).

## GDSC2 neural network and ridge training

```sh
Rscript scripts/models/run_gdsc2_drug_response.R train
```

`run_gdsc2_drug_response.R` reads the [saved Celligner-aligned expression](input_data/Models/celligner_crc_1000_logcpm.rds), [cell-line metadata](input_data/cell_line_inputs/cell_lines_metadata.csv), and [IC50 responses](input_data/cell_line_inputs/cell_lines_IC50.csv). It fits a neural network with 69 outputs and 69 ridge models using 48 cell lines with a GDSC2 response for each of the 69 drugs. The script saves the [fitted models](output/gdsc2_aligned_69_models.rds) and [cross-validation metrics](output/gdsc2_aligned_69_cv_metrics.csv). Training can run independently of ssGSEA.

## Tumor predictions and Hallmark associations

After training and ssGSEA, run the `hallmark` command to predict the natural logarithm of IC50 for the 1,000 tumors and test associations with Hallmark scores. Use `export` to refresh the analysis assets displayed in the Atlas.

```sh
Rscript scripts/models/run_gdsc2_drug_response.R hallmark
Rscript scripts/models/run_gdsc2_drug_response.R export
```

The prediction and association tables are saved as [`predicted_ln_ic50_crc_1000.csv`](output/predicted_ln_ic50_crc_1000.csv) and [`hallmark_drug_associations.csv`](output/hallmark_drug_associations.csv). The tumor IC50 values are model estimates. The pathway associations are exploratory.

## Source data and rebuilds

- `extract_colorectal_h5.R` builds a colorectal subset from a local copy of the ARCHS4 human v2.5 H5 and GEO series metadata.
- `run_celligner.R` normalizes and aligns tumor and cell-line expression. The prepared count RDS is included. Recreating that RDS also requires a local ARCHS4 subset, [cell-line RSEM expected counts](input_data/cell_line_inputs/cell_lines_rsem.csv), and model metadata.
- The Cell Lines explorer can start from its [packaged SQLite snapshot](sqlite_snapshots/README.md). A fresh rebuild with `build_cell_lines_db.py` also requires local inputs, including the log2(TPM + 1) matrix and the saved cohort audit or the sources for a fresh audit. The [DepMap source notes](local_rebuild_inputs/DepMap/broad_depmap_24Q4/README.md) describe the upstream data.

Tumor expression comes from [ARCHS4](https://archs4.org/help). Cell-line inputs combine [Sanger RNA-seq](https://depmap.sanger.ac.uk/documentation/datasets/expression/), [Broad DepMap 24Q4](https://doi.org/10.25452/figshare.plus.27993248.v1), and drug-response screens including [GDSC2](https://depmap.sanger.ac.uk/documentation/datasets/drug-sensitivity/), CCLE, PRISM, and CTRPv2.
