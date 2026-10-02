# Colorectal mutational process analysis — Phase 1

Python code and read-only Jupyter dashboards for the TCGA-COAD and TCGA-READ Phase 1 workflow. The repository contains the workflow, not the downloaded GDC mutation files or local analysis runs.

## Intended workflow

1. Discover open-access processed mutation files and case metadata from the GDC.
2. Harmonize tumour samples into a patient-level cohort and document exclusions.
3. Check mutation files, then create SBS and small-indel context matrices.
4. Fit known COSMIC signatures, run an independent cross-check, and freeze process-class labels.

The final Phase 1 output will be a versioned patient-by-process-class table with uncertainty flags. Discovery, selection, and the 552-file MAF QC run have been completed. A four-file mutation-context pilot has produced SBS96 and ID83 matrices; full-cohort matrices and process labels are not yet produced.

## Layout

- `config/phase1.json`: discovery, harmonization, selection, and mutation-QC settings.
- `config/signature_config.yaml`: explicit mutation-matrix input/output settings.
- `notebooks/`: exploration notebooks in workflow order.
- `src/`: reusable Python modules.
- `data/raw/`: original downloads; keep them unchanged.
- `data/interim/`: standardized mutation tables and cohort metadata.
- `data/derived/`: matrices, exposures, and final labels.
- `results/qc/`, `results/signatures/`, `results/figures/`: summaries and plots.
- `logs/`: run logs.

## Using a fresh clone

The code was tested with Python 3.13 on Windows. From the project folder, install the dependencies for the current modules and notebooks, then run the offline tests:

```powershell
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
```

To open the read-only dashboards after you have generated their local inputs, run `jupyter lab` from this same folder and open a notebook under `notebooks/`.

No separate environment is required by this project. `requirements.txt` contains dependencies used now; future signature-fitting and cross-check packages are not listed as if implemented. SigProfilerMatrixGenerator and its large GRCh38 reference are separate prerequisites for the matrix-generation stage below.

The timestamped paths in `config/phase1.json`, `config/signature_config.yaml`, and the notebooks point to **this project's saved local runs**. Those runs are excluded from Git and will not exist in a fresh clone. Start with GDC discovery; after each stage, edit the next stage's explicit input-run path to the folder just created. The notebooks likewise require local results before they can be rerun; their displayed outputs are not committed to Git.

`.gitignore` excludes downloaded MAFs, run outputs, logs, Python caches, and the local GRCh38 backup under `reference_cache/`. Check notebook outputs and any newly added files before making a public commit; notebook outputs can contain patient-level identifiers from the open-access data.

## Run the first GDC inventory

From the `crc_mutational_process` folder, once `requests` is available in your Python installation:

```powershell
python -m src.gdc_api
```

To print the first query parameters and stop before contacting GDC:

```powershell
python -m src.gdc_api --print-queries-only
```

This queries GDC metadata only. It saves a timestamped run under `data/raw/gdc_discovery/`, including the complete response for each API page, the query configuration, and combined file and case inventories. Review the workflow types, file sizes, and case counts before choosing mutation files for download. Current TCGA masked somatic MAFs are aliquot-level files; a file count should still not be treated as a unique patient count.

## Harmonize patients and MAF file links

From the `crc_mutational_process` folder, run:

```powershell
python -m src.barcodes
```

The input and output folders are set in the `barcode_harmonization` section of `config/phase1.json`. Edit `input_run` there when you want to use a different discovery run. Relative paths in that section start at the project folder. You can also override a setting for one run with `--input-run` or `--output-root`. The `gdc_discovery` section holds the separate GDC query criteria; each module reads only its own section.

This reads the saved `case_inventory.json` and `file_inventory.json`; it makes no API requests and downloads no MAFs. It creates a new timestamped folder under `data/interim/cohort_harmonization/` with `patients.csv` (one row per case), `maf_file_links.csv` (one row per file–case link), `review_flags.csv` (issues needing inspection), and `source_run.txt` (the source discovery folder). Multiple MAFs for one patient are flagged, not automatically reduced to one. The barcode/sample matching logic is in `src/barcodes.py` and can be checked offline with `python -m unittest discover -s tests -v`.

## Select the single-MAF cohort

The `cohort_selection` section of `config/phase1.json` points to the saved harmonization run. Preview the decisions without writing files:

```powershell
python -m src.cohort_selection --print-selection-only
```

To save a new timestamped selection under `data/interim/cohort_selection/`:

```powershell
python -m src.cohort_selection
```

`selected_mafs.csv` lists one MAF candidate for each of the 552 patients with exactly one matching file. `cohort_decisions.csv` records all 633 patients, including 31 with multiple MAFs pending review and 50 with no MAF under the current filters. One selected patient, TCGA-EF-5831, is flagged for a tumour-barcode check during file QC because the file-link metadata does not list its primary tumour sample. This step does not download data or declare files analysis-ready.

## Explore the cohort in Jupyter

Open `notebooks/01_cohort_selection_dashboard.ipynb` in Jupyter and run its cells from top to bottom. Its first code cell has an editable `SELECTION_RUN` path set to the saved selection above. The notebook reads `cohort_decisions.csv` and `selected_mafs.csv` and displays patient counts, project-level selection decisions, matching-file counts, selected MAF file sizes, and candidates needing a tumour-barcode check. It makes no API requests, downloads no files, and writes no cohort output. These charts describe metadata, not mutation results from all 552 files.

## Test mutation QC on four small MAF files

The `mutation_qc` section of `config/phase1.json` fixes four open-access files (two COAD, two READ) and a 30,000-byte per-file limit. To inspect the selection without downloading anything:

```powershell
python -m src.mutation_qc --print-selection-only
```

To download and check the four files:

```powershell
python -m src.mutation_qc
```

This saves original compressed MAFs under `data/raw/maf_qc_test/` and matching timestamped `run_manifest.json`, `file_qc.csv`, and `issues.csv` under `results/qc/`. Downloads are verified against the GDC-reported byte size and MD5 before MAF parsing; failed or partial downloads are not parsed. The QC reports file structure, sample/barcode consistency, genome builds, variant counts, and issues.

## Full-cohort mutation QC (552 selected candidates)

The separate `mutation_qc.full_cohort` settings point to the explicit saved selection run, `data/raw/maf_cohort/`, `results/qc/full_cohort/`, and a 4,000,000-byte-per-file limit. Preview and validate all 552 saved candidates against the cohort links and original GDC inventory without any download or new output run:

```powershell
python -m src.mutation_qc --cohort --print-selection-only
```

For a staged live run, use `python -m src.mutation_qc --cohort --max-files 10`. Omit `--max-files` to process all selected files. To continue that same run, use `python -m src.mutation_qc --cohort --resume results/qc/full_cohort/<run_name>` (optionally with `--max-files N`). The resume path must identify the existing QC results run. Each invocation revalidates the saved selection before downloading, and resume rechecks local file size and MD5. Corrupt files and failed partial downloads are retained with `.invalid` or `.partial` names; a failed file does not stop later files. The manifest and one-row-per-file QC table include all 552 candidates, with `not_attempted` for files not yet processed. QC results and warnings require review before choosing a final signature-analysis cohort.

To visualize the saved mutation results, open `notebooks/02_mutation_qc.ipynb` in Jupyter and run its cells from top to bottom. Its first code cell has an editable `QC_RUN` path; it does not automatically select the latest run. The notebook shows QC coverage, SNP counts per passing patient, six base-substitution classes, and SNP-only functional classifications. It reads local MAFs but does not request or download data. After resuming QC, rerun the notebook cells to refresh the plots. Unattempted and non-passing files remain listed separately and are never treated as zero-SNP patients.

## Build SBS96 and ID83 mutation-context matrices

`config/signature_config.yaml` points explicitly to the completed full-cohort QC run and to `data/derived/mutation_context/`. Preview the 550 passing patients, the two excluded patients and their QC reasons, and the required software status without creating an output run:

```powershell
python -m src.signatures --print-selection-only
```

Matrix generation requires `SigProfilerMatrixGenerator` and its **GRCh38** reference. The project script never installs or downloads them. This computer used the corrected reference with pinned [GitHub commit `edccbea6`](https://github.com/SigProfilerSuite/SigProfilerMatrixGenerator/commit/edccbea6b35a97da8890139e41281ecefb411536); the pilot manifest records its installed version. On another computer, install that compatible code and then explicitly download or provide the corrected GRCh38 reference:

```powershell
python -m pip install "git+https://github.com/SigProfilerSuite/SigProfilerMatrixGenerator.git@edccbea6b35a97da8890139e41281ecefb411536"
python -c "from SigProfilerMatrixGenerator import install; install.install('GRCh38', bash=False)"
python -c "from SigProfilerMatrixGenerator.scripts.reference_genome_manager import ReferenceGenomeManager; print(ReferenceGenomeManager().is_genome_installed('GRCh38'))"
```

The last command must print `True` before generating matrices. The reference needs roughly 3 GB of local space and a substantial download; the project does not include it. A fresh clone also needs completed local QC results and an updated `qc_run` in `config/signature_config.yaml`.

The four-file pilot (two passing COAD and two passing READ files) has run. To repeat it, or later run all 550 after reviewing its issues:

```powershell
python -m src.signatures --pilot
python -m src.signatures
```

Each run saves uncompressed staged copies of the MAFs, a barcode-to-patient map, an inclusion/exclusion table, `SBS96.tsv`, `ID83.tsv`, a per-patient count reconciliation, SigProfiler output and logs, and a source/checksum manifest in a new timestamped folder. Original downloads and QC files stay unchanged. The script rechecks the source file size and MD5 before writing output. `needs_review` in the matrix manifest means some input variants were not counted in the corresponding matrix; inspect the reconciliation and generator logs before interpreting the matrix. This stage does **not** fit COSMIC signatures, label MMRd/POLE/CIN status, or decide whether mutation counts are sufficient for reliable fitting.

To explore the saved pilot visually, open `notebooks/03_mutation_context_pilot.ipynb` in Jupyter and run its cells from top to bottom. Its first code cell points explicitly to the saved pilot run; edit `MATRIX_RUN` if you want to view a different pilot. The notebook shows patient-level count checks, six-class SBS bars, SBS96 context heatmaps, observed ID83 channels, and the one indel that needs review. It reads only the saved results and creates no new files. These plots cover four pilot patients, **not** the 550-patient cohort or fitted mutational signatures.
