# Colorectal RNA expression and GDSC2 drug response

`extract_crc.py` selects models annotated as **Colorectal Carcinoma** and **Cell Line** in Sanger's 13 October 2026 model list. It matches expression and fitted GDSC2 responses by Sanger model ID (`SIDM…`). The expression measurements and drug responses come from separate experiments.

Run with Python 3.10 or later and `openpyxl` installed.

```powershell
python -m pip install openpyxl
python local_rebuild_inputs/DepMap/extract_crc.py
python local_rebuild_inputs/DepMap/extract_crc.py --cell-line "HT-29"
python local_rebuild_inputs/DepMap/extract_crc.py --cell-line SIDM00136 --cell-line SIDM00783 --output local_rebuild_inputs/DepMap/sanger_crc_rnaseq/results/my_selection
```

Run these commands from `data_extraction`. Within this Sanger data folder, the default full output is `results/all_crc`, and one selected model goes to `results/<Sanger ID>`. Use `--output` to choose a different directory.

- `cell_line_coverage.csv` lists every selected model, its name and Broad ID, and whether it has both RNA expression and GDSC2 measurements.
- `crc_rsem_tpm.csv.gz` and `crc_rsem_expected_count.csv.gz` preserve the source gene annotations and the expression columns for the selected models. The first rows give each model's ID, name, and expression source (Sanger or Broad). The TPM values are log₂(TPM + 1). RSEM expected counts are estimated and may be fractional.
- `gdsc2_drug_response.csv` contains the fitted results for selected models. Join `SANGER_MODEL_ID` to the RNA matrix column ID. Keep `DRUG_ID` when identifying a drug screen. `LN_IC50` is the natural log of fitted IC₅₀, and `AUC` is the fitted area under the dose-response curve.
- `tpm_model_ids.json` and `expected_count_model_ids.json` record the model IDs in each expression matrix.

The script saves the GDSC2 workbook and the required byte ranges of the RNA archive under `local_rebuild_inputs/DepMap/sanger_crc_rnaseq/.source_cache`. Reruns reuse that cache, including completed byte ranges from an interrupted transfer.

Sources

- [Sanger model annotations, 13 October 2026](https://cog.sanger.ac.uk/cmp/download/model_list_20261013.csv)
- [Sanger merged RNA-seq archive, 23 March 2026](https://cog.sanger.ac.uk/cmp/download/rnaseq_merged_20260323.zip) and [expression documentation](https://depmap.sanger.ac.uk/documentation/datasets/expression/)
- [Sanger GDSC2 fitted dose-response workbook](https://cmp.cog.sanger.ac.uk/download/GDSC2_fitted_dose_response_27Oct23.xlsx) and [drug sensitivity documentation](https://depmap.sanger.ac.uk/documentation/datasets/drug-sensitivity/)
