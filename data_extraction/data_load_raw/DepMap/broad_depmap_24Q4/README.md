# Broad DepMap 24Q4 colorectal model audit

`Model.csv` is from the official Broad DepMap 24Q4 Public Figshare release
(published 10 December 2024): https://doi.org/10.25452/figshare.plus.27993248.v1.
Official file ID 51065297, size 645,696 bytes, MD5
`675210d17675f3517b0ce39a3c274f16`; this local file matched that checksum.
This older release was selected because the current DepMap download portal
required browser verification. It should not be represented as the latest release.

Run `python audit_colorectal_cohort.py` in this directory to regenerate the
model comparison, availability audit, and drug-screen coverage reports.
It uses Python 3 and the saved inputs, including the RNA-seq extracts from
`sanger_crc_rnaseq/extract_crc.py`. Use `--output-dir` to write the reports
to a separate folder.

- `broad_colorectal_model_candidates.csv`: original Broad model columns plus
  a selection category, 2026 Sanger crosswalk where available, and previously
  extracted RNA/GDSC2 and downloaded PRISM 19Q4 coverage indicators.
- `comparison_summary.json`: counts and overlap by Broad `ModelID`.
- `broad_models_rna_drug_availability.csv` and `availability_summary.json`:
  Broad RNA-seq and drug-screen availability for the candidate models.
- `broad_95_colorectal_drug_screen_coverage.csv`: one row per colorectal
  adenocarcinoma cell line, including combined RNA-seq and drug-screen coverage.

The Cell Lines database builder imports `comparison_summary.json` and
`broad_95_colorectal_drug_screen_coverage.csv` for the app's Cohort Selection
page. Run `python scripts/atlas/build_cell_lines_db.py --refresh-audit` from
`data_extraction` to refresh the audit and build SQLite in one command.

## Saved audit inputs

| Source | Inputs and role |
| --- | --- |
| Broad DepMap 24Q4 | `Model.csv` defines the candidate cohort. `OmicsProfiles.csv` and `OmicsExpressionProteinCodingGenesTPMLogp1.csv` show which Broad models have RNA profiles and expression values. |
| Sanger | `model_list_20261013.csv` links Broad and Sanger model IDs. `colorectal_models.csv` records the earlier Sanger selection. `cell_line_coverage.csv` and the two `crc_rsem_*.csv.gz` extracts provide the saved Sanger/Broad RNA coverage. |
| Drug screens | The saved GDSC1 and GDSC2 workbooks, CCLE values and model mapping, PRISM primary and secondary exports, and CTRPv2 refit supply the coverage checks. Eligibility for the app uses numeric IC50 from GDSC2, CCLE, PRISM secondary, or CTRPv2. |

The audit produces coverage flags and counts. The three curated 61-model
CSV inputs to the SQLite builder are in `data_load_raw/cell_line_inputs`
and contain reviewed metadata, expression values, and harmonized drug
responses.

Rules: Broad `OncotreePrimaryDisease` equals `Colorectal Adenocarcinoma`;
plus the explicit colorectal neuroendocrine subtype; plus `Non-Cancerous`
models with `Fibroblast, Colorectal` subtype; plus `Non-Cancerous` or `Matched
Normal` models whose Broad patient ID matches a colorectal adenocarcinoma
model. These are annotation-based candidate groups, not definitive diagnoses.

The Sanger model list is dated 13 October 2026 and uses a different annotation
source and patient-ID namespace. Match models using `ModelID` / `BROAD_ID`;
do not compare Broad `PT-...` IDs with Sanger `SIDP...` strings. Seven Sanger
colorectal cancer lines have no Broad ID in that source. Thus a model missing
from an ID intersection is not necessarily absent from the other resource.

RNA and GDSC2 columns only describe the previous extraction of the Sanger
colorectal carcinoma selection. `not checked` means it was outside that
selection, not that data are absent. PRISM counts are checked against the full
downloaded 19Q4 secondary curve file, not all PRISM releases.

Hs 255.T, Hs 675.T, and Hs 698.T are labeled non-cancerous colorectal
fibroblasts in Broad 24Q4, but colorectal carcinoma in the 2026 Sanger model
list for the same Broad IDs. Do not treat these as confirmed normal controls
without investigating the discrepancy. LS1034-PBL is a patient-matched blood
line rather than a normal colon tissue sample.

## Full availability audit

The availability stage checks the full 24Q4 model-level protein-coding log2(TPM+1) matrix and
RNA-profile metadata, full 19Q4 secondary PRISM curve file, and full October
2023 GDSC2 workbook. The official RNA file ID is 51065489, MD5
`71794802b750ce77c422dad0720a40af`; `OmicsProfiles.csv` is 51065723, MD5
`7195088a5fc41eddb3f896c6e984a992`. The script verifies their checksums.

GDSC2 matches use both the 2024 Broad `SangerModelID` and 2026 Sanger
`BROAD_ID` crosswalk, provided they do not conflict. A missing Sanger ID is
marked `not matched`, not zero: it does not prove GDSC2 data are absent.
This recovers links for ECC4 and COLO-320-HSR missed by the original
Broad-ID-only comparison. `in_previous_sanger_cancer_selection` reflects
either ID, and is not a claim that every unmatched model is biologically new.
The 24Q4 Broad RNA matrix and the 2026 Sanger/Broad merged RNA matrix are
different datasets; absence in one does not imply absence in the other.
