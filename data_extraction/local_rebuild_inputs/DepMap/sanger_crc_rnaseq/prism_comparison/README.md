# PRISM and GDSC2 colorectal comparison

`compare_prism_gdsc2.py` compares the existing 90 Sanger colorectal cell-line
models and their RNA/GDSC2 coverage with the Broad PRISM Repurposing 19Q4
secondary-screen dose-response curves. The original PRISM and GDSC2 source
records are preserved. Run `python scripts/depmap/compare_prism_gdsc2.py`
from `data_extraction` to write the reports in this data folder.

The script checks the official Figshare checksums before reading the four
PRISM files. It joins Sanger `BROAD_ID` to PRISM `depmap_id`, and attaches the
Sanger `patient_id`. PRISM itself does not provide that patient ID in these
files. Missing or duplicate model identifiers require separate review.

Outputs:

- `prism_crc_curve_parameters.csv`: every available PRISM curve row for the
  selected colorectal models, with Sanger model and patient IDs added.
- `prism_model_coverage.csv`: PRISM, GDSC2 and RNA availability by model.
- `patient_id_overlaps.csv`: models sharing a patient ID across PRISM and the
  existing RNA/GDSC2 set. `same_model` distinguishes an identical cell line
  from two different models derived from the same patient.
- `prism_gdsc2_shared_name_candidates.csv`: pairs with the same model and
  matching drug names after case and whitespace normalization. All source
  records and screen/drug IDs are retained; no replicates are averaged.
- `comparison_summary.json`: matching counts and limitations.

The same drug name is only a candidate match: confirm active ingredient,
formulation and stereochemistry before comparisons. Distinct drug IDs and
screen IDs are not collapsed. PRISM's source README recommends screen MTS010
for technical redos when available; this script retains every screen to avoid
discarding measurements. Check STR status, curve quality and dose ranges.
Raw PRISM and GDSC2 AUCs should not be treated as interchangeable, since the
assays, concentration ranges and curve-fitting procedures differ. GDSC2
`LN_IC50` is on a natural-log scale; PRISM `ic50` is not that same column or
scale. The RNA measurements and drug screens are separate experiments.

Sources:

- Broad Institute PRISM Repurposing 19Q4, Figshare record 9393293 v4:
  https://doi.org/10.6084/m9.figshare.9393293.v4
- PRISM screening and file descriptions: https://depmap.org/repurposing/
- Sanger GDSC2 methods and fields:
  https://depmap.sanger.ac.uk/documentation/datasets/drug-sensitivity/
- Sanger model annotations and prior extraction: `../README.md`.
