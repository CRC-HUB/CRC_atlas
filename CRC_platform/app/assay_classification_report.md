# CRC Study Atlas assay classification, version 1.0.0

## Catalog and counting

The working study CSV contains one row per GEO Series. The sample CSV links each saved GSM to its GSE accessions. The Atlas reads the SQLite snapshots built from those files. Before Phase 1, the study collection split the semicolon-delimited `seq_type` field and used those strings in a single assay filter.

The versioned registry classifies each original label and records reviewed findings for individual Series. The study API adds an `assays` list with `assay_type`, `assay_category`, `mapping_status`, `original_seq_type`, and `components` for each assignment. It also exposes the mapping version. The CSVs and their SQLite source tables retain the original `seq_type` values verbatim. Status `mapped` indicates a registry match, `reviewed` records a Series-specific decision, and `partial` records an unresolved detail alongside the confirmed assay. Missing values, explicit unknowns, and novel labels receive `missing`, `unknown`, and `unmapped` respectively.

| Measure | Before | After |
|---|---:|---:|
| Distinct GSE accessions | 1,333 | 1,333 |
| Distinct saved GSM accessions | 24,881 | 24,881 |
| Distinct original `seq_type` labels | 38 | 38 |
| Distinct original `seq_type` cell values, including combinations | 43 | 43 |
| Studies with a blank or missing original assay | 0 | 0 |
| Studies with an explicit unknown original assay | 0 | 0 |
| Study filtering categories offered | 0 | 10 |
| Specific assay options across all categories | 38 raw labels | 55 standardized types |
| Studies discoverable through multiple assay labels or types | 14 | 24 |

Each count uses distinct GSE accessions within its category or type. A study can contribute to multiple categories. For example, GSE326239 counts once in Translatomics while matching both Ribo-seq and Disome-seq. It also counts once in Bulk gene expression. Confirmed components of a multi-omics study are available under their own categories. Dropdown counts describe the full catalog, and the result count reflects the combined filters.

| Category | Distinct GSEs | Specific assay options |
|---|---:|---:|
| Bulk gene expression | 1,156 | 7 |
| Single-cell transcriptomics | 103 | 3 |
| Spatial transcriptomics | 14 | 5 |
| Non-coding RNA profiling | 22 | 8 |
| Transcription dynamics | 22 | 10 |
| RNA metabolism and modifications | 13 | 5 |
| RNA–protein interactions | 5 | 3 |
| Translatomics | 13 | 2 |
| Multi-omics | 9 | 5 |
| Other or unclassified | 11 | 7 |

## Mapping of every present label

Counts in the second column are the number of distinct GSEs with the original label. Reviewed Series can have a more specific type, a different category, or additional component assays. The registry records the individual Series and their supporting evidence.

| Original `seq_type` | GSEs | Standardized assay type | Category |
|---|---:|---|---|
| `4su_seq` | 1 | 4sU-seq | RNA metabolism and modifications |
| `bru_seq` | 1 | Bulk RNA-seq for GSE219877 | Bulk gene expression |
| `bulk_rna_seq(nCounter)` | 5 | NanoString nCounter (gene expression), NanoString nCounter (miRNA) | Bulk gene expression, Non-coding RNA profiling |
| `CAGE` | 4 | CAGE | Transcription dynamics |
| `chro_seq` | 1 | leChRO-seq | Transcription dynamics |
| `chrrna_seq` | 2 | Chromatin-associated RNA-seq | Transcription dynamics |
| `circrna_seq` | 1 | circRNA-seq | Non-coding RNA profiling |
| `disome_seq` | 1 | Disome-seq | Translatomics |
| `drug_seq` | 2 | DRUG-seq | Bulk gene expression |
| `eu_seq` | 1 | EU-seq | Transcription dynamics |
| `factory_seq` | 1 | Factory-seq | Transcription dynamics |
| `gro_seq` | 1 | GRO-seq | Transcription dynamics |
| `hits_clip_seq` | 1 | HITS-CLIP-seq | RNA–protein interactions |
| `merip_seq` | 4 | MeRIP-seq | RNA metabolism and modifications |
| `microarray` | 25 | Gene expression microarray, miRNA microarray, lncRNA microarray, Array CGH | Bulk gene expression, Non-coding RNA profiling, Other or unclassified |
| `mirna_seq` | 8 | miRNA-seq | Non-coding RNA profiling |
| `multiomics` | 6 | CITE-seq (5), ExCITE-seq (1), with verified components | Multi-omics, Single-cell transcriptomics, Other or unclassified |
| `ncrna_seq` | 3 | ncRNA-seq (2), Small RNA-seq for GSE342306 | Non-coding RNA profiling |
| `nucrna_seq` | 1 | Nuclear-fraction RNA-seq | Bulk gene expression |
| `perturb_seq` | 1 | Perturb-seq | Single-cell transcriptomics |
| `point_seq` | 7 | POINT-seq | Transcription dynamics |
| `pseudouridine_seq` | 2 | Pseudouridine sequencing | RNA metabolism and modifications |
| `quant_seq` | 3 | QuantSeq | Bulk gene expression |
| `ribo_seq` | 13 | Ribo-seq | Translatomics |
| `rip_seq` | 3 | RIP-seq | RNA–protein interactions |
| `rna_seq_bulk` | 1,125 | Bulk RNA-seq (1,122), HyperTRIBE, Double-stranded RNA-seq, Chromatin-associated RNA-seq with Nuclear-fraction RNA-seq | Bulk gene expression, RNA–protein interactions, Other or unclassified, Transcription dynamics |
| `scdual_seq` | 1 | scDUAL-seq | RNA metabolism and modifications |
| `single_cell_rna_seq` | 94 | Single-cell RNA-seq, with Whole-genome sequencing and a Multi-omics assignment for GSE110009 | Single-cell transcriptomics, Other or unclassified, Multi-omics |
| `single_nucleus_rna_seq` | 1 | Single-nucleus RNA-seq | Single-cell transcriptomics |
| `slam_seq` | 5 | SLAM-seq | RNA metabolism and modifications |
| `small_rna_seq` | 4 | Small RNA-seq | Non-coding RNA profiling |
| `spatial_transcriptomics` | 15 | Visium (6), GeoMx DSP (3), CosMx SMI (2), Xenium (2), Visium HD (1), single-cell RNA-seq + TCR-seq for GSE280312 (1) | Spatial transcriptomics, Multi-omics, Single-cell transcriptomics, Other or unclassified |
| `ssrna_seq` | 1 | Strand-specific bulk RNA-seq | Bulk gene expression |
| `stap_seq` | 1 | STAP-seq | Transcription dynamics |
| `trna_seq` | 1 | tRNA-seq | Non-coding RNA profiling |
| `tt_seq` | 2 | TT-seq | Transcription dynamics |
| `ttchem_seq` | 1 | TTchem-seq | Transcription dynamics |
| `whole_exome_seq` | 1 | Whole-exome sequencing, paired with Bulk RNA-seq under Multi-omics for GSE157004 | Other or unclassified, Bulk gene expression, Multi-omics |

The registry accepts case, dash, space, and underscore variants. It also recognizes earlier or alternative labels including `bulk_rna_seq` for Bulk RNA-seq, `drop_seq`, `single_cell_seq`, and `scrna_seq` for Single-cell RNA-seq, `snrna_seq` for Single-nucleus RNA-seq, and `quantseq` for QuantSeq. The historical `spoint_seq` label shares the POINT-seq family, with the short-read variant retained in its source text. Legacy amplicon, long-read RNA, and polysome labels are also recognized. These legacy labels contribute zero GSEs in this catalog. [POINT and sPOINT methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11230626/)

## Reviewed decisions

- **GSE219877**. GSM titles and the ENCODE experiment identify total RNA-seq. The Bru-seq wording refers to the comparison study. [ENCODE ENCSR469WPG](https://www.encodeproject.org/experiments/ENCSR469WPG/)
- **GSE280312**. This V(D)J subseries contains 5′ single-cell gene expression and TCR libraries. The companion subseries contain the spatial assays. The other 14 spatial records have platform evidence in the Series design or linked GSM metadata. [GSE280312 GSM record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8594556)
- **Microarrays and nCounter**. GSE240339 contains DNA copy-number arrays. GSE297674 uses a miRNA microarray, GSE289034 uses an lncRNA microarray, and GSE212156 uses an array with both mRNA and lncRNA probes. GSE248663 and GSE287585 use nCounter miRNA panels. The other three nCounter records profile gene expression. [Array CGH deposit scope](https://www.nature.com/articles/s41598-024-59398-5) · [miRNA array](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE297674) · [lncRNA array](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE289034) · [mRNA and lncRNA array](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE212156)
- **Assay readouts**. MeRIP-seq and pseudouridine sequencing measure RNA modifications. The 4sU record measures RNA processing with a pulse and chase. scDUAL-seq measures RNA synthesis and degradation at single-cell resolution. EU-seq and TTchem-seq in this catalog measure nascent transcription. Nuclear-fraction RNA-seq is a pooled fraction, distinct from single-nucleus measurement. [scDUAL-seq method](https://onlinelibrary.wiley.com/doi/abs/10.1002/anie.202510939) · [Nuclear-fraction GSM record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8995502)
- **GSE336416, GSE77031, and GSE137727**. Their bulk label covers a HyperTRIBE target-identification assay, J2-enriched double-stranded RNA, and separate chromatin and nuclear fractions, respectively. **GSE256188** contains bulk strand-specific RNA sequencing. [HyperTRIBE](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE336416) · [Double-stranded RNA](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE77031) · [Fractionated RNA](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE137727) · [GSE256188 publication](https://doi.org/10.1002/1878-0261.70152)
- **GSE342306**. GEO contains the discovery Small RNA-seq data. OM-sqPCR was used for validation in the publication. [Data availability and methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13635554/)
- **Multi-assay scope**. The classification describes the GEO Series. GSE155098 includes mouse MeRIP-seq and single-cell RNA-seq, while its saved GSMs cover the human bulk cohort. GSE188212 has mouse small RNA-seq and human leChRO-seq alongside bulk RNA-seq. Its saved GSMs cover the human bulk libraries. An assay match therefore does not guarantee a saved sample for every modality. [GSE155098 deposit](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE155098) · [GSE188212 deposit](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE188212)

### Multi-omics components

The Multi-omics category covers an explicitly profiled combination of distinct molecular readouts. The six original multi-omics records are accompanied by three reviewed combinations supported by their Series. A multi-assay record can also match multiple categories without a Multi-omics assignment.

| GSE | Specific assay | Verified readouts |
|---|---|---|
| GSE110009 | Single-cell RNA-seq + whole-genome sequencing | Single-cell transcriptome, bulk genome sequencing |
| GSE157004 | Bulk RNA-seq + whole-exome sequencing | Bulk transcriptome, exome sequencing |
| GSE236384 | CITE-seq | Single-cell transcriptome, surface protein, TCR repertoire |
| GSE278692 | CITE-seq | Single-cell transcriptome, surface protein, TCR repertoire |
| GSE280312 | Single-cell RNA-seq + TCR-seq | Single-cell transcriptome, TCR repertoire |
| GSE281504 | CITE-seq | Single-cell transcriptome, surface protein, TCR repertoire |
| GSE303880 | ExCITE-seq | Single-cell transcriptome, surface protein, TCR and BCR repertoires |
| GSE309239 | CITE-seq | Single-cell transcriptome, surface protein |
| GSE309625 | CITE-seq | Single-cell transcriptome, surface protein, TCR repertoire |

The GEO records, linked GSM descriptions and deposit-specific publications establish the readouts. For GSE281504, the paper confirms antibody-derived surface-protein measurements despite the HTO wording in the GSM labels. GSE157004 reports phosphoproteomics at the publication level, while this GEO Series contains the RNA and exome data. [GSE281504 methods](https://rupress.org/jem/article/222/11/e20242106/278305/Multi-omics-uncovers-transcriptional-programs-of) · [GSE303880 methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13264160/) · [GSE110009 genome library](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2976283) · [GSE157004 deposit](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE157004)

## Unresolved classifications

- **GSE309239** carries `partial` status. Its CITE-seq gene expression and surface-protein outputs are confirmed. The shared protocol mentions immune-receptor mapping, and the available Series metadata leaves a receptor output unverified. The verified components remain filterable. [GEO GSM metadata and output list](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9263503)
- All 38 present raw labels have a primary mapping. For future records, blank values, explicit unknowns, and unfamiliar labels appear under **Other or unclassified** as **Assay not reported**, **Unknown assay**, and **Unclassified assay**, respectively. A generic multi-omics label without enough evidence for its components keeps the **Multi-omics (components unspecified)** type.

## Implementation

| Files | Change |
|---|---|
| `assay_mapping.v1.json`, `assay_classification.py` | Versioned taxonomy, source aliases, evidence-based Series overrides, components, and fallback statuses |
| `server.py`, `Dockerfile` | Study API enrichment and packaging of the registry in the runtime image |
| `src/studyDiscovery.ts`, `src/StudyCollection.tsx`, `src/StudyCollection.css` | Category-dependent assay options, distinct counts, combined filtering, and responsive layout |
| `src/StudyAssayDetails.tsx`, `src/StudyDrawer.tsx`, `src/StudyPage.tsx`, `src/style.css`, `src/types.ts`, `src/normalize.ts` | Raw and standardized assay details in both study views, component display, and shared types |
| `test_assay_classification.py`, `tests/studyDiscovery.test.mjs`, `package.json` | Mapping, API, filter behavior and regression tests |

## Test results

| Check | Result |
|---|---|
| Python assay mapping and study API tests | 7 passed |
| TypeScript discovery tests | 6 passed |
| Existing GEO retrieval and metadata tests | 83 passed |
| Production frontend build | Passed |
| Local API checks | Every source study and original `seq_type` matched the CSV. Home, readiness, sample, similarity, and cell-line endpoints passed. |
| Desktop browser | Category changes repopulated assays and cleared incompatible selections. The study drawer and full profile displayed the raw label and components. Combined filters found GSE50760, and sample bounds, selection, pagination, and reset worked. |
| Phone-sized browser (390 px) | Both assay controls fit the viewport and Array CGH selected GSE240339. |
| Source data | Both input CSVs matched their starting file hashes. |

Run `python -m unittest discover -s app -p test_assay_classification.py` from the platform folder with the app requirements available. Run `npm run test:discovery` and `npm run build` from the app folder. The review used the saved catalog and sample metadata, public metadata records, and published methods.
