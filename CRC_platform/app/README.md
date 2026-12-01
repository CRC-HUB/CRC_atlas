# CRC Study Atlas

React frontend and Flask API for the GEO study collection and Cell Lines explorer. The API runs on Waitress.

## Start

```powershell
python scripts/api_scripts/build_geo_dbs.py --restore --include-cell-lines
cd app
python -m pip install -r requirements.txt
npm ci
npm run build
python server.py
```

Run the restore command from `CRC_platform`. Open http://127.0.0.1:8000 and select a study to see its saved sample metadata.

For development, run `python server.py` in one terminal and `npm run dev` in another, then use the Vite URL. Rebuild with `npm run build` after editing the frontend for the Python-served version.

The app reads the catalog from `app/data/geo_catalog.sqlite` and sample records
from `app/data/geo_samples.sqlite`. The `--restore` command prepares both from
the compressed snapshots in `sqlite_snapshots`. After changing the
local catalog or final sample CSV at the `CRC_platform` root, run
`python scripts/api_scripts/build_geo_dbs.py` to rebuild both databases, then run
`python scripts/api_scripts/build_geo_dbs.py --package` to refresh the compressed
snapshots. The catalog shows the counts reported by GEO, and the sample table
shows saved GSMs with study links from the current catalog.

From `CRC_platform`, use the shared GEO script to search for studies, export
sample metadata, review file links, or download files in bulk. Use `--help`
after a command to see its options.

For discovery searches, install PyYAML with
`python -m pip install -r scripts/api_scripts/requirements.txt`. Edit
[`geo_search.yaml`](../scripts/api_scripts/geo_search.yaml) to set the species,
the GEO experiment type, and the search phrases. The phrases are combined with
OR. The YAML file beside the script is loaded by default. Use `--config` to load
another YAML file.

```powershell
python scripts/api_scripts/fetch_geo_data.py search --config scripts/api_scripts/geo_search.yaml --limit 10
python scripts/api_scripts/fetch_geo_data.py samples GSE350441
python scripts/api_scripts/fetch_geo_data.py files GSE350441
python scripts/api_scripts/fetch_geo_data.py download GSE350441 GSE350442
```

## Assay category counts

In the Study collection preview, **All studies** counts unique GEO series by GSE accession. Each assay card counts a series once within that category. A series can appear on multiple cards when it reports separate assays or when a multi-omics assay includes a component such as single-cell RNA-seq.

In the 1,269-study preview snapshot, the five assay cards add up to 1,287. Twenty studies appear on two cards each.

| Overlapping categories | Studies |
| --- | ---: |
| Bulk gene expression + Specialized RNA assays | 13 |
| Single-cell transcriptomics + Multi-omics | 6 |
| Bulk gene expression + Multi-omics | 1 |

Two studies appear only under **Other or unclassified** in the **Assay category** dropdown. Subtract the 20 repeated counts and add those two studies to get 1,269 unique studies.

## Design component plan

| Layer | Pattern to reuse | Where it applies |
| --- | --- | --- |
| Foundations | Use the color, spacing, radius, and chart variables in `src/style.css`. Bricolage Grotesque is for headings and key figures, Geist for interface text, and IBM Plex Mono for accessions and measurement counts. The font files ship with the app. | All screens |
| Navigation and headings | Keep workspace links visible in the top header and mark the active page. Use one `PageHeader` per explorer and section headings inside panels. Each workspace has its own URL for refreshes and browser history. | Study collection, similarity map, metadata overview, and cell lines |
| Metrics and panels | Use `MetricCard` for a labeled count and context. Use the shared collection surface for panels. Use the chart palette alongside text labels, counts, and units. | Collection summary, overview charts, and cell-line provenance |
| Forms and tables | Use the shared search, filter, button, and pagination styles. Keep wide tables inside labeled, keyboard-scrollable regions. Reuse `SampleTable` so the drawer and full profile format the same records consistently. | Study and cell-line tables, sample metadata, and map search |
| Overlays and feedback | Use `Dialog` for focused tasks and `Status` for loading, empty, and error states. Keep labels on icon-only controls. Use visible focus and keep mobile map controls at least 44 px. | Study details, GEO file review, and data-driven panels |

Start new screens with those components and add feature-specific styles only for layouts that need them, such as the map or the cohort workflow. The landing image is a microscopy-inspired illustration. The graph and charts use the app’s data.

Use strict TypeScript for data payloads and component props. Keep request state in the component or hook that owns it, cancel requests when inputs change, and derive filters and totals from the returned data. Explorer screens load on demand. `npm run typecheck` checks types during development, and `npm run build` checks types before bundling.

When changing a shared component, check desktop and phone layouts and keyboard focus in the local app. Exercise search and pagination, open and close both dialogs, and check zoom in, zoom out, and reset on the map.

## Cell Lines explorer

From the `CRC_platform` directory, run `python scripts/depmap/build_cell_lines_db.py` to build `app/data/cell_lines.sqlite`. The builder reads the three curated CSVs for model metadata, log₂(TPM + 1) expression, and IC50 responses, plus `cohort_audit.json`, from `input_data/cell_line_inputs`. The JSON contains the catalog totals and candidate coverage fields used by the Cohort Selection page. The builder stores this data in SQLite and checks that the audited model IDs match the model data after excluding HCC-56 (`ACH-000467`). The current snapshot has 60 cell lines, 41,145 gene rows per line, and 16,899 drug-response records. The input folder also holds the RSEM expected-count CSV for Celligner.

Use `--refresh-audit` to rerun the audit from the Broad, Sanger, and drug-screen sources in `local_rebuild_inputs/DepMap`.
Run `python scripts/api_scripts/build_geo_dbs.py --package --include-cell-lines`
after rebuilding to update the compressed snapshots for deployment.

Build and start the app with the commands above, then select **Cell lines**. The cohort overview shows sample origins, coverage by drug screen, and the sources of the model metadata and RNA-seq. Filter by sample origin or MSI status, open a model, and search its gene expression or drug responses. Expression and response tables load one page at a time. Missing expression appears as **Missing**. IC50 values retain their source scale, so check the scale shown beside each result before comparing screens. The Python server opens the snapshot read-only.

## Container build and smoke test

From `CRC_platform`, run:

```powershell
docker build --platform linux/amd64 -t crc-study-atlas:local .
docker run --rm -p 127.0.0.1:8001:10000 crc-study-atlas:local
```

Open http://127.0.0.1:8001 and check the Study collection, Similarity map, and Cell lines. GET `/healthz` checks the built frontend, both GEO databases, the similarity graph, and the cell-line snapshot. A missing component returns HTTP 503.

The Docker build restores all three compressed SQLite databases from
`sqlite_snapshots`. The runtime image contains the read-only databases.
For a Git-backed Render build, commit the three gzip snapshots. For the
surrounding `crc_mutational_process` repository, the Blueprint file is
`CRC_platform/render.yaml`.

## Similarity map

Select **Similarity map** to explore the saved graph in `../similarity_results`. The map includes isolated studies by default. Use **Show isolated studies** to focus on connected studies. Search for a GSE or select a bubble to see its connections and open its study details. Similarity is based on shared words in study titles and designs. Colors identify connected components.

After updating the GEO catalog, run `python scripts/api_scripts/study_similarity.py` from `CRC_platform` with scikit-learn installed. This rebuilds the saved graph for the map and the Similar studies sections. Refresh the app to load the updated graph.

The map has species and experiment-type filters using the same normalized values as the study explorer. Click a selected node again, click the background, or use **Clear** to remove its selection. Open a study, then choose **Visualize sample metadata** for charts and a table from the saved records, and links to connected studies. The charts are descriptive summaries and report missing values.

## GEO supplementary files

Select one or more studies in the collection and choose **Review GEO files**. The app discovers available GEO series matrices, as well as series- and sample-level supplementary links, labels filenames that may contain counts, and provides individual download links. Downloads go directly from GEO to the browser. Count labels are filename heuristics, not a guarantee of raw counts; inspect the file contents before analysis. Raw sequencing reads are usually linked through SRA. Lookup failures can be retried by closing and reopening the review.
