# App database snapshots

| Archive | App data |
| --- | --- |
| `geo_catalog.sqlite.gz` | GEO studies and study-level metadata |
| `geo_samples.sqlite.gz` | GEO samples and their study memberships |
| `cell_lines.sqlite.gz` | Cell-line metadata, expression, drug responses, and cohort coverage |

Docker restores the three archives to `app/data`, where the app reads them
as SQLite databases. From `data_extraction`, restore the same local files with
`python scripts/api_scripts/build_geo_dbs.py --restore --include-cell-lines`.

The local `input_data` folder holds ARCHS4 and MSigDB inputs,
curated cell-line CSVs and saved cohort reports, and saved analysis results.
DepMap sources, local R packages, cached Celligner code, and archived outputs live in
`local_rebuild_inputs`. See the [DepMap source notes](../local_rebuild_inputs/DepMap/broad_depmap_24Q4/README.md)
for the files used by a fresh Cell Lines audit.
