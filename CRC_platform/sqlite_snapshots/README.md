# App database snapshots

| Archive | App data |
| --- | --- |
| `geo_studies_and_samples.sqlite.gz` | GEO studies, samples, and study memberships |
| `cell_lines.sqlite.gz` | Cell-line metadata, expression, drug responses, and cohort coverage |

Docker restores the two archives to `app/data`, where the app reads them
as SQLite databases. From `CRC_platform`, restore the same local files with
`python scripts/api_scripts/build_geo_dbs.py --restore --include-cell-lines`.

When the combined GEO archive is absent, `--restore` can also combine a backup
pair of `geo_catalog.sqlite.gz` and `geo_samples.sqlite.gz`.

See the [analysis workflow instructions](../README.md) for the four prepared
files under `input_data` used by ssGSEA and GDSC2 training. The full ARCHS4
sources, MSigDB cache, and analysis results under that folder are local.
DepMap sources, local R packages, cached Celligner code, and archived outputs live in
`local_rebuild_inputs`. See the [DepMap source notes](../local_rebuild_inputs/DepMap/broad_depmap_24Q4/README.md)
for the files used by a fresh Cell Lines audit.
