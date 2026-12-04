# GEOsift

GEOsift is a standalone, local Streamlit prototype for configuring the existing GEO discovery script. Nothing is retrieved or written to the study catalog. The search button is deliberately disabled.

From `CRC_platform`:

```powershell
cd streamlit_geo_search
python -m pip install -r requirements.txt
python -m streamlit run app.py
```

The local preview opens at `http://127.0.0.1:8501` by default. Starting from this directory applies the app's isolated Streamlit theme and local-only server configuration.

## Controls

| Field | Meaning |
| --- | --- |
| Species / organism | The single organism sent in the GSE query. |
| Experiment type | One of the 27 [NCBI GEO Series types](https://www.ncbi.nlm.nih.gov/geo/summary/). |
| Search terms | Editable phrases combined with `OR`. Type a new phrase and press Enter. |
| Library source | Optional native GSM source values. |
| Library strategy | Optional major categories, subcategories, or exact native strategies; selections combine with `OR`. Source-aware recommendations narrow these menus. |
| Maximum eligible studies | Future `--limit` value, not an Entrez query field. |

The preview uses the validation and library taxonomy from `scripts/api_scripts/fetch_geo_data.py` and initializes from `scripts/api_scripts/geo_search.yaml`. If both GSM library fields are selected, a future eligible study must have at least one GSM satisfying both of them. Export downloads a compatible YAML draft; it does not overwrite the existing configuration. The limit is included as a comment because it is a CLI option rather than a YAML field.

## Knowledge-based strategy recommendations

[`library_strategy_recommendations.yaml`](library_strategy_recommendations.yaml) is an editable, local source-to-strategy map. It uses biological knowledge and the existing GEO vocabulary rather than a downloaded metadata cohort. These recommendations are not official NCBI constraints.

- Selecting a mapped source narrows the major category, subcategory, and exact strategy menus. Selecting multiple mapped sources shows the union of their recommendations.
- **Show all strategies** restores the entire vocabulary. With no source selected, or when any selected source lacks a curated recommendation, all strategies remain available.
- Selections already made outside the recommendation are retained and highlighted rather than silently deleted.
- The meaning of category and subcategory selections is unchanged: each still expands to its complete original group. Choose exact strategy values when you want to use only individual recommendations. Recommendations never automatically add a strategy filter.
- The underlying discovery configuration and same-GSM matching logic are unchanged; the recommendation setting is not included in the exported search YAML.
