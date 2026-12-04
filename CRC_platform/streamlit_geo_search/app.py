"""GEOsift: a local, preview-only configuration builder for GEO discovery."""

from pathlib import Path
import sys

import streamlit as st
import yaml


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts" / "api_scripts"))
from fetch_geo_data import (  # noqa: E402
    DEFAULT_SEARCH_CONFIG,
    GEO_LIBRARY_SOURCES,
    GEO_LIBRARY_STRATEGY_GROUPS,
    build_search_query,
    normalize_seq_text,
    resolve_library_filter,
    validate_search_config,
)


# NCBI's public GEO Series types: https://www.ncbi.nlm.nih.gov/geo/summary/
# The discovery script accepts one Series type per search.
GEO_SERIES_TYPES = (
    "Expression profiling by high throughput sequencing",
    "Expression profiling by array",
    "Expression profiling by genome tiling array",
    "Expression profiling by SAGE",
    "Expression profiling by MPSS",
    "Expression profiling by RT-PCR",
    "Expression profiling by SNP array",
    "Genome variation profiling by array",
    "Genome variation profiling by genome tiling array",
    "Genome variation profiling by high throughput sequencing",
    "Genome variation profiling by SNP array",
    "Genome binding/occupancy profiling by array",
    "Genome binding/occupancy profiling by genome tiling array",
    "Genome binding/occupancy profiling by high throughput sequencing",
    "Genome binding/occupancy profiling by SNP array",
    "Methylation profiling by array",
    "Methylation profiling by genome tiling array",
    "Methylation profiling by high throughput sequencing",
    "Methylation profiling by SNP array",
    "Protein profiling by protein array",
    "Protein profiling by Mass Spec",
    "SNP genotyping by SNP array",
    "Non-coding RNA profiling by array",
    "Non-coding RNA profiling by genome tiling array",
    "Non-coding RNA profiling by high throughput sequencing",
    "Third-party reanalysis",
    "Other",
)
MAJOR_CATEGORIES = tuple(GEO_LIBRARY_STRATEGY_GROUPS)
SUBCATEGORY_PARENTS = {
    group: category
    for category, groups in GEO_LIBRARY_STRATEGY_GROUPS.items()
    for group in groups
}
NATIVE_STRATEGIES = tuple(
    strategy
    for groups in GEO_LIBRARY_STRATEGY_GROUPS.values()
    for strategies in groups.values()
    for strategy in strategies
)
STRATEGY_KEYS = (
    "search_strategy_categories",
    "search_strategy_subcategories",
    "search_strategy_native",
)
STRATEGY_RECOMMENDATIONS = Path(__file__).resolve().with_name("library_strategy_recommendations.yaml")
SHOW_ALL_STRATEGIES_KEY = "search_show_all_strategies"
ALL_STRATEGY_SELECTORS = dict(zip(STRATEGY_KEYS, (
    MAJOR_CATEGORIES, tuple(SUBCATEGORY_PARENTS), NATIVE_STRATEGIES,
)))
DEFAULT_LIMIT = 10


def load_strategy_recommendations(path=STRATEGY_RECOMMENDATIONS):
    """Load a local, editable knowledge map and resolve it to native GEO values."""
    with path.open(encoding="utf-8-sig") as stream:
        mapping = yaml.safe_load(stream)
    if not isinstance(mapping, dict):
        raise ValueError(f"{path}: expected a mapping of library sources to strategy selectors.")
    recommendations = {}
    for source, selectors in mapping.items():
        if source not in GEO_LIBRARY_SOURCES:
            raise ValueError(f"{path}: unknown library source {source!r}.")
        if selectors is None:
            continue
        if not isinstance(selectors, list) or not selectors:
            raise ValueError(f"{path}: {source} requires a nonempty selector list or null.")
        recommendations[source] = frozenset(resolve_library_filter(path, "library_strategy", selectors))
    return recommendations


def recommended_strategies(sources, recommendations):
    """Use the union of selected sources; don't narrow uncurated combinations."""
    if not sources or any(source not in recommendations for source in sources):
        return None
    return frozenset().union(*(recommendations[source] for source in sources))


def strategy_selector_options(recommended, current_values):
    """Narrow menus at all levels while preserving previously chosen selectors."""
    if recommended is None:
        return ALL_STRATEGY_SELECTORS.copy(), []
    visible_groups = {
        group for groups in GEO_LIBRARY_STRATEGY_GROUPS.values()
        for group, strategies in groups.items() if recommended.intersection(strategies)
    }
    visible_categories = {SUBCATEGORY_PARENTS[group] for group in visible_groups}
    visible = dict(zip(STRATEGY_KEYS, (visible_categories, visible_groups, recommended)))
    options, retained = {}, []
    for key, all_values in ALL_STRATEGY_SELECTORS.items():
        selected = set(current_values.get(key, ()))
        options[key] = tuple(value for value in all_values if value in visible[key] or value in selected)
        retained.extend(value for value in all_values if value in selected and value not in visible[key])
    return options, retained


def widget_defaults(config_path=DEFAULT_SEARCH_CONFIG):
    """Read the real search defaults without changing the configuration file."""
    with config_path.open(encoding="utf-8-sig") as stream:
        raw = yaml.safe_load(stream)
    resolved = validate_search_config(raw, config_path)
    assay = next(
        (value for value in GEO_SERIES_TYPES if value.casefold() == resolved["assay"].casefold()),
        resolved["assay"],
    )
    defaults = {
        "search_species": resolved["species"],
        "search_experiment_type": assay,
        "search_terms": resolved["search_terms"],
        "search_library_source": resolved.get("library_source", []),
        **{key: [] for key in STRATEGY_KEYS},
        SHOW_ALL_STRATEGIES_KEY: False,
        "search_limit": DEFAULT_LIMIT,
    }
    # Preserve the original granularity of any saved strategy selectors.
    selector_levels = {
        normalize_seq_text(value): (key, value)
        for key, values in zip(STRATEGY_KEYS, (MAJOR_CATEGORIES, SUBCATEGORY_PARENTS, NATIVE_STRATEGIES))
        for value in values
    }
    saved = raw.get("library_strategy") or []
    for selector in [saved] if isinstance(saved, str) else saved:
        key, label = selector_levels[normalize_seq_text(selector)]
        if label not in defaults[key]:
            defaults[key].append(label)
    return defaults


def draft_configuration(values):
    """Build a YAML-compatible draft and validate it with the discovery script."""
    terms = list(dict.fromkeys(term.strip() for term in values["search_terms"] if term.strip()))
    selectors = list(dict.fromkeys(value for key in STRATEGY_KEYS for value in values[key]))
    draft = {
        "species": values["search_species"].strip(),
        "assay": values["search_experiment_type"],
        "search_terms": terms,
        "library_source": list(values["search_library_source"]),
        "library_strategy": selectors,
    }
    return draft, validate_search_config(draft)


def configuration_yaml(draft, limit):
    # The limit is a CLI argument, not a field accepted by geo_search.yaml.
    return (
        "# GEO discovery configuration — preview only\n"
        f"# Retrieval limit (CLI --limit): {limit}\n"
        + yaml.safe_dump(draft, sort_keys=False, allow_unicode=True)
    )


def source_label(value):
    return "Viral RNA" if value == "VIRAL RNA" else value.capitalize()


def section_header(number, title, scope):
    # These labels are static, not user-supplied HTML.
    st.markdown(
        f'<div class="section-heading"><span class="section-number">{number}</span>'
        f'<span class="section-title">{title}</span><span class="scope-tag">{scope}</span></div>',
        unsafe_allow_html=True,
    )


def render():
    st.set_page_config(
        page_title="GEOsift | CRC Study Atlas",
        page_icon="🧬",
        layout="wide",
        initial_sidebar_state="collapsed",
    )
    st.markdown(
        """
        <style>
        .block-container {max-width: 1440px; padding-top: 2.25rem; padding-bottom: 3rem;}
        .atlas-kicker {font-size: .72rem; letter-spacing: .15em; font-weight: 750;
          color: #087f86; margin-bottom: .45rem;}
        .atlas-title {font-size: clamp(1.85rem, 3vw, 2.65rem); font-weight: 750;
          line-height: 1.13; letter-spacing: -.035em; margin: 0 0 .5rem;}
        .atlas-description {max-width: 780px; color: #64748b; font-size: .99rem;
          line-height: 1.5; margin-bottom: .15rem;}
        .preview-banner {display:flex; align-items:center; gap:.55rem; padding:.68rem .85rem;
          border:1px solid #b8e2dc; background:#ecf8f5; color:#11665c; border-radius:9px;
          font-size:.84rem; font-weight:600; margin: .15rem 0 .2rem;}
        .preview-dot {height:8px; width:8px; background:#169481; border-radius:50%; flex:none;}
        .section-heading {display:flex; align-items:center; gap:.55rem; flex-wrap:wrap; margin-bottom:.15rem;}
        .section-number {display:inline-flex; justify-content:center; align-items:center; min-width:32px;
          height:30px; padding:0 .25rem; font-size:.76rem; font-weight:700; border-radius:8px;
          background:#e1f1f1; color:#087f86; font-variant-numeric:tabular-nums;}
        .section-title {font-size:1.14rem; font-weight:700; letter-spacing:-.015em;}
        .scope-tag {font-size:.66rem; color:#52657a; border:1px solid #dce5ed; padding: 3px 7px;
          border-radius:99px; background:#f3f6fa; font-weight:650; margin-left:auto; white-space:nowrap;}
        .st-key-gse_panel, .st-key-gsm_panel, .st-key-limit_panel, .st-key-review_panel {
          border-radius:14px; background:#ffffff;}
        [data-testid="stMetricValue"] {font-size:1.6rem; font-weight:650;}
        @media (max-width: 700px) {.block-container {padding-top: 1.2rem; padding-left: .85rem;
          padding-right:.85rem;} .scope-tag {margin-left:0;}}
        </style>
        """,
        unsafe_allow_html=True,
    )
    try:
        defaults = widget_defaults()
        recommendations = load_strategy_recommendations()
    except (OSError, ValueError, yaml.YAMLError) as error:
        st.error(f"Cannot load the search configuration or recommendation map: {error}")
        st.stop()

    def reset_defaults():
        for key, value in defaults.items():
            st.session_state[key] = list(value) if isinstance(value, list) else value

    for key, value in defaults.items():
        if key not in st.session_state:
            st.session_state[key] = list(value) if isinstance(value, list) else value

    header, action = st.columns([5, 1], vertical_alignment="center")
    with header:
        st.markdown(
            '<div class="atlas-kicker">CRC STUDY ATLAS &nbsp;/&nbsp; DISCOVERY</div>'
            '<h1 class="atlas-title">GEOsift</h1>'
            '<div class="atlas-description">Build, refine, and preview your GEO search. Define the study '
            'and sample-level criteria before retrieving data.</div>',
            unsafe_allow_html=True,
        )
    with action:
        st.button("Reset defaults", key="reset_search", icon=":material/restart_alt:",
                  on_click=reset_defaults, width="stretch")
    st.markdown(
        '<div class="preview-banner"><span class="preview-dot"></span>'
        'Preview mode — no NCBI requests, downloads, or catalog updates.</div>',
        unsafe_allow_html=True,
    )

    inputs, preview = st.columns([1.65, 1], gap="large")
    with inputs:
        with st.container(border=True, key="gse_panel"):
            section_header("01", "Study search (GSE)", "REQUIRED · NCBI QUERY")
            st.caption("These fields build the initial GEO Series search.")
            organism, assay_col = st.columns([1, 1.8])
            with organism:
                st.text_input("Species / organism", key="search_species", placeholder="Homo sapiens",
                              help="One organism, matching the current discovery script.")
            with assay_col:
                choices = tuple(dict.fromkeys((*GEO_SERIES_TYPES, defaults["search_experiment_type"])))
                st.selectbox("Experiment type", choices, key="search_experiment_type",
                             help="One GEO Series type. The options follow NCBI's public Series types.")
            st.multiselect(
                "Search terms", options=defaults["search_terms"], key="search_terms",
                accept_new_options=True, placeholder="Type a disease-related phrase and press Enter",
                help="Add or remove phrases. The script combines them with OR across indexed GEO fields.",
            )
            st.caption("Terms are combined with **OR**; the organism and experiment type are combined with **AND**.")

        with st.container(border=True, key="gsm_panel"):
            section_header("02", "Library filters (GSM)", "OPTIONAL · AFTER RETRIEVAL")
            st.caption("Narrow studies using the reported library metadata of their linked samples.")
            sources = st.multiselect(
                "Library source", GEO_LIBRARY_SOURCES, key="search_library_source",
                format_func=source_label, placeholder="Any library source",
                help="Select one or more reported GSM library sources. Leave blank for no source filter.",
            )
            st.markdown("**Library strategy**")
            show_all = st.checkbox("Show all strategies", key=SHOW_ALL_STRATEGIES_KEY,
                                   help="Display the entire GEO vocabulary, including values outside the curated recommendations.")
            recommended = recommended_strategies(sources, recommendations)
            narrowed = recommended is not None and not show_all
            menu_values = recommended if narrowed else None
            options, retained = strategy_selector_options(menu_values, st.session_state)
            if narrowed:
                st.caption(f"**{len(recommended)} of {len(NATIVE_STRATEGIES)} strategies recommended** for your selected sources. "
                           "Knowledge-based guidance, not an NCBI compatibility rule.")
            elif show_all:
                st.caption(f"All {len(NATIVE_STRATEGIES)} strategies are available; recommendations are overridden.")
            elif sources:
                st.caption(f"A selected source has no curated recommendation. All {len(NATIVE_STRATEGIES)} strategies remain available.")
            else:
                st.caption(f"Choose a library source to narrow recommendations. All {len(NATIVE_STRATEGIES)} strategies are available.")
            if retained:
                st.warning("Existing selections outside the recommendations have been retained: " + ", ".join(retained) + ".")
            st.caption("Select at any level. All selections are combined with OR and overlapping strategies are deduplicated.")
            if narrowed:
                st.caption("A category or subcategory still selects its full group. Choose exact values to select only individual recommended strategies.")
            categories, groups = st.columns(2)
            with categories:
                st.multiselect("Major category", options[STRATEGY_KEYS[0]], key=STRATEGY_KEYS[0],
                               placeholder="Choose a major category")
            with groups:
                st.multiselect("Subcategory", options[STRATEGY_KEYS[1]], key=STRATEGY_KEYS[1],
                               placeholder="Choose a subcategory",
                               help="Choose a biological subcategory, such as Conventional RNA-seq.")
            st.multiselect("Exact GEO library strategy", options[STRATEGY_KEYS[2]], key=STRATEGY_KEYS[2],
                           placeholder="Choose individual strategies, e.g. RNA-Seq or scRNA-seq")
            browse_values = recommended if narrowed else set(NATIVE_STRATEGIES)
            browse_rows = [
                {"Category": category, "Subcategory": group,
                 "Reported strategy": ", ".join(value for value in strategies if value in browse_values)}
                for category, group_map in GEO_LIBRARY_STRATEGY_GROUPS.items()
                for group, strategies in group_map.items()
                if browse_values.intersection(strategies)
            ]
            with st.expander(f"Browse {len(browse_values)} recommended strategies" if narrowed
                             else f"Browse all {len(NATIVE_STRATEGIES)} strategies"):
                st.caption(f"{len({row['Category'] for row in browse_rows})} major categories · {len(browse_rows)} subcategories")
                st.table(browse_rows)

        with st.container(border=True, key="limit_panel"):
            section_header("03", "Retrieval settings", "RUN OPTION")
            limit, note = st.columns([1, 1.8], vertical_alignment="center")
            with limit:
                st.number_input("Maximum eligible studies", min_value=1, max_value=10000, step=1,
                                key="search_limit", help="Corresponds to the script's --limit option.")
            with note:
                st.caption("The limit controls the future number of accepted studies, not the API's batch size.")

    with preview:
        with st.container(border=True, key="review_panel"):
            section_header("04", "Search preview", "LOCAL DRAFT")
            st.caption("Live preview of your parameters. Nothing is executed.")
            try:
                draft, resolved = draft_configuration(st.session_state)
            except ValueError as error:
                st.warning(str(error))
                st.button("Run GEO search", type="primary", disabled=True, width="stretch")
                return

            sources = resolved.get("library_source", [])
            strategies = resolved.get("library_strategy", [])
            metrics = st.columns(3)
            metrics[0].metric("Phrases", len(resolved["search_terms"]))
            metrics[1].metric("Sources", len(sources) if sources else "Any")
            metrics[2].metric("Strategies", len(strategies) if strategies else "Any")

            query_tab, yaml_tab = st.tabs(["Entrez query", "YAML settings"])
            export = configuration_yaml(draft, st.session_state["search_limit"])
            with query_tab:
                st.caption("GSE criteria · parameters sent in a future ESearch request")
                st.code(build_search_query(resolved), language=None, wrap_lines=True)
                st.markdown("**GSM criteria · evaluated locally**")
                st.markdown("Library source")
                st.caption(", ".join(map(source_label, sources)) if sources else "Any — no source filter")
                st.markdown("Library strategy")
                st.caption(", ".join(strategies) if strategies else "Any — no strategy filter")
                st.info("When both library filters are enabled, at least one same GSM must match both. "
                        "CRC relevance and cohort screening remain separate.", icon=":material/info:")
            with yaml_tab:
                st.caption("Compatible with the existing discovery script. The original YAML is unchanged.")
                st.code(export, language="yaml", wrap_lines=True)

            st.caption(f"Future retrieval quota: **{st.session_state['search_limit']:,} eligible studies**.")
            st.button("Run GEO search", key="run_search_disabled", type="primary", disabled=True,
                      icon=":material/search:", width="stretch",
                      help="Execution is intentionally disabled in this prototype.")
            st.download_button("Export configuration (YAML)", data=export, file_name="geo_search.yaml",
                               mime="application/yaml", icon=":material/download:", width="stretch",
                               on_click="ignore", help="Download a draft without modifying the project's YAML.")
            st.caption("No study or sample records are read or changed by this form.")

    st.caption("GEO Series type options: [NCBI GEO summary](https://www.ncbi.nlm.nih.gov/geo/summary/). "
               "Library vocabulary: the project's discovery script.")


if __name__ == "__main__":
    render()
