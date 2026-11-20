"""Read-only queries for the Cell Lines explorer."""

import json
from contextlib import closing
from pathlib import Path
import re
import sqlite3
from urllib.parse import parse_qs


DATABASE = Path(__file__).resolve().parent / "data" / "cell_lines.sqlite"
COHORT_AUDIT_DIR = DATABASE.parents[2] / "input_data" / "cell_line_inputs"
COHORT_AUDIT_FILE = "cohort_audit.json"
# Keep the report keys used by the existing SQLite snapshots.
CATALOG_REPORT = "comparison_summary.json"
COVERAGE_REPORT = "broad_95_colorectal_drug_screen_coverage.csv"
COHORT_REPORTS_VERSION = 2
PAGE_SIZE = 50

MODEL_COLUMNS = (
    "depmap_model_id", "sanger_model_id", "model_name", "cellosaurus_id",
    "model_type", "origin_category", "reviewed_collection_site",
    "origin_review_note", "origin_review_source", "broad_sample_collection_site",
    "sanger_sample_site", "broad_oncotree_primary_disease", "broad_oncotree_subtype",
    "sanger_msi_status", "broad_growth_pattern", "sanger_growth_properties",
    "broad_patient_id", "broad_age_at_sampling", "broad_sex",
)

RESPONSE_METRICS = {
    "GDSC2": ("gdsc2_ln_ic50", "ln(IC50 in µM)"),
    "CCLE": ("ccle_ic50_um", "IC50 (µM)"),
    "PRISM": ("prism_ic50", "IC50 (µM)"),
    "CTRPv2": ("ctrpv2_ln_ic50", "ln(IC50 in µM)"),
}

COHORT_EXCLUSIONS = {
    "ACH-000467": {
        "reason": "Cellosaurus identifies HCC-56 as a derivative of the gastric cancer line HSC-57.",
        "source": "https://www.cellosaurus.org/CVCL_2917",
    },
}
AUDIT_IC50_COLUMNS = {
    "GDSC2": "gdsc2_numeric_ln_ic50_rows",
    "CCLE": "ccle_numeric_ic50_rows",
    "PRISM": "prism_19q4_secondary_numeric_ic50_rows",
    "CTRPv2": "ctrpv2_refit_numeric_ln_ic50_rows",
}

# The keys are the exact (GDSC2 drug ID, source drug label) pairs. The
# names come from PubChem NSC lookups. Sanger's compound annotations leave
# the synonyms blank for these entries, so the cross-references are provisional.
GDSC2_POSSIBLE_PUBCHEM_MATCHES = {
    ("1824", "123138"): (
        (275977, "L-Cysteine, S-[(4-chlorophenyl)diphenylmethyl]-"),
    ),
    ("1820", "123829"): (
        (276258, "2,2-dichloro-N-[6-[(2,2-dichloroacetyl)amino]-7-methoxy-9H-fluoren-2-yl]acetamide"),
    ),
    ("1836", "150412"): (
        (289018, "4-[(3-Methylbut-2-en-1-yl)amino]-7-pentofuranosyl-7h-pyrrolo[2,3-d]pyrimidine-5-carbonitrile"),
    ),
    ("1826", "50869"): (
        (242314, "1,3-Benzodioxol-5-yl-(3,4,5-trimethoxyphenyl)methanone"),
    ),
    ("1839", "615590"): (
        (24201990, "Platinum,2-cyclohexanediamine-N,N') bis[4-(2-hydroxyethyl)-1-piperazinepropanesulfonato-O)-, (SP-4-2)-"),
    ),
    ("1840", "630600"): (
        (5387999, "(3E,5E)-3,5-dibenzylidene-1-(2,2,2-trichloroacetyl)piperidin-4-one"),
        (6477062, "(3Z,5E)-3,5-dibenzylidene-1-(2,2,2-trichloroacetyl)piperidin-4-one"),
    ),
    ("1829", "667880"): (
        (9554738, "1-methyl-1-[2-[methyl-[[(E)-1-(2-pyridyl)ethylideneamino]carbamothioyl]amino]ethyl]-"
         "3-[(E)-1-(2-pyridyl)ethylideneamino]thiourea"),
    ),
    ("1828", "720427"): (
        (404249, "5-benzoyl-2-(4-nitrophenyl)-6-phenyl-1H-pyridazine-3,4-dione"),
    ),
    ("1832", "729189"): (
        (16766542, "dimethyl 2-[1-chloro-2-(2-hydroxyanilino)-2-sulfanylideneethylidene]-1,3-dithiole-4,5-dicarboxylate"),
    ),
    ("1833", "741909"): (
        (11821732, "1H-Indole-3-methanol, 1-[(4-chlorophenyl)methyl]-"),
    ),
    ("1834", "743380"): (
        (13288729, "{1-[(3-Chlorophenyl)methyl]-1H-indol-3-yl}methanol"),
    ),
    ("1821", "765771"): (
        (155815970, "N-(4-benzylphenyl)-3-(dimethylaminodiazenyl)indazole-1-carboxamide"),
    ),
    ("1844", "776928"): (
        (57547783, "N-[4-[(Z)-N-(diaminomethylideneamino)-C-propylcarbonimidoyl]phenyl]-"
         "5-methoxy-1H-indole-2-carboxamide"),
    ),
}


def open_snapshot():
    connection = sqlite3.connect(f"{DATABASE.as_uri()}?mode=ro", uri=True)
    connection.row_factory = sqlite3.Row
    return connection


def snapshot_ready():
    with closing(open_snapshot()) as db:
        return bool(db.execute(
            """SELECT EXISTS (SELECT rna_source FROM models)
                  AND EXISTS (SELECT gene_id FROM genes)
                  AND EXISTS (SELECT log2_tpm FROM expression)
                  AND EXISTS (SELECT response_scale FROM drug_responses)"""
        ).fetchone()[0])


def cohort_summary(db):
    origins = db.execute(
        """SELECT coalesce(origin_category, 'Unknown') AS label, count(*) AS models
           FROM models GROUP BY coalesce(origin_category, 'Unknown')
           ORDER BY models DESC, label"""
    )
    rna_sources = db.execute(
        """SELECT coalesce(rna_source, 'Unknown') AS label, count(*) AS models
           FROM models GROUP BY coalesce(rna_source, 'Unknown')
           ORDER BY models DESC, label"""
    )
    screens = db.execute(
        """SELECT source AS label, count(DISTINCT model_id) AS models
           FROM drug_responses GROUP BY source ORDER BY models DESC, label"""
    )
    return {
        "models": db.execute("SELECT count(*) FROM models").fetchone()[0],
        "genes": db.execute("SELECT count(*) FROM genes").fetchone()[0],
        "origins": [dict(row) for row in origins],
        "rna_sources": [dict(row) for row in rna_sources],
        "screens": [dict(row) for row in screens],
    }


def read_cohort_reports(audit_dir):
    with (audit_dir / COHORT_AUDIT_FILE).open(encoding="utf-8") as source:
        audit = json.load(source)
    columns = audit["coverage_columns"]
    # Match the string-valued coverage rows in existing SQLite snapshots.
    coverage = [dict(zip(columns, map(str, row), strict=True)) for row in audit["coverage"]]
    return {CATALOG_REPORT: audit["catalog"], COVERAGE_REPORT: coverage}


def cohort_selection(db):
    if db.execute("PRAGMA user_version").fetchone()[0] >= COHORT_REPORTS_VERSION:
        reports = {name: json.loads(payload) for name, payload in db.execute(
            "SELECT filename, payload FROM cohort_reports"
        )}
        if CATALOG_REPORT not in reports or COVERAGE_REPORT not in reports:
            raise ValueError("The cell-line database is missing its cohort reports.")
    else:
        reports = read_cohort_reports(COHORT_AUDIT_DIR)
    catalog = reports[CATALOG_REPORT]
    audited = sorted(reports[COVERAGE_REPORT], key=lambda row: row["cell_line_name"].casefold())
    audit_ids = {row["depmap_model_id"] for row in audited}
    if len(audit_ids) != len(audited) or len(audited) != catalog["colorectal_adenocarcinoma_cell_lines"]:
        raise ValueError("The coverage audit does not match the starting colorectal model list.")

    included = model_list(db, {})["items"]
    screens_by_model = {row["depmap_model_id"]: [] for row in included}
    for model_id, screen in db.execute("SELECT DISTINCT model_id, source FROM drug_responses ORDER BY source"):
        screens_by_model[model_id].append(screen)

    excluded = {"no_rna": [], "no_response": [], "no_ic50": [], "identity": []}
    eligible_ids = set()
    for row in audited:
        model_id = row["depmap_model_id"]
        screens = [screen for screen, column in AUDIT_IC50_COLUMNS.items() if int(row[column]) > 0]
        model = {
            "depmap_model_id": model_id,
            "model_name": row["cell_line_name"],
            "ic50_screens": screens,
            "prism_primary_values": int(row["prism_24q2_primary_viability_values"]),
        }
        if row["has_rna_in_either_checked_source"] != "True":
            excluded["no_rna"].append(model)
        elif row["has_any_response_in_checked_screens"] != "True":
            excluded["no_response"].append(model)
        elif not screens:
            excluded["no_ic50"].append(model)
        elif model_id in COHORT_EXCLUSIONS:
            excluded["identity"].append({**model, **COHORT_EXCLUSIONS[model_id]})
        else:
            eligible_ids.add(model_id)

    if eligible_ids != screens_by_model.keys() or not all(screens_by_model.values()):
        raise ValueError("The set of included models differs between the coverage audit and the app database.")

    return {
        "catalog_models": catalog["total_broad_models"],
        "colorectal_organoids": catalog["colorectal_adenocarcinoma_other_types"].get("Organoid", 0),
        "summary": cohort_summary(db),
        "included": [{
            "model_name": row["model_name"],
            "depmap_model_id": row["depmap_model_id"],
            "ic50_screens": screens_by_model[row["depmap_model_id"]],
        } for row in included],
        "excluded": excluded,
    }


def model_list(db, params):
    query = params.get("q", [""])[0].strip()
    origin = params.get("origin", [""])[0]
    msi = params.get("msi", [""])[0]
    rows = db.execute(
        """
        SELECT depmap_model_id, sanger_model_id, model_name, origin_category,
               broad_oncotree_subtype, sanger_msi_status
        FROM models
        WHERE (instr(lower(model_name), lower(:q)) > 0
               OR instr(lower(depmap_model_id), lower(:q)) > 0
               OR instr(lower(sanger_model_id), lower(:q)) > 0)
          AND (:origin = '' OR origin_category = :origin)
          AND (:msi = '' OR coalesce(sanger_msi_status, 'Unknown') = :msi)
        ORDER BY model_name COLLATE NOCASE, depmap_model_id
        """,
        {"q": query, "origin": origin, "msi": msi},
    )
    return {
        "items": [dict(row) for row in rows],
        "total": db.execute("SELECT count(*) FROM models").fetchone()[0],
    }


def paginated(db, select, source, order, bindings, page):
    total = db.execute(f"SELECT count(*) {source}", bindings).fetchone()[0]
    rows = db.execute(
        f"SELECT {select} {source} ORDER BY {order} LIMIT ? OFFSET ?",
        (*bindings, PAGE_SIZE, (page - 1) * PAGE_SIZE),
    )
    return {"items": [dict(row) for row in rows], "total": total,
            "page": page, "page_size": PAGE_SIZE}


def expression_page(db, model_id, query, page):
    return paginated(
        db,
        "g.gene_id, g.gene_symbol, g.ensembl_gene_id, e.log2_tpm",
        """FROM expression AS e JOIN genes AS g USING (gene_id)
           WHERE e.model_id = ?
             AND (instr(lower(g.gene_symbol), lower(?)) > 0
                  OR instr(lower(g.ensembl_gene_id), lower(?)) > 0
                  OR instr(lower(g.gene_id), lower(?)) > 0)""",
        "g.gene_symbol COLLATE NOCASE, g.gene_id",
        (model_id, query, query, query),
        page,
    )


def response_page(db, model_id, query, screen, page):
    term = query.casefold()
    name_matches = [
        key for key, names in GDSC2_POSSIBLE_PUBCHEM_MATCHES.items()
        if term and any(term in name.casefold() for _, name in names)
    ]
    pubchem_filter = ""
    pubchem_bindings = ()
    if name_matches:
        pairs = ", ".join("(?, ?)" for _ in name_matches)
        pubchem_filter = f"OR (source = 'GDSC2' AND (drug_id, drug_name) IN (VALUES {pairs}))"
        pubchem_bindings = tuple(value for key in name_matches for value in key)

    payload = paginated(
        db,
        """response_id, source, drug_id, drug_name, drug_name_original,
           target_annotation, pathway_name, mechanism, response_value, response_scale, auc""",
        f"""FROM drug_responses WHERE model_id = ?
           AND (? = '' OR source = ?)
           AND (instr(lower(drug_name), lower(?)) > 0
                OR instr(lower(coalesce(drug_name_original, '')), lower(?)) > 0
                OR instr(lower(coalesce(drug_id, '')), lower(?)) > 0
                {pubchem_filter})""",
        "drug_name COLLATE NOCASE, source, response_id",
        (model_id, screen, screen, query, query, query, *pubchem_bindings),
        page,
    )
    for row in payload["items"]:
        if row["source"] == "GDSC2":
            candidates = GDSC2_POSSIBLE_PUBCHEM_MATCHES.get((row["drug_id"], row["drug_name"]))
            if candidates:
                row["possible_pubchem_matches"] = [
                    {"cid": cid, "name": name} for cid, name in candidates
                ]
    return payload


def cell_line_response(path, query_string):
    """Return the JSON payload and HTTP status for a Cell Lines route."""
    summary = path == "/api/cell-lines/summary"
    selection = path == "/api/cell-lines/cohort"
    match = re.fullmatch(r"/api/cell-lines(?:/(ACH-\d{6})(?:/(expression|drug-responses))?)?", path)
    if not (summary or selection or match):
        return {"error": "Cell line or route not found."}, 404
    params = parse_qs(query_string)
    page_value = params.get("page", ["1"])[0]
    if not re.fullmatch(r"[1-9]\d{0,5}", page_value):
        return {"error": "Page must be a positive integer."}, 400
    if not DATABASE.is_file():
        return {"error": "The cell-line database is missing. Run python scripts/depmap/build_cell_lines_db.py."}, 503

    with closing(open_snapshot()) as db:
        if summary:
            return cohort_summary(db), 200
        if selection:
            return cohort_selection(db), 200
        model_id, dataset = match.groups()
        if not model_id:
            return model_list(db, params), 200
        model = db.execute("SELECT * FROM models WHERE depmap_model_id = ?", (model_id,)).fetchone()
        if model is None:
            return {"error": "Cell line not found in the colorectal collection."}, 404
        query = params.get("q", [""])[0].strip()
        page = int(page_value)
        if dataset == "expression":
            return expression_page(db, model_id, query, page), 200
        if dataset == "drug-responses":
            screen = params.get("source", [""])[0]
            return response_page(db, model_id, query, screen, page), 200
        return dict(model), 200
