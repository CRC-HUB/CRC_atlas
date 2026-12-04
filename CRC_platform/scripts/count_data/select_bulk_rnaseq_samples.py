"""Index the human H5 columns that contain bulk gene-expression RNA-seq counts."""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import gzip
from pathlib import Path
import re
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts" / "api_scripts"))
sys.path.insert(0, str(ROOT / "app"))

import assay_classification as atlas
import fetch_geo_data as geo


BULK_TYPES = {"Bulk RNA-seq", "Strand-specific bulk RNA-seq"}
BULK = "Bulk RNA-seq"
QUANTSEQ = "QuantSeq"
SPECIAL_COUNTS = {"trf_reads_by_unique_locus", "fractional_small_rna_counts"}
BULK_LABELS = {geo.BULK_SEQ, geo.CATALOG_BULK_SEQ}
POLYA = re.compile(r"\b(?:poly\s*\(?a\)?|mrna)\b", re.I)
GENE_COUNTS = re.compile(r"\b(?:counts? per gene|gene (?:read )?counts?)\b", re.I)
NAMED_LIBRARY = re.compile(r"^\s*(?:pol|merip|m6a[- ]exo)[- ]seq\s*[.,;]?\s*$", re.I)
PILOT_SPECIMENS = {"primary_tumor", "adjacent_normal"}
PILOT_REFERENCE = "GRCh38.p13"

READ_AXES = r"""
args <- commandArgs(trailingOnly = TRUE)
if (nzchar(args[3])) .libPaths(c(args[3], .libPaths()))
suppressPackageStartupMessages(library(rhdf5))
h5 <- args[1]
read <- function(key) as.vector(h5read(h5, key, native = TRUE))
samples <- data.frame(
    gsm = read("gsm"),
    gse = read("sample_metadata/gse"),
    organism = read("sample_metadata/organism"),
    count_source = read("sample_metadata/origin"),
    count_type = read("sample_metadata/count_type"),
    source_file = read("sample_metadata/source_file"),
    source_url = read("sample_metadata/source_url"),
    stringsAsFactors = FALSE
)
samples$h5_column_1based <- seq_len(nrow(samples))
studies <- data.frame(
    gse = read("study_coverage/gse"),
    seq_type_in_h5 = read("study_coverage/seq_type"),
    matrix_samples = as.integer(read("study_coverage/matrix_samples")),
    stringsAsFactors = FALSE
)
datasets <- h5ls(h5, recursive = FALSE, native = TRUE)
shape <- datasets$dim[datasets$name == "counts"]
stopifnot(
    !anyDuplicated(samples$gsm), !anyDuplicated(studies$gse),
    all(grepl("^GSM[0-9]+$", samples$gsm)), all(samples$organism == "Homo sapiens"),
    setequal(samples$gse, studies$gse),
    identical(studies$matrix_samples, as.integer(table(factor(samples$gse, levels=studies$gse)))),
    identical(shape, paste(length(read("genes")), nrow(samples), sep = " x "))
)
write.csv(samples, file.path(args[2], "samples.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(studies, file.path(args[2], "studies.csv"), row.names = FALSE, fileEncoding = "UTF-8")
"""

SAMPLE_FIELDS = (
    "gse", "gsm", "h5_column_1based", "organism", "assay_type", "assay_evidence", "metadata_source",
    "sample_title", "library_strategy", "library_source", "specimen_type", "sample_class", "cohort_group",
    "count_source", "count_type", "source_file", "source_url", "standardized_integer_counts",
    "pilot_group", "pilot_candidate",
)
STUDY_FIELDS = (
    "gse", "title", "seq_type", "h5_human_gsms", "selected_bulk_gsms", "conventional_bulk_gsms",
    "quantseq_gsms", "other_assay_gsms", "unresolved_gsms", "standardized_integer_gsms",
    "pilot_primary_tumor_gsms", "pilot_adjacent_normal_gsms", "pilot_candidate", "selection_notes",
)


def read_rows(path):
    with path.open(encoding="utf-8-sig", newline="") as source:
        return list(csv.DictReader(source))


def write_rows(path, fields, rows):
    with path.open("w", encoding="utf-8-sig", newline="") as target:
        writer = csv.DictWriter(target, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def read_h5_axes(args, folder):
    process = subprocess.run(
        [args.rscript, "--vanilla", "-", str(args.h5.resolve()), str(folder.resolve()), args.r_library],
        input=READ_AXES, text=True, encoding="utf-8", errors="replace", capture_output=True, check=False,
    )
    if process.returncode:
        raise RuntimeError(f"Could not read the human H5 with R/rhdf5:\n{process.stderr.strip()}")
    return read_rows(folder / "samples.csv"), read_rows(folder / "studies.csv")


def geo_records(accession, expected, cache_directories):
    # Prefer the newest cached record when both stages contain the same GSM.
    records = {}
    for directory in reversed(cache_directories):
        path = directory / f"{accession}.samples.soft.gz"
        if path.is_file():
            with gzip.open(path, mode="rt", encoding="utf-8") as source:
                records.update(geo.parse_samples(source.read(), expected))
    return records


def sample_metadata(saved, record):
    sample = dict(saved or {})
    for name, fields in geo.EXPORT_FIELDS.items():
        if value := geo.field_values(record or {}, fields):
            sample[name] = value
    if record:
        where = "GEO sample record + local labels" if saved else "GEO sample record"
    else:
        where = "Local GEO sample metadata" if saved else ""
    return sample, where


def study_assays(seq_type, gse, title):
    assignments = atlas.study_assays(seq_type, gse)
    assays = {item["assay_type"] for item in assignments}
    assays.update(component["assay_type"] for item in assignments for component in item["components"])
    if re.search(r"\bhypertribe\b", title, re.I):
        return {"HyperTRIBE"}
    return assays


def identify_assay(column, sample, assays):
    """Return the selected assay, evidence, and disposition for one GSM."""
    if not sample:
        return "", "GSM metadata unavailable", "unresolved"
    if column["count_type"] in SPECIAL_COUNTS:
        return "", f"Count type identifies {column['count_type']}", "other_assay"
    strategy = geo.rna_seq_strategy(sample)
    source = geo.normalize_seq_text(sample.get("library_source", ""))
    sample_type = geo.sample_catalog_seq_type(sample)
    ordinary_library = geo.bulk_sample_library(sample)
    title = sample.get("title", "")
    title_assay = geo.catalog_title_seq_type(title)
    ribo_input = bool(geo.RIBO_SEQ_INPUT_TITLE.match(title))
    sample_text = "\n".join(sample.get(field, "") for field in geo.SAMPLE_ASSAY_TEXT_FIELDS)
    sample_method = geo.processing_library_seq_type(sample, geo.normalize_seq_text(sample_text))
    if geo.is_ribo_seq(sample, strategy):
        return "", "GSM identifies a ribosome-profiling library", "other_assay"
    if source == "transcriptomic single cell" or strategy in {"scrnaseq", "singlecellrnaseq"}:
        return "", "GSM identifies a single-cell library", "other_assay"
    if sample_type not in BULK_LABELS | {geo.UNKNOWN_SEQ}:
        return "", f"GSM assay is {sample_type}", "other_assay"
    for line in sample.get("description", "").splitlines():
        if NAMED_LIBRARY.fullmatch(line):
            return "", f"GSM description identifies {line.strip()}", "other_assay"
    if sample_method not in BULK_LABELS | {geo.UNKNOWN_SEQ, "quant_seq"}:
        return "", f"GSM Data processing identifies {sample_method}", "other_assay"
    if title_assay not in BULK_LABELS | {geo.UNKNOWN_SEQ, "quant_seq"} and not ribo_input:
        return "", f"GSM title identifies {title_assay}", "other_assay"
    if source.startswith("genomic") or (strategy and strategy not in {"rnaseq", "bulkrnaseq", "other"}):
        return "", f"GSM library is {sample.get('library_strategy', '')}", "other_assay"

    if QUANTSEQ in assays or title_assay == "quant_seq" or sample_method == "quant_seq":
        if ordinary_library:
            return QUANTSEQ, "QuantSeq study or GSM with an RNA-Seq transcriptomic library", "selected"
    elif assays & BULK_TYPES:
        if ribo_input and ordinary_library:
            return BULK, "GEO title identifies the RNA input library of the ribosome-profiling study", "selected"
        if ordinary_library:
            independent_rna = geo.CATALOG_RNA_SEQ.search(
                geo.normalize_seq_text("\n".join((title, sample.get("description", ""))))
            )
            if independent_rna:
                return BULK, "GSM identifies RNA-seq and a transcriptomic library", "selected"
            if assays <= BULK_TYPES or "Whole-exome sequencing" in assays:
                return BULK, "GEO RNA-Seq and transcriptomic, consistent with the study assay", "selected"
        if sample_type in BULK_LABELS and sample_method in BULK_LABELS:
            return BULK, "GEO Data processing explicitly identifies the bulk RNA-seq library", "selected"
        return "", "GSM lacks distinguishing bulk-library evidence", "unresolved"
    elif (
        assays == {"Small RNA-seq"}
        and ordinary_library
        and POLYA.search(sample.get("molecule", ""))
        and GENE_COUNTS.search(sample.get("data_processing", ""))
    ):
        # Some Series-level labels refer to the subject of a perturbation,
        # while the measured GSM is a poly(A) mRNA expression library.
        return BULK, "GSM documents poly(A) RNA sequencing with per-gene counts", "selected"
    return "", f"Study assay is {', '.join(sorted(assays))}", "other_assay"


def standardized_counts(column, assay_type):
    return (
        assay_type == BULK
        and column["count_source"] == "ncbi_generated"
        and column["count_type"] == "integer_raw"
        and column["source_file"] == f"{column['gse']}_raw_counts_{PILOT_REFERENCE}_NCBI.tsv.gz"
    )


def select_samples(args, matrix_samples, matrix_studies):
    _, saved = geo.read_sample_export(args.sample_metadata)
    catalog = {row["gse"]: row for row in read_rows(args.study_metadata)}
    columns_by_study = defaultdict(list)
    for column in matrix_samples:
        columns_by_study[column["gse"]].append(column)
    selected, summary = [], []
    for study in matrix_studies:
        gse = study["gse"]
        series = catalog.get(gse, {})
        seq_type = series.get("seq_type", study["seq_type_in_h5"])
        title = series.get("title", "")
        assays = study_assays(seq_type, gse, title)
        columns = columns_by_study[gse]
        records = geo_records(gse, {row["gsm"] for row in columns}, args.geo_cache)
        study_selected = []
        audit = Counter()
        reasons = Counter()
        for column in columns:
            gsm = column["gsm"]
            sample, origin = sample_metadata(saved.get(gsm), records.get(gsm))
            assay, evidence, disposition = identify_assay(column, sample, assays)
            audit[disposition] += 1
            if disposition != "selected":
                reasons[evidence] += 1
                continue
            specimen = geo.sample_biological_type(sample)
            standard = standardized_counts(column, assay)
            group = specimen if standard and specimen in PILOT_SPECIMENS else ""
            study_selected.append({
                **column, "assay_type": assay, "assay_evidence": evidence, "metadata_source": origin,
                "sample_title": sample.get("title", ""), "library_strategy": sample.get("library_strategy", ""),
                "library_source": sample.get("library_source", ""), "specimen_type": specimen,
                "sample_class": sample.get("sample_class", ""), "cohort_group": sample.get("cohort_group", ""),
                "standardized_integer_counts": standard, "pilot_group": group,
            })

        groups = Counter(row["pilot_group"] for row in study_selected if row["pilot_group"])
        # The manifest records candidate labels. Distinct accessions by
        # themselves do not establish the replicate or patient design.
        pilot = all(groups[group] >= 2 for group in PILOT_SPECIMENS)
        for row in study_selected:
            row["pilot_candidate"] = pilot and bool(row["pilot_group"])
            if not pilot:
                row["pilot_group"] = ""
        selected.extend(study_selected)
        assay_counts = Counter(row["assay_type"] for row in study_selected)
        summary.append({
            "gse": gse, "title": title, "seq_type": seq_type, "h5_human_gsms": len(columns),
            "selected_bulk_gsms": audit["selected"], "conventional_bulk_gsms": assay_counts[BULK],
            "quantseq_gsms": assay_counts[QUANTSEQ], "other_assay_gsms": audit["other_assay"],
            "unresolved_gsms": audit["unresolved"],
            "standardized_integer_gsms": sum(row["standardized_integer_counts"] for row in study_selected),
            "pilot_primary_tumor_gsms": groups["primary_tumor"] if pilot else 0,
            "pilot_adjacent_normal_gsms": groups["adjacent_normal"] if pilot else 0,
            "pilot_candidate": pilot,
            "selection_notes": " | ".join(f"{reason} ({count})" for reason, count in reasons.most_common()),
        })

    selected.sort(key=lambda row: int(row["h5_column_1based"]))
    return selected, summary


def validate(matrix_samples, manifest, summary):
    assert manifest, "No samples met the bulk RNA-seq selection criteria"
    assert len(manifest) == len({row["gsm"] for row in manifest})
    assert len(manifest) == len({row["h5_column_1based"] for row in manifest})
    for row in manifest:
        column = matrix_samples[int(row["h5_column_1based"]) - 1]
        if any(row[field] != column[field] for field in ("gsm", "gse", "organism", "count_type", "count_source")):
            raise ValueError(f"Manifest is out of alignment at {row['gsm']}")
    assert sum(row["h5_human_gsms"] for row in summary) == len(matrix_samples)
    assert sum(row["selected_bulk_gsms"] for row in summary) == len(manifest)
    assert sum(row["pilot_primary_tumor_gsms"] + row["pilot_adjacent_normal_gsms"] for row in summary) == sum(
        row["pilot_candidate"] for row in manifest
    )
    for row in summary:
        assert row["selected_bulk_gsms"] + row["other_assay_gsms"] + row["unresolved_gsms"] == row["h5_human_gsms"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--h5", type=Path, default=ROOT / "output" / "geo_gene_counts.h5")
    parser.add_argument("--sample-metadata", type=Path, default=ROOT / "geo_sample_metadata.csv")
    parser.add_argument("--study-metadata", type=Path, default=ROOT / "Geo_studies_metadata.csv")
    parser.add_argument("--geo-cache", type=Path, action="append", help="Cached GSM SOFT directory, newest first.")
    parser.add_argument("--rscript", default=shutil.which("Rscript") or "Rscript")
    parser.add_argument("--r-library", default="", help="Extra R library directory for rhdf5.")
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    args.geo_cache = args.geo_cache or [ROOT / "output" / file / "geo" for file in (".geo_human_build", ".geo_726_build")]
    args.output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=args.output) as temporary:
        folder = Path(temporary)
        matrix_samples, matrix_studies = read_h5_axes(args, folder)
        manifest, summary = select_samples(args, matrix_samples, matrix_studies)
        validate(matrix_samples, manifest, summary)
        outputs = (
            ("bulk_rnaseq_samples.csv", SAMPLE_FIELDS, manifest),
            ("bulk_rnaseq_study_coverage.csv", STUDY_FIELDS, summary),
        )
        for filename, fields, rows in outputs:
            write_rows(folder / filename, fields, rows)
        for filename, _, _ in outputs:
            (folder / filename).replace(args.output / filename)
    print(f"Selected {len(manifest):,} bulk RNA-seq GSMs from {sum(row['selected_bulk_gsms'] > 0 for row in summary):,} studies.")
    print(f"Standardized counts: {sum(row['standardized_integer_counts'] for row in manifest):,} GSMs.")
    print(f"Pilot candidates: {sum(row['pilot_candidate'] for row in manifest):,} GSMs in "
          f"{sum(row['pilot_candidate'] for row in summary):,} studies.")
    print(f"Unresolved GSMs: {sum(row['unresolved_gsms'] for row in summary):,}.")
    print(f"Saved both CSVs in {args.output.resolve()}.")


if __name__ == "__main__":
    main()
