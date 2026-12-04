"""Prepare downloaded GEO counts for a gene-by-GSM HDF5 matrix."""

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
from functools import lru_cache
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re
import unicodedata

import numpy as np
import pandas as pd

import fetch_geo_data as geo


GSM = re.compile(r"GSM\d+", re.I)
GENE_ID = re.compile(r"[1-9]\d*")
ENSEMBL_GENE = re.compile(r"(?<![A-Za-z0-9])(ENSG\d+|ENSMUSG\d+)(?:[._]\d+)?(?![A-Za-z0-9])", re.I)
ENSEMBL_TRANSCRIPT = re.compile(r"(?<![A-Za-z0-9])(ENST\d+|ENSMUST\d+)(?:\.\d+)?(?![A-Za-z0-9])", re.I)
NON_COUNT = re.compile(r"(?<![a-z])(?:tpm|fpkm|rpkm|cpm|log2fc|logfc|p.?val(?:ue)?|q.?val(?:ue)?|fdr|normalized|normalised|norm[_ ](?:read[_ ])?counts?)(?![a-z])", re.I)
TECHNICAL_ROW = re.compile(r"^(?:__|N_(?:unmapped|multimapping|noFeature|ambiguous)$)")
MATURE_MIRNA = re.compile(r"(hsa|mmu)-(miR|let)-([A-Za-z0-9]+)(?:-[35]p)?", re.I)
AMINO_ACID = dict(zip(
    ("Ala", "Arg", "Asn", "Asp", "Cys", "Gln", "Glu", "Gly", "His", "Ile",
     "Leu", "Lys", "Met", "Phe", "Pro", "Ser", "Thr", "Trp", "Tyr", "Val"),
    "ARNDCQEGHILKMFPSTWYV"
))
LIBRARY_PREFIX = re.compile(r"^(?:column[ _]name(?: in .+?\.[A-Za-z0-9.]+)?|library name)(?:\s*:\s*|\s+)(.+)$", re.I)
ANNOTATION = {
    "annotation", "chr", "chrom", "chromosome", "start", "end", "strand", "length",
    "genename", "genesymbol", "genetype", "genebiotype", "biotype", "genedescription",
    "description", "genechr", "genestart", "geneend", "genestrand", "genelength",
    "gene", "geneid", "entrezid", "transcriptid", "transcriptids", "genebase", "symbol", "tfamily",
    "basemean", "log2foldchange", "lfcse", "stat", "pvalue", "padj", "effectivelength",
}
GENE_LABEL = {
    "", "gene", "genes", "id", "idref", "geneid", "entrezid", "entrezgeneid", "feature",
    "geneuid", "genename", "genesymbol", "symbol", "ensembl", "ensemblid", "ensg",
    "ensemblgeneid", "entrez", "unigene", "targetid", "gn", "humanhgncgenename",
    "mirnaid", "mirname", "transcriptid", "accid", "trfid", "name", "rownames",
}


def read_csv(path, **options):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, **options))


def write_table(path, header, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def text_file(path):
    opener = gzip.open if path.suffix.casefold() == ".gz" else open
    with opener(path, mode="rb") as stream:
        marker = stream.read(2)
    encoding = "utf-16" if marker in {b"\xff\xfe", b"\xfe\xff"} else "utf-8-sig"
    return opener(path, mode="rt", encoding=encoding, errors="replace", newline="")


def read_metadata(build, accession):
    directory = build / "geo"
    with text_file(directory / f"{accession}.series.soft.gz") as source:
        series = source.read()
    with text_file(directory / f"{accession}.samples.soft.gz") as source:
        sample_text = source.read()
    ids = geo.series_values(series, "sample_id")
    samples = geo.parse_samples(sample_text, set(ids))
    files, _ = geo.extract_files(series.rstrip() + "\n" + sample_text, accession)
    return ids, samples, files


def write_json(path, data):
    temporary = path.with_suffix(path.suffix + ".part")
    temporary.write_text(json.dumps(data, ensure_ascii=False) + "\n", encoding="utf-8")
    temporary.replace(path)


def write_stage(build, row, genes, columns, values, *, source_features=None):
    accession = row["gse"]
    if len(genes) != len(set(genes)) or len(columns) != len({column["gsm"] for column in columns}):
        raise ValueError("A staged gene or sample axis contains duplicates")
    if any(not GSM.fullmatch(column["gsm"]) for column in columns):
        raise ValueError("A staged sample label is not a GSM accession")
    if not genes or not columns or values.shape != (len(genes), len(columns)):
        raise ValueError("The count dimensions do not match the gene and sample axes")
    if np.isinf(values).any() or (values < 0).any() or np.isnan(values).all(axis=0).any():
        raise ValueError("The counts contain invalid values or an empty sample column")

    axes = build / "axes"
    blocks = build / "blocks"
    axes.mkdir(exist_ok=True)
    blocks.mkdir(exist_ok=True)
    gene_axis = write_axis(axes, genes)
    binary = blocks / f"{accession}.f64"
    write_binary(binary, values)
    details = {}
    if source_features is not None and not source_features.empty:
        feature_binary = blocks / f"{accession}.features.f64"
        feature_axis = write_axis(axes, source_features.index.tolist())
        write_binary(feature_binary, source_features.to_numpy(dtype=np.float64))
        details = {"features_path": str(feature_axis.resolve()),
                   "feature_counts_path": str(feature_binary.resolve())}
    write_json(blocks / f"{accession}.json", {
        "gse": accession,
        "seq_type": row["seq_type"],
        "expected_samples": int(row["expected_samples"]),
        "genes_path": str(gene_axis.resolve()),
        "counts_path": str(binary.resolve()),
        "gene_count": len(genes),
        "columns": columns,
        "excluded_features": len(source_features) if source_features is not None else 0,
        **details,
    })


def write_axis(directory, identifiers):
    data = ("\n".join(identifiers) + "\n").encode("utf-8")
    path = directory / (sha256(data).hexdigest() + ".txt")
    try:
        with path.open("xb") as out:
            out.write(data)
    except FileExistsError:
        pass
    return path


def write_binary(binary, values):
    temporary = binary.with_suffix(".part")
    np.asarray(values.T, dtype="<f8", order="C").tofile(temporary)
    temporary.replace(binary)


def stage_ncbi(build, root, row):
    file = root / row["local_path"]
    table = pd.read_csv(file, sep="\t", dtype={"GeneID": str})
    labels = list(table.columns[1:])
    if table.columns[0] != "GeneID" or not labels or any(not GSM.fullmatch(label) for label in labels):
        raise ValueError("Unexpected NCBI gene or sample labels")
    if not table["GeneID"].map(lambda value: isinstance(value, str) and bool(GENE_ID.fullmatch(value))).all():
        raise ValueError("Unexpected NCBI GeneID")
    values = table.iloc[:, 1:].to_numpy(dtype=np.float64)
    if ((values != np.floor(values)) & ~np.isnan(values)).any():
        raise ValueError("The NCBI raw-count matrix contains fractional values")
    genes = ["NCBIGene:" + value for value in table["GeneID"]]
    columns = [
        {"gsm": label, "count_type": "integer_raw", "file": str(file.resolve()), "source_column": label,
                "sample_evidence": "GSM column header", "origin": "ncbi_generated", "url": row["download_url"],
                "count_evidence": row["evidence_basis"]}
        for label in labels
    ]
    write_stage(build, row, genes, columns, values)
    return len(columns)


def stage_ncbi_files(build, root, targets):
    ncbi = [row for row in targets if row["source"] == "ncbi_generated"]
    pending = [row for row in ncbi if not (build / "blocks" / f"{row['gse']}.json").is_file()]
    failures = {}
    with ThreadPoolExecutor(max_workers=4) as pool:
        tasks = {pool.submit(stage_ncbi, build, root, row): row["gse"] for row in pending}
        for index, task in enumerate(as_completed(tasks), len(ncbi) - len(pending) + 1):
            try:
                task.result()
            except (ValueError, OSError) as error:
                failures[tasks[task]] = str(error)
            if index % 50 == 0 or index == len(ncbi):
                print(f"{index}/{len(ncbi)} NCBI count tables checked.", flush=True)
    write_json(build / "ncbi_issues.json", failures)
    print(f"Staged {len(ncbi) - len(failures)} NCBI tables. {len(failures)} need review.", flush=True)
    return bool(failures)


def inspect_file(path, lines=8):
    result = []
    with text_file(path) as stream:
        for index, line in enumerate(stream):
            lead = line.lstrip(' "\t')
            if line.strip() and (not lead.startswith(("#", "%")) or lead.startswith("#ID\t")):
                result.append((index, line.rstrip("\r\n")))
                if len(result) == lines:
                    break
    raw_lines = [line for _, line in result]
    candidates = []
    for delimiter in ("\t", ",", ";"):
        parsed = list(csv.reader(raw_lines, delimiter=delimiter))
        widths = Counter(len(row) for row in parsed if len(row) > 1)
        count, width = max(((frequency, width) for width, frequency in widths.items()), default=(0, 0))
        candidates.append((count, width, delimiter, parsed))
    count, _, delimiter, parsed = max(candidates, key=lambda candidate: candidate[:2])
    if raw_lines and not count:
        return {"path": str(path.resolve()), "delimiter": "whitespace",
                "physical_lines": [index for index, _ in result],
                "rows": [line.split() for line in raw_lines]}
    return {"path": str(path.resolve()), "delimiter": delimiter,
            "physical_lines": [index for index, _ in result], "rows": parsed}


def inspect_files(build, root, targets):
    sheets_by_gse = {}
    sheets = build / "sheets.csv"
    if sheets.is_file():
        for sheet in read_csv(sheets):
            sheets_by_gse.setdefault(sheet["gse"], []).append(sheet)
    inventory = {}
    for row in targets:
        if row["source"] == "ncbi_generated":
            continue
        accession = row["gse"]
        sheets = sheets_by_gse.get(accession)
        tables = ([dict(inspect_file(Path(sheet["path"]), lines=40), sheet=sheet["sheet"]) for sheet in sheets]
                  if sheets else [inspect_file(root / row["local_path"])])
        if (build / "geo" / f"{accession}.samples.soft.gz").is_file():
            ids, samples, files = read_metadata(build, accession)
            sample_titles = {gsm: geo.field_values(fields, ("title",)) for gsm, fields in samples.items()}
        else:
            ids, sample_titles, files = [], {}, []
        inventory[accession] = {
            "tables": tables, "sample_ids": ids, "sample_titles": sample_titles,
            "files": files, "filename": row["filename"], "level": row["file_level"],
            "count_type": row["count_type"],
        }
    write_json(build / "inventory.json", inventory)
    print(f"Inspected {len(inventory)} submitter studies.", flush=True)
    return 0


def normalized(value):
    return re.sub(r"[^a-z0-9]", "", unicodedata.normalize("NFKD", value).casefold())


def put_alias(aliases, value, gsm):
    if 2 <= len(value) <= 150 and (key := normalized(value)):
        aliases[key].add(gsm)


def sample_aliases(samples, files):
    aliases = defaultdict(set)
    for gsm, fields in samples.items():
        put_alias(aliases, gsm, gsm)
        for field in ("title", "description"):
            for value in fields.get(field, []):
                put_alias(aliases, value, gsm)
                if match := LIBRARY_PREFIX.match(value):
                    identifier = match[1].strip()
                    for variant in label_variants(identifier):
                        put_alias(aliases, variant, gsm)
                    if sample := re.fullmatch(r"sample\s*(\d+)(?:\s+(.+))?", identifier, re.I):
                        put_alias(aliases, "S" + sample[1], gsm)
                        if sample[2]:
                            put_alias(aliases, sample[2], gsm)
                if match := re.fullmatch(r"Column_name_(.+)_in_.+", value, re.I):
                    put_alias(aliases, match[1], gsm)
                if match := re.fullmatch(r"(.+)_E[KQ]RN[0-9A-Z_-]+", value):
                    put_alias(aliases, match[1], gsm)
                for component in re.split(r"[\[\](),:;]", value):
                    put_alias(aliases, component.strip(), gsm)
        for item in fields.get("characteristics_ch1", []):
            key, sep, value = item.partition(":")
            if sep and any(part in key.casefold() for part in ("sample", "identifier", "alias", "file")):
                put_alias(aliases, value.strip(), gsm)
        for link in fields.get("relation", []):
            for accession in re.findall(r"\b(?:SRX|ERX|DRX|SRR|ERR|DRR)\d+\b", link):
                put_alias(aliases, accession, gsm)
    for file in files:
        gsm = file["accession"]
        if gsm in samples:
            for variant in label_variants(file["filename"])[1:]:
                put_alias(aliases, variant, gsm)
    return aliases


def label_variants(label):
    name = re.split(r"[/\\]", label.strip())[-1]
    stem = re.sub(r"(?i)^(?:GSM\d+[_-])|(?:\.gz|\.txt|\.tsv|\.csv)$", "", name)
    stem = re.sub(r"(?i)\.(?:txt|tsv|csv)$", "", stem)
    cleaned = re.sub(r"(?i)(?:\.genes\.results|\.isoforms\.results|\.bam|\.sbam)$", "", stem)
    cleaned = re.sub(r"(?i)(?:[._ -](?:read_count|counts?|readcount)|\(raw\)|_trimmed)$", "", cleaned)
    cleaned = re.sub(r"(?i)(?:[._-]?Aligned\.sortedByCoord\.out|\.sorted|_L\d+(?:_R\d+_\d+)?)$", "", cleaned)
    no_lane = re.sub(r"(?i)_S\d+$", "", cleaned)
    no_barcode = re.sub(r"(?i)_\d{4,}[A-Z]{2,}_[ACGT]{6,}$", "", no_lane)
    return list(dict.fromkeys((label.strip(), stem, cleaned, no_lane, no_barcode)))


def match_header(label, aliases, sample_ids):
    if NON_COUNT.search(label) or not label.strip():
        return None
    ids = {match.upper() for match in GSM.findall(label)} & sample_ids
    if len(ids) == 1:
        return next(iter(ids)), "GSM in source header"
    # A unique full sample title or an explicitly listed sample identifier.
    for name in label_variants(label):
        matches = aliases.get(normalized(name), set())
        if len(matches) == 1:
            return next(iter(matches)), "GEO sample title or declared identifier"
    return None


def numeric_value(value):
    try:
        return np.isfinite(float(value))
    except ValueError:
        return False


def possible_header(table, sample_ids, aliases):
    choices = []
    for i, original in enumerate(table["rows"][:-1]):
        next_rows = table["rows"][i + 1:i + 4]
        width = max(map(len, next_rows))
        labels = ([""] + original) if len(original) + 1 == width else original
        if len(labels) != width or width < 2:
            continue
        mapped = {j: match for j, label in enumerate(labels) if (match := match_header(label, aliases, sample_ids))}
        numeric_columns = [j for j in range(1, width)
                           if all(j < len(row) and (numeric_value(row[j]) or not row[j]) for row in next_rows)
                           and any(j < len(row) and numeric_value(row[j]) for row in next_rows)]
        keep = [j for j in numeric_columns if not NON_COUNT.search(labels[j])
                and normalized(labels[j]) not in ANNOTATION]
        names = [normalized(label) for label in labels]
        first_is_label = names[0] in GENE_LABEL or bool(set(names) & {"geneid", "entrezid", "ensemblgeneid"})
        value_count = sum(numeric_value(value) for value in labels[1:])
        if not keep or (value_count >= len(labels) - 1 and not mapped and not first_is_label):
            continue
        score = len(set(mapped) & set(keep)), int(first_is_label), len(keep), -i
        choices.append((score, {"labels": labels, "selected": keep,
                                "mapped": {j: mapped[j] for j in keep if j in mapped},
                                "start": table["physical_lines"][i] + 1}))
    return max(choices, key=lambda choice: choice[0])[1] if choices else None


def plan_series(build):
    inventory = json.loads((build / "inventory.json").read_text(encoding="utf-8"))
    plans = {}
    for accession, info in inventory.items():
        if info["level"] != "series":
            continue
        ids, samples, files = read_metadata(build, accession)
        aliases = sample_aliases(samples, files)
        options = []
        for table in info["tables"]:
            header = possible_header(table, set(ids), aliases)
            if header is not None:
                options.append(dict(header, path=table["path"], delimiter=table["delimiter"]))
        if options:
            best = max(options, key=lambda option: (len(option["mapped"]), len(option["selected"])))
            plans[accession] = best
    write_json(build / "series_plans.json", plans)
    complete = sum(len(plan["mapped"]) == len(plan["selected"]) and len(plan["mapped"]) == len(
        {result[0] for result in plan["mapped"].values()}) for plan in plans.values())
    print(f"Located {len(plans)} series tables, with {complete} fully mapped by explicit sample labels.")
    return 0


class GeneReference:
    """Resolve stable identifiers and unambiguous gene symbols within a species."""

    def __init__(self, directory):
        self.genes = {}
        self.official_symbols = defaultdict(set)
        self.synonyms = defaultdict(set)
        self.ensembl_to_ncbi = defaultdict(set)
        self.transcripts = {}
        self.isoform_symbols = set()
        self.archs4_symbols = defaultdict(set)
        self.annotation_symbols = defaultdict(set)
        for material in sorted(directory.glob("*.gene_info.gz")):
            with text_file(material) as stream:
                for row in csv.DictReader(stream, delimiter="\t"):
                    taxon, symbol = row["#tax_id"], row["Symbol"]
                    gene = "NCBIGene:" + row["GeneID"]
                    ensembl = sorted(set(ENSEMBL_GENE.findall(row["dbXrefs"])))
                    self.genes[gene] = (symbol, taxon, ensembl[0] if len(ensembl) == 1 else "")
                    self.isoform_symbols.add(symbol)
                    self.official_symbols[taxon, symbol].add(gene)
                    for synonym in row["Synonyms"].split("|"):
                        if synonym and synonym != "-":
                            self.synonyms[taxon, synonym].add(gene)
                    if len(ensembl) == 1:
                        self.ensembl_to_ncbi[ensembl[0].upper()].add(gene)
        if not self.genes:
            raise ValueError("No NCBI gene references are available")
        archs4 = directory / "archs4_gene_annotation.tsv"
        if archs4.is_file():
            for row in read_csv(archs4, delimiter="\t"):
                match = ENSEMBL_GENE.fullmatch(row["ensembl"])
                if match and row["symbol"]:
                    gene = self.ensembl(match[1].upper())
                    self.archs4_symbols[row["symbol"]].add(gene)
                    self.genes.setdefault(gene, (row["symbol"], "9606", match[1].upper()))
        transcripts = directory / "transcript_to_gene.tsv"
        if transcripts.is_file():
            for row in read_csv(transcripts, delimiter="\t"):
                self.transcripts[row["transcript"]] = row["gene"]
        annotations = directory / "gencode_aliases.tsv"
        if annotations.is_file():
            for row in read_csv(annotations, delimiter="\t"):
                gene = self.ensembl(row["ensembl"])
                self.annotation_symbols[row["taxon"], row["symbol"]].add(gene)
                self.isoform_symbols.add(row["symbol"])
                self.genes.setdefault(gene, (row["symbol"], row["taxon"], row["ensembl"]))

    def ensembl(self, accession):
        matches = self.ensembl_to_ncbi[accession]
        return next(iter(matches)) if len(matches) == 1 else accession

    def symbol(self, symbol, taxa):
        official = {value for taxon in taxa for value in self.official_symbols.get((taxon, symbol), ())}
        if len(official) == 1:
            return next(iter(official))
        if official:
            return None
        annotation = {value for taxon in taxa for value in self.annotation_symbols.get((taxon, symbol), ())}
        if len(annotation) == 1:
            return next(iter(annotation))
        if annotation:
            return None
        aliases = {value for taxon in taxa for value in self.synonyms.get((taxon, symbol), ())}
        if len(aliases) == 1:
            return next(iter(aliases))
        if not aliases and taxa == ("9606",) and len(self.archs4_symbols.get(symbol, ())) == 1:
            return next(iter(self.archs4_symbols[symbol]))
        return None

    @lru_cache(maxsize=500_000)
    def identifier(self, value, label, taxa):
        value = value.strip()
        if value in {"", "-", ".", "NA", "N/A", "NaN", "nan"} or TECHNICAL_ROW.search(value):
            return None
        ids = {accession.upper() for accession in ENSEMBL_GENE.findall(value)}
        if len(ids) == 1:
            accession = next(iter(ids))
            # The Y copy of a pseudoautosomal locus has a separate count row.
            return accession + "_PAR_Y" if "_PAR_Y" in value.upper() else self.ensembl(accession)
        if len(ids) > 1:
            return None
        if (composite := re.fullmatch(r"([^|]+)\|([1-9]\d*)", value)) and (
            gene := "NCBIGene:" + composite[2]
        ) in self.genes:
            return gene
        if GENE_ID.fullmatch(value):
            gene = "NCBIGene:" + value
            return gene if gene in self.genes or normalized(label) in {"entrezid", "entrezgeneid"} else None
        if transcripts := set(ENSEMBL_TRANSCRIPT.findall(value.upper())):
            converted = [self.transcripts.get(accession) for accession in transcripts]
            if all(converted) and len(set(converted)) == 1:
                return self.ensembl(converted[0])
            # Several source files identify the same gene symbol on each transcript.
            suffixes = set()
            for piece in value.split(","):
                if isoform := re.fullmatch(r"ENST\d+(?:\.\d+)?_(.+)", piece.strip(), re.I):
                    symbol = isoform[1]
                    if symbol not in self.isoform_symbols:
                        symbol = re.sub(r"-\d{3}$", "", symbol)
                    suffixes.add(symbol)
            if len(suffixes) == 1 and len(value.split(",")) == len(transcripts):
                return self.symbol(next(iter(suffixes)), taxa)
            return None
        if gene := self.symbol(value, taxa):
            return gene
        if "." in value and (gene := self.symbol(value.replace(".", "-"), taxa)):
            return gene
        # A standard mature miRNA name can identify a locus when the reference
        # contains a single gene with the corresponding official stem.
        if match := MATURE_MIRNA.fullmatch(value):
            species = ("9606",) if match[1].casefold() == "hsa" else ("10090",)
            stem = "MIR" if match[2].casefold() == "mir" else "MIRLET"
            return self.symbol(stem + match[3].upper(), species)
        return None


def study_taxa(row):
    taxa = []
    species = row["species"].casefold()
    if "homo sapiens" in species:
        taxa.append("9606")
    if "mus musculus" in species:
        taxa.append("10090")
    if not taxa:
        raise ValueError(f"Unsupported study species {row['species']}")
    return tuple(taxa)


def read_table(path, delimiter, start, width, fields):
    separator = r"\s+" if delimiter == "whitespace" else delimiter
    with text_file(path) as stream:
        frame = pd.read_csv(stream, sep=separator, header=None, names=list(range(width)),
                            usecols=sorted(fields), skiprows=start, dtype=str, keep_default_na=False)
    return frame


def feature_column(plan, reference, taxa, candidate_columns):
    original = inspect_file(Path(plan["path"]), lines=30)
    rows = [row for line, row in zip(original["physical_lines"], original["rows"])
            if line >= plan["start"]]
    candidates = []
    for index in candidate_columns:
        label = plan["labels"][index]
        values = [row[index] for row in rows if index < len(row)]
        stable = sum(bool(ENSEMBL_GENE.search(value)) for value in values)
        if not stable and normalized(label) not in GENE_LABEL and index != 0:
            continue
        if not stable and (not label.strip() or normalized(label) in {"id", "rownames"}) and (
            len(values) > 2 and all(value.isdecimal() for value in values)
            and int(values[0]) in (0, 1) and all(int(b) - int(a) == 1 for a, b in zip(values, values[1:]))
        ):
            continue
        mapped = sum(reference.identifier(value, label, taxa) is not None for value in values)
        if mapped:
            explicit = bool(label.strip()) and normalized(label) in GENE_LABEL
            candidates.append(((stable, explicit, mapped, -index), index))
    if not candidates:
        raise ValueError("Could not find a gene identifier column")
    return max(candidates)[1]


def canonical_counts(values, features, label, reference, taxa):
    features = list(features)
    matches = defaultdict(list)
    leftover = set()
    for index, raw in enumerate(features):
        if TECHNICAL_ROW.search(raw):
            continue
        if gene := reference.identifier(raw, label, taxa):
            matches[gene].append(index)
        else:
            leftover.add(index)

    recognized = {}
    for gene, indices in matches.items():
        if len(indices) == 1:
            recognized[gene] = values[indices[0], :]
            continue
        first, *other = indices
        if all(np.array_equal(values[first], values[index], equal_nan=True) for index in other):
            recognized[gene] = values[first, :]
            continue
        names = [features[index].strip() for index in indices]
        if (len(set(names)) == len(indices) and all(MATURE_MIRNA.fullmatch(name) for name in names)
                and len({re.sub(r"-[35]p$", "", name, flags=re.I) for name in names}) == 1
                and all(re.search(r"-[35]p$", name, re.I) for name in names)):
            # Distinct mature arms with one uniquely identified precursor locus.
            recognized[gene] = values[indices, :].sum(axis=0)
            leftover.update(indices)
            continue
        official, _, stable_id = reference.genes.get(gene, ("", "", gene))
        strong = [index for index in indices if features[index].strip() == official or (
            match := ENSEMBL_GENE.search(features[index])
        ) and match[1].upper() == stable_id]
        if len(strong) == 1:
            recognized[gene] = values[strong[0], :]
        leftover.update(set(indices) - set(strong if len(strong) == 1 else ()))

    if not recognized:
        raise ValueError("No count rows could be mapped to genes")
    selected = sorted(leftover)
    labels = [" ".join(features[index].split()) or "(empty feature label)" for index in selected]
    totals = Counter(labels)
    ordinal = Counter()
    for index, feature in enumerate(labels):
        ordinal[feature] += 1
        if totals[feature] > 1:
            labels[index] = f"{feature} (occurrence {ordinal[feature]})"
    source_features = pd.DataFrame(values[selected, :], index=labels)
    return list(recognized), np.stack(list(recognized.values())), source_features


def aggregate_features(values, table, instructions, reference, taxa):
    feature_ids = table[instructions["feature_column"]].str.strip()
    if feature_ids.eq("").any() or feature_ids.duplicated().any():
        raise ValueError("Aggregation requires distinct, nonempty source feature IDs")
    if instructions["mode"] == "transcript":
        label = instructions.get("gene_label", "entrezid")
        genes = [reference.identifier(value, label, taxa) for value in table[instructions["gene_column"]]]
    elif instructions["mode"] == "trf":
        genes = []
        for alignment in table[instructions["gene_column"]]:
            origins = [hit.split(",", 1)[0].strip() for hit in alignment.split(";*")]
            loci = set()
            for origin in origins:
                locus = None
                if hit := re.fullmatch(r"(?:pre_)?tRNA-([A-Za-z]{3})-([ACGT]{3})-(\d+)-(\d+)", origin):
                    if amino := AMINO_ACID.get(hit[1].title()):
                        symbol = f"TR{amino}-{hit[2]}{hit[3]}-{hit[4]}"
                        locus = reference.symbol(symbol, taxa)
                loci.add(locus)
            genes.append(next(iter(loci)) if None not in loci and len(loci) == 1 else None)

        # Distinct count rows for one sequence can represent alternative source loci.
        sequences = table[instructions["sequence_column"]]
        repeated = sequences.duplicated(keep=False).to_numpy()
        genes = [None if repeated[index] else gene for index, gene in enumerate(genes)]
    else:
        raise ValueError("Unsupported source feature aggregation")
    extra = pd.DataFrame(values, index=feature_ids)
    grouped = extra.groupby(genes, sort=False).sum(min_count=1)
    if grouped.empty:
        raise ValueError("No source features could be assigned to an unambiguous gene")
    return grouped.index.tolist(), grouped.to_numpy(), extra


def rows_as_counts(plan, assigned, row, reference, *, gene_column=None):
    taxa = study_taxa(row)
    sample_columns = sorted(assigned)
    if gene_column is None:
        gene_column = feature_column(plan, reference, taxa, set(range(len(plan["labels"]))) - set(sample_columns))
    fields = {gene_column, *sample_columns}
    aggregation = plan.get("aggregate_features")
    if aggregation:
        fields.update(value for key, value in aggregation.items() if key.endswith("_column"))
    table = read_table(Path(plan["path"]), plan["delimiter"], plan["start"], len(plan["labels"]), fields)
    if footer := plan.get("footer_feature"):
        footers = table.index[table[gene_column] == footer].tolist()
        if footers != [len(table) - 1]:
            raise ValueError("The documented count-table footer is missing or occurs within the data")
        table = table.iloc[:-1]
    source = table[sample_columns].replace({"": np.nan, "NA": np.nan, "NaN": np.nan, "N/A": np.nan})
    values = source.apply(pd.to_numeric, errors="raise").to_numpy(dtype=np.float64)
    if np.isinf(values).any() or (values < 0).any():
        raise ValueError("Selected count columns contain a negative or nonfinite value")
    if row["count_type"] == "integer_raw" and ((values != np.floor(values)) & ~np.isnan(values)).any():
        raise ValueError("Selected raw count columns contain fractional values")
    if aggregation:
        return aggregate_features(values, table, aggregation, reference, taxa)
    return canonical_counts(values, table[gene_column], plan["labels"][gene_column], reference, taxa)


def read_submitter_series(root, row, plan, reference):
    columns = {}
    for j, match in plan["mapped"].items():
        columns[int(j)] = tuple(match)
    if not columns:
        raise ValueError("The series table is missing verified GSM assignments")
    if len(columns) != len({value[0] for value in columns.values()}):
        raise ValueError("Multiple measurement columns match the same GSM")
    original = Path(plan.get("source_path", root / row["local_path"]))
    count_type = plan.get("count_type", row["count_type"])
    samples = [
        {"gsm": gsm, "count_type": count_type, "file": str(original.resolve()),
         "source_column": plan["labels"][index], "sample_evidence": evidence,
         "url": plan.get("source_url", row["download_url"]), "origin": "submitter",
         "count_evidence": plan.get("count_evidence", row["evidence_basis"])}
        for index, (gsm, evidence) in sorted(columns.items())
    ]
    typed_row = dict(row, count_type=count_type)
    genes, values, extra = rows_as_counts(plan, columns, typed_row, reference, gene_column=plan.get("gene_column"))
    return samples, pd.DataFrame(values, index=genes), extra


def stage_submitter_series(build, root, row, plans, reference):
    gsm_columns = []
    counts_blocks = []
    extra_blocks = []
    for plan in plans:
        if len(plan["selected"]) != len(plan["mapped"]):
            raise ValueError(f"{len(plan['mapped'])}/{len(plan['selected'])} numeric columns matched a GSM")
        columns, counts, extras = read_submitter_series(root, row, plan, reference)
        gsm_columns.extend(columns)
        counts_blocks.append(counts)
        extra_blocks.append(extras)
    counts = pd.concat(counts_blocks, axis=1, sort=False)
    extras = pd.concat(extra_blocks, axis=1, sort=False)
    write_stage(build, row, counts.index.tolist(), gsm_columns, counts.to_numpy(), source_features=extras)
    return len(gsm_columns)


def stage_submitter_files(build, root, targets):
    plans = json.loads((build / "series_plans.json").read_text(encoding="utf-8"))
    overrides = build / "series_overrides.json"
    if overrides.is_file():
        for accession, changes in json.loads(overrides.read_text(encoding="utf-8")).items():
            plans[accession] = {**plans.get(accession, {}), **changes}
    reference = GeneReference(build / "reference")
    targets = [row for row in targets if row["source"] != "ncbi_generated" and row["file_level"] == "series"]
    issues = {}
    done = 0
    for row in targets:
        accession = row["gse"]
        try:
            plan = plans[accession]
            stage_submitter_series(build, root, row, [plan, *plan.get("additional_tables", ())], reference)
            done += 1
        except KeyError:
            issues[accession] = "No count table layout was established"
        except (ValueError, OSError) as error:
            issues[accession] = str(error)
    write_json(build / "series_issues.json", issues)
    print(f"Staged {done}/{len(targets)} submitter series tables. {len(issues)} need review.")
    return bool(issues)


def sample_file_plan(path):
    table = inspect_file(path, lines=14)
    labels, *preview = table["rows"]
    width = len(labels)
    if width == 4 and [row[0] for row in table["rows"][:4]] == [
        "N_unmapped", "N_multimapping", "N_noFeature", "N_ambiguous"
    ]:
        return {"path": str(path), "delimiter": table["delimiter"], "start": table["physical_lines"][0],
                "labels": ["gene_id", "unstranded", "forward", "reverse"]}, 1, 0

    if width == 2 and numeric_value(labels[1]) and (
        ENSEMBL_GENE.search(labels[0]) or normalized(labels[0]) not in GENE_LABEL
    ):
        return {"path": str(path), "delimiter": table["delimiter"], "start": table["physical_lines"][0],
                "labels": ["gene_id", "count"]}, 1, 0

    normalized_labels = [normalized(label) for label in labels]
    if "expectedcount" in normalized_labels:
        count_column = normalized_labels.index("expectedcount")
    else:
        likely_counts = [index for index, label in enumerate(labels) if index > 0
                         and normalized_labels[index] not in ANNOTATION and not NON_COUNT.search(label)
                         and all(len(line) == width and numeric_value(line[index]) for line in preview)]
        if len(likely_counts) != 1:
            raise ValueError(f"Could not identify a single count column in {path.name}")
        count_column = likely_counts[0]
    return {"path": str(path), "delimiter": table["delimiter"], "start": table["physical_lines"][0] + 1,
            "labels": labels}, count_column, None


def stage_sample_files(build, targets, *, revisions=False):
    output = build / "revisions" if revisions else build
    input_path = output / ("supplements.json" if revisions else "sample_count_files.json")
    information = json.loads(input_path.read_text(encoding="utf-8"))
    reference = GeneReference(build / "reference")
    targets = [row for row in targets if (row["gse"] in information if revisions else row["file_level"] == "sample")]
    issues = {}
    done = 0
    for row in targets:
        accession = row["gse"]
        try:
            samples = information[accession]
            if revisions:
                row = dict(row, count_type="rsem_expected",
                           evidence_basis="Submitter RSEM counts cover the full set of GEO samples")
                ids, _, _ = read_metadata(build, accession)
                if len(samples) != len(ids) or {entry["gsm"] for entry in samples} != set(ids):
                    raise ValueError("The replacement count source must match the full GEO sample roster")
            absent = [entry["gsm"] for entry in samples if not Path(entry["path"]).is_file()]
            if absent:
                raise ValueError(f"Missing {len(absent)} listed count attachments: {', '.join(absent)}")
            columns = []
            vectors = []
            extra_vectors = []
            for entry in samples:
                path = Path(entry["path"])
                plan, count_column, gene_column = sample_file_plan(path)
                source_row = row
                if revisions and path.name.casefold().endswith(".isoforms.results.gz"):
                    labels = [normalized(label) for label in plan["labels"]]
                    gene_column = labels.index("geneid")
                    plan["aggregate_features"] = {"mode": "transcript", "gene_column": gene_column,
                                                   "gene_label": "geneid", "feature_column": labels.index("transcriptid")}
                    source_row = dict(row, count_type="rsem_expected_from_isoforms",
                                      evidence_basis="RSEM isoform expected counts summed by the reported gene ID")
                genes, values, extra = rows_as_counts(plan, {count_column: entry["gsm"]}, source_row, reference,
                                                      gene_column=gene_column)
                vectors.append(pd.Series(values[:, 0], index=genes))
                extra_vectors.append(extra.iloc[:, 0])
                columns.append(
                    {"gsm": entry["gsm"], "count_type": source_row["count_type"], "file": entry["path"],
                     "source_column": plan["labels"][count_column], "origin": "submitter", "url": entry["url"],
                     "sample_evidence": "File attachment on this GSM's GEO record",
                     "count_evidence": source_row["evidence_basis"]}
                )
            counts = pd.concat(vectors, axis=1, sort=False)
            source_features = pd.concat(extra_vectors, axis=1, sort=False)
            write_stage(output, row, counts.index.tolist(), columns, counts.to_numpy(dtype=np.float64),
                        source_features=source_features)
            done += 1
            print(f"{accession}: staged {len(columns)} sample attachments.", flush=True)
        except (KeyError, ValueError, OSError) as error:
            issues[accession] = str(error)
            print(f"{accession}: {error}", flush=True)
    write_json(output / "sample_issues.json", issues)
    print(f"Staged {done}/{len(targets)} submitter sample-level studies. {len(issues)} need review.", flush=True)
    return bool(issues)


def stage_sra_files(build, targets):
    directory = build / "sra"
    files = json.loads((directory / "count_files.json").read_text(encoding="utf-8"))
    by_study = defaultdict(list)
    for run, file in files.items():
        by_study[file["gse"]].append((run, file))
    inputs = {row["gse"]: row for row in targets}
    failures = {}
    for accession, selected in sorted(by_study.items()):
        if (build / "blocks" / f"{accession}.json").is_file():
            continue
        try:
            row = inputs[accession]
            ids, samples, _ = read_metadata(build, accession)
            by_sample = defaultdict(list)
            for run, file in selected:
                gsm = file["gsm"]
                if gsm not in samples or file["experiment"] not in " ".join(samples[gsm]["relation"]):
                    raise ValueError(f"{run} does not link to {gsm} in GEO metadata")
                by_sample[gsm].append((run, file))

            available_runs = defaultdict(set)
            for item in read_csv(build / "geo" / f"{accession}.ena.tsv", delimiter="\t"):
                available_runs[item["experiment_accession"]].add(item["run_accession"])
            vectors = []
            columns = []
            for gsm in ids:
                relations = by_sample[gsm]
                if not relations:
                    continue
                experiment = relations[0][1]["experiment"]
                if {run for run, _ in relations} != available_runs[experiment]:
                    raise ValueError(f"Only some SRA runs for {gsm} supplied count tables")
                per_run = []
                for run, file in relations:
                    source = pd.read_csv(file["path"], sep="\t", dtype=str)
                    expected_header = ["Geneid", f"{run}_count"]
                    if list(source.columns) != expected_header or not all(
                        GENE_ID.fullmatch(gene) for gene in source.iloc[:, 0]
                    ):
                        raise ValueError(f"{run} has an unexpected NCBI gene identifier")
                    counts = pd.to_numeric(source.iloc[:, 1], errors="raise").to_numpy(dtype=np.float64)
                    if not np.isfinite(counts).all() or (counts < 0).any():
                        raise ValueError(f"{run} contains an invalid count")
                    per_run.append(pd.Series(counts, index="NCBIGene:" + source.iloc[:, 0]))
                if any(not per_run[0].index.equals(vector.index) for vector in per_run[1:]):
                    raise ValueError(f"Gene references are inconsistent between SRA runs for {gsm}")
                combined = np.round(np.sum([vector.to_numpy() for vector in per_run], axis=0))
                vectors.append(pd.Series(combined, index=per_run[0].index))
                columns.append({
                    "gsm": gsm, "count_type": "integer_raw", "origin": "ncbi_sra_run_counts",
                    "file": "; ".join(Path(file["path"]).name for _, file in relations),
                    "url": "; ".join(file["url"] for _, file in relations),
                    "source_column": "; ".join(run for run, _ in relations),
                    "sample_evidence": f"GEO identifies {experiment} for {gsm}; ENA links the runs to that experiment",
                    "count_evidence": "NCBI verified run-level feature counts; summed and rounded per GSM",
                })
            counts = pd.concat(vectors, axis=1, sort=False)
            write_stage(build, row, counts.index.tolist(), columns, counts.to_numpy(dtype=np.float64))
            print(f"{accession}: staged {len(columns)}/{len(ids)} samples from NCBI run-level counts.", flush=True)
        except (KeyError, ValueError, OSError) as error:
            failures[accession] = str(error)
    write_json(build / "sra_issues.json", failures)
    return bool(failures)


def build_matrix_index(build, targets):
    directory = build / "index"
    directory.mkdir(exist_ok=True)
    bm = build / "blocks"
    ordered = sorted(targets, key=lambda row: int(row["gse"][3:]))
    absent = [row["gse"] for row in ordered if not (bm / f"{row['gse']}.json").is_file()]
    if absent:
        raise ValueError(f"Missing gene count blocks for {len(absent)} studies: {', '.join(absent)}")

    reference = GeneReference(build / "reference")
    union = set()
    axes = {}
    descriptors = []
    seen_gsm = set()
    sample_rows = []
    coverage_rows = []
    alternative_rows = []
    for row in ordered:
        accession = row["gse"]
        original = bm / f"{accession}.json"
        revision = build / "revisions" / "blocks" / original.name
        stage = json.loads((revision if revision.is_file() else original).read_text(encoding="utf-8"))
        if revision.is_file():
            alternative = json.loads(original.read_text(encoding="utf-8"))
            source_uri = row["download_url"]
            original_gsm = [column["gsm"] for column in alternative["columns"]]
            if not set(original_gsm) <= {column["gsm"] for column in stage["columns"]}:
                raise ValueError(f"The full-study count source dropped one of the {accession} samples")
            alternative_rows.append((accession, alternative["genes_path"], alternative["counts_path"],
                                     alternative["gene_count"], len(original_gsm), " ".join(original_gsm),
                                     row["count_type"], source_uri))
        gene_path = Path(stage["genes_path"])
        if gene_path not in axes:
            genes = gene_path.read_text(encoding="utf-8").splitlines()
            if not genes or len(genes) != len(set(genes)):
                raise ValueError(f"{accession} has an invalid gene axis")
            axes[gene_path] = genes
            union.update(genes)
        columns = stage["columns"]
        amount = len(columns)
        n_genes = len(axes[gene_path])
        if amount == 0 or stage["gene_count"] != n_genes:
            raise ValueError(f"{accession} has invalid block dimensions")
        if Path(stage["counts_path"]).stat().st_size != 8 * n_genes * amount:
            raise ValueError(f"{accession} has an incomplete count block")
        if row["source"] != "ncbi_generated" or revision.is_file():
            ids, _, _ = read_metadata(build, accession)
            if not {column["gsm"] for column in columns} <= set(ids):
                raise ValueError(f"{accession} has a sample accession absent from its GEO record")
        for column in columns:
            gsm = column["gsm"]
            if not GSM.fullmatch(gsm) or gsm in seen_gsm:
                raise ValueError(f"Invalid or duplicate sample accession {gsm} in {accession}")
            seen_gsm.add(gsm)
            sample_rows.append((
                gsm, accession, column.get("origin", row["source"]), column["count_type"],
                column.get("url", row["download_url"]), Path(column["file"]).name,
                column["source_column"], column["sample_evidence"], column.get("count_evidence", ""),
            ))
        components = sorted({item["count_type"] for item in columns})
        coverage_rows.append((accession, row["seq_type"], row["species"], row["expected_samples"],
                              amount, n_genes, stage["excluded_features"], "; ".join(components),
                              stage.get("feature_units", ""), stage.get("feature_url", "")))
        descriptors.append((
            accession, str(gene_path), stage["counts_path"], n_genes, amount,
            stage.get("features_path", ""), stage.get("feature_counts_path", ""), stage["excluded_features"],
        ))

    gene_rows = []
    for gene in sorted(union):
        symbol, taxon, ensembl = reference.genes.get(gene, ("", "", ""))
        if not taxon and (match := ENSEMBL_GENE.search(gene)):
            taxon = "10090" if match[1].startswith("ENSMUSG") else "9606"
            ensembl = gene
            if gene.endswith("_PAR_Y"):
                primary = reference.ensembl(match[1])
                symbol = reference.genes.get(primary, ("", "", ""))[0]
        gene_rows.append((gene, symbol, taxon, ensembl))
    write_table(directory / "genes.tsv", ("gene", "symbol", "taxon_id", "ensembl_id"), gene_rows)
    write_table(directory / "samples.tsv", (
        "gsm", "gse", "origin", "count_type", "source_url", "source_file",
        "source_column", "sample_evidence", "count_evidence"
    ), sample_rows)
    write_table(directory / "studies.tsv", (
        "gse", "seq_type", "species", "catalog_samples", "matrix_samples", "matrix_genes",
        "source_features", "count_types", "source_feature_units", "source_feature_url"
    ), coverage_rows)
    write_table(directory / "blocks.tsv", (
        "gse", "gene_path", "counts_path", "n_genes", "n_samples",
        "features_path", "feature_counts_path", "n_features"
    ), descriptors)
    write_table(directory / "alternate_counts.tsv", (
        "gse", "gene_path", "counts_path", "n_genes", "n_samples", "gsm", "count_type", "source_url"
    ), alternative_rows)
    print(f"Indexed {len(descriptors)} study blocks: {len(gene_rows)} genes and {len(sample_rows)} unique GSMs.")
    return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("ncbi", "inventory", "plan", "series", "sample", "sra", "revisions", "index"))
    parser.add_argument("--build", type=Path, default=Path("output/.geo_726_build"))
    parser.add_argument("--downloads", type=Path, default=geo.DEFAULT_COUNT_FILES,
                        help="Root of downloaded GEO study files (default: input_data/GEO_count_files)")
    args = parser.parse_args()
    targets = read_csv(args.build / "targets.csv")
    if len({row["gse"] for row in targets}) != len(targets):
        raise ValueError("Select exactly one preferred count source per study")
    if args.stage == "plan":
        return plan_series(args.build)
    if args.stage == "series":
        return stage_submitter_files(args.build, args.downloads, targets)
    if args.stage == "sample":
        return stage_sample_files(args.build, targets)
    if args.stage == "revisions":
        return stage_sample_files(args.build, targets, revisions=True)
    if args.stage == "sra":
        return stage_sra_files(args.build, targets)
    if args.stage == "index":
        return build_matrix_index(args.build, targets)
    operation = stage_ncbi_files if args.stage == "ncbi" else inspect_files
    return operation(args.build, args.downloads, targets)


if __name__ == "__main__":
    raise SystemExit(main())
