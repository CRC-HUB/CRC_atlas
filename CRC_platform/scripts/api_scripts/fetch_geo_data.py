"""Search GEO studies, export sample metadata, and download GEO files.

Examples, run from CRC_platform:
  python scripts/api_scripts/fetch_geo_data.py search --config scripts/api_scripts/geo_search.yaml --limit 10
  python scripts/api_scripts/fetch_geo_data.py search --audit --input Geo_studies_metadata.csv
  python scripts/api_scripts/fetch_geo_data.py files GSE350441
  python scripts/api_scripts/fetch_geo_data.py files GSE350441 --download-counts
  python scripts/api_scripts/fetch_geo_data.py files --classify-csv catalog.csv
  python scripts/api_scripts/fetch_geo_data.py samples GSE350441
  python scripts/api_scripts/fetch_geo_data.py download GSE350441 GSE350442

The files command lists links by default. Count candidates are identified by
filenames and metadata and can include normalized values. The samples command
writes one row per GSM with BioSample accessions and biological material.
Use samples --merge --output CSV to add study samples to an existing table,
or samples --biosample-only to backfill BioSample fields by GSM.
Use samples --seq-type-only to add sequencing types to a saved sample CSV.
The download command supports batches, a manifest, and disk and file size limits.
"""

# Inputs and outputs by command
#   search finds studies through NCBI Entrez using geo_search.yaml or another
#   YAML file supplied with --config. It can also retrieve a list of GSEs
#   or audit an existing catalog, or enrich it with GEO study designs or experiment types.
#   samples takes GSEs or a catalog CSV. It writes one row per unique GSM in
#   geo_sample_metadata_by_gse.csv by default and keeps a SQLite checkpoint.
#   With --merge, its output is an existing CSV to update by GSM.
#   With --biosample-only, it enriches the GSMs already saved in the sample CSV.
#   With --seq-type-only, it labels saved GSMs using GEO methods and study designs.
#   files takes one GSE and lists supplementary and series matrix links. Its
#   flags can screen one GSE or a catalog for count evidence, or download files.
#   download takes GSEs or a CSV and saves files with download_manifest.csv.
#   The app's Study Files view imports the GEO lookup and file-listing helpers.
#
# Functions
#   GEO requests and file listing
#     request_geo_text fetches GEO SOFT text with retries.
#     geo_metadata validates the requested series record.
#     secure_url validates file links and converts supported FTP URLs to HTTPS.
#     extract_files collects supplementary links and related records.
#     series_matrices lists matrix files, including platform-specific matrices.
#     classify_counts screens filenames and notes for count evidence.
#     classify_csv screens a catalog and saves progress to the output CSV.
#     download_file saves an individual file without replacing an existing one.
#     run_files checks arguments and dispatches the files workflow.
#   Sample metadata
#     read_catalog loads the GSE column from a CSV.
#     parse_samples parses GEO SOFT fields for the expected GSM accessions.
#     fetch_study retrieves the GSE and verifies that all its GSMs were returned.
#     field_values merges distinct nonblank values for an exported field.
#     cached_biosamples resolves and checkpoints batches of BioSample records.
#     classify_seq_type uses sample assay metadata and study designs to assign sequencing types.
#     read_sample_export loads an existing sample CSV and checks its GSM identifiers.
#     export_samples combines checkpoint records and writes one row per GSM.
#     backfill_biosamples enriches the GSMs already in a sample CSV.
#     export_study_samples queues pending studies and updates the checkpoint.
#     run_samples validates the sample export arguments.
#   Study search and enrichment
#     load_search_config validates the YAML discovery settings.
#     build_search_query combines the settings into an Entrez query.
#     read_catalog_rows reads catalog records and validates the GSE column.
#     fetch_geo_series retrieves one validated series record.
#     series_values reads one named field from that series record.
#     entrez_json calls NCBI E-utilities for JSON responses.
#     search_accessions yields GSEs from paginated Entrez search results.
#     study_row builds a catalog row from the series record.
#     enrich_overall_design adds GEO study designs to an existing CSV.
#     enrich_experiment_types fills GEO experiment types for selected rows.
#     screen_study applies the same eligibility rules to discovery and catalog audits.
#     retrieve_studies fills the requested quota of eligible studies.
#     save_results writes a new catalog or merges updates into an existing one.
#     run_search selects catalog retrieval or enrichment.
#   Bulk downloads
#     selected_studies resolves GSE inputs and exclusions.
#     sample_files verifies expected GSMs and finds sample-level supplementary files.
#     archive identifies the conventional GSE_RAW.tar series archive.
#     discover collects file listings and series matrix candidates for one GSE.
#     destination validates filenames and assigns paths within each study folder.
#     ranged_blocks streams large files using validated HTTP byte ranges.
#     download_bulk_file transfers one file with disk and size limits.
#     download_studies coordinates listings, transfers, and manifest entries.
#     run_download validates download arguments and starts the batch.
#     StorageLimit and FileSizeLimit report why a transfer could not proceed.
#   Command line
#     main registers the four subcommands and dispatches the selected handler.

import argparse
import csv
import html
import json
import os
import re
import shutil
import sqlite3
import sys
import time
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from contextlib import closing
from html.parser import HTMLParser
from http.client import HTTPException
from itertools import islice
from pathlib import Path
from tempfile import NamedTemporaryFile, TemporaryDirectory
from threading import Lock
from urllib.error import HTTPError, URLError
from urllib.parse import unquote, urlencode, urlparse, urlunparse
from urllib.request import HTTPRedirectHandler, Request, build_opener, urlopen
import xml.etree.ElementTree as ET


GEO_URL = 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi'
USER_AGENT = 'CRC-GEO-supplement-fetch/1.0'
TRUSTED_HOSTS = {'ftp.ncbi.nlm.nih.gov', 'www.ncbi.nlm.nih.gov'}
COUNT_PATTERN = re.compile(r'(?i)(?:^|[^a-z])(?:counts?|featurecounts?|htseq|readcounts?)(?:[^a-z]|$)')
# A raw-data table may contain counts, but its filename alone is not proof.
RAW_DATA_TABLE = re.compile(r'(?i)(?<![a-z])raw[ _.-]*data(?![a-z]).*\.(?:csv|tsv|txt|xlsx?)(?:\.(?:gz|bz2|xz))?$')
POSSIBLE_DATA_FILE = re.compile(r'(?i)\.(?:csv|tsv|txt|tab|tabular|results|xlsx?|mtx|h5(?:ad)?|hdf5|rds|rdata|loom|parquet|gct|zip|tar|tgz)(?:\.(?:gz|bz2|xz))?$')
GENERIC_COUNT_DESCRIPTION = re.compile(r'(?i)\b(?:counts?[ _-]+(?:matrix|table|data|files?)|(?:gene(?:[ _-]level)?|read|umi|expression)[ _-]+counts?|counts?[ _-]+(?:for|per)[ _-]+(?:each|all))\b')
SCREEN_TERMS = re.compile(
    r'(?i)(?<![a-z])(?:TPM|CPM|FPKM|FBKM|RPKM|TMM|bayes(?:ian)?|raw|STAR|Salmon|kallisto|DESeq2)(?![a-z])'
)
STAR_COUNTS = re.compile(r'(?i)(?<![a-z])ReadsPerGene\.out\.tab(?![a-z])')
ESTIMATED_COUNTS = re.compile(r'(?i)(?<![a-z])(?:quant\.sf|abundance\.tsv|(NumReads|est[ _.-]+counts))(?![a-z])')
SINGLE_CELL_COUNTS = re.compile(r'(?i)(?<![a-z])(?:raw|filtered)[ _.-]+feature[ _.-]+bc[ _.-]+matrix(?![a-z])')
TRANSFORMED_TERMS = (
    r'log(?:2)?[ _.-]?(?:CPM|TPM)|size[ _.-]+factor[ _.-]+normali[sz]ed'
    r'|variance[ _.-]+stabili[sz](?:ed|ing|ation)'
)
TRANSFORMED = re.compile(rf'(?i)(?<![a-z])(?:{TRANSFORMED_TERMS})(?![a-z])')
RAW_COUNTS = re.compile(
    r'(?<![a-z])(?:raw|un[- _]?normali[sz]ed|non[- _]?normali[sz]ed)'
    r'(?:[ \t]*\([ \t]*(?:un[- _]?normali[sz]ed|non[- _]?normali[sz]ed)[ \t]*\))?'
    r'(?:[ _.-]+(?:gene(?:[ _.-]+level)?|read|fragment|umi|integer|expression)){0,4}[ _.-]+counts?(?![a-z])',
    re.I,
)
NORMALIZED = re.compile(
    r'(?i)(?<![a-z])(?<!un[- _])(?<!non[- _])(?<!not[- _])'
    rf'(?:TPM|CPM|FPKM|FBKM|RPKM|TMM|normali[sz]ed|rlog|vst|{TRANSFORMED_TERMS})(?![a-z])'
)
RAW_UNAVAILABLE = re.compile(
    r'\b(?:no\s+raw|raw[^.;:]{0,55}\b(?:not|unavailable|excluded)\b)', re.I
)
COUNT_FIELDS = ('count_status', 'count_terms', 'count_evidence')

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_SAMPLE_OUTPUT = ROOT / "geo_sample_metadata_by_gse.csv"
SAMPLE_METADATA = ROOT / "geo_sample_metadata.csv"
STUDY_CATALOG = ROOT / "Geo_studies_metadata.csv"
ENTREZ_URL = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils'
GSE = re.compile(r"GSE\d+")
SERIES_SAMPLE = re.compile(r"^!Series_sample_id\s*=\s*(GSM\d+)\s*$", re.I | re.M)
REANALYSIS = re.compile(r"^!Series_relation[ \t]*=[ \t]*Reanalysis of:", re.I | re.M)
SAMPLE = re.compile(r"\^SAMPLE\s*=\s*(GSM\d+)", re.I)
SAMPLE_FIELD = re.compile(r"!Sample_(\w+)\s*=\s*(.*)", re.I)
SAMN = re.compile(r"\bSAMN\d+\b", re.I)
BIOSAMPLE_FIELDS = ("biosample", "biological_material")
BIOSAMPLE_BATCH_SIZE = 150
EXTRACT_PROTOCOLS = ("extract_protocol_ch1", "extract_protocol_ch2")
RNA_SEQ_STRATEGIES = {"rnaseq", "scrnaseq", "bulkrnaseq", "singlecellrnaseq"}
SINGLE_CELL_SEQ = "single_cell_rna_seq"
BULK_SEQ = "bulk_rna_seq"
RIBO_SEQ = "ribo_seq"
UNKNOWN_SEQ = "unknown"
SEQ_TYPES = (SINGLE_CELL_SEQ, BULK_SEQ, RIBO_SEQ, UNKNOWN_SEQ)
RNA_SEQ = re.compile(r"\brna\s*seq(?:uencing)?\b")
RIBO_SEQ_STRATEGIES = {"riboseq", "ribosequencing", "ribosomeprofiling", "ribosomefootprinting"}
RIBO_SEQ_TERMS = (
    r"ribo[ .]*(?:seq(?:uencing)?|prof(?:iling)?)"
    r"|ribosom(?:e|al) (?:profiling|footprinting|protected (?:m?rna )?fragments?)"
)
RIBO_SEQ_METHOD = re.compile(rf"\b(?:{RIBO_SEQ_TERMS})\b")
RIBO_SEQ_DESCRIPTION = re.compile(rf"(?:{RIBO_SEQ_TERMS})(?: \(rpfs?\)| librar(?:y|ies))?")
RIBO_SEQ_LIBRARY = re.compile(
    rf"\b(?:library strategy|library type|molecule subtype|material)\s*:\s*(?:{RIBO_SEQ_TERMS}|rpfs?)\b"
)
RIBO_SEQ_INPUT_TITLE = re.compile(r"ribo[-_ ]?seq_(?:rna|input)(?:_|$)", re.I)
RIBO_SEQ_INPUT_LIBRARY = re.compile(r"\b(?:library type|material)\s*:\s*(?:input|total m?rna)\b")
OTHER_FOOTPRINTING_ASSAY = re.compile(r"\b(?:disome|trisome|polysome)\s*(?:seq(?:uencing)?|profiling)\b")
SINGLE_CELL_RNA = re.compile(
    r"\b(?:sc\s*rna\s*seq(?:uencing)?|single cell(?: [35](?:['′]| prime)?)? "
    r"(?:rna\s*seq(?:uencing)?|transcriptom\w*|gene expression))\b"
)
BULK_RNA = re.compile(r"\bbulk (?:rna\s*seq(?:uencing)?|transcriptom\w*)\b")
SPATIAL_RNA_TERMS = (
    r"spatial (?:transcriptom\w*|rna\s*seq(?:uencing)?|gene expression)"
    r"|space\s*ranger|visium|geomx|cosmx|xenium|merfish|stereo\s*seq|slide\s*seq"
)
SPATIAL_RNA_METHOD = re.compile(rf"\b(?:{SPATIAL_RNA_TERMS})\b")
OTHER_RNA_METHOD = re.compile(
    r"\b(?:sn\s*rna\s*seq(?:uencing)?|single nucle(?:us|i|ar) (?:rna|transcriptom\w*|gene expression)"
    r"|nuclei (?:were |was )?(?:loaded|encapsulated) (?:onto|into) (?:the )?(?:10x |chromium)"
    rf"|{SPATIAL_RNA_TERMS})\b"
)
MIXED_RNA_METHODS = re.compile(r"\b(?:bulk\s*(?:and|or|[,/+])\s*single cell|single cell\s*(?:and|or|[,/+])\s*bulk)\b")
SINGLE_CELL_LIBRARY = re.compile(
    r"\b(?:chromium(?:tm)?(?: [\w'′]+){0,6} single cell|single cell (?:rna|cdna) librar(?:y|ies)"
    r"|drop\s*seq|indrops|seq\s*well)\b"
)
CELL_BARCODES = re.compile(r"\bcell(?:ular)? (?:specific )?barcod(?:e|es|ing)\b")
CELL_COUNTS = re.compile(
    r"\b(?:cell\s*ranger|(?:gene (?:by |x )?cell|cell (?:by |x )?gene) (?:\w+ ){0,3}matri(?:x|ces)"
    r"|(?:counts?|genes|transcripts|umis?) (?:for each|per) cell)\b"
)
BULK_RNA_KIT = re.compile(
    r"\b(?:true?seq\s*(?:stranded )?(?:total )?(?:mrna|rna)"
    r"|neb(?:next)?(?: ultra(?:tm)?(?: ii)?)?(?: directional)? (?:mrna|rna)"
    r"|rna library prep[^.;]{0,30}nebnext ultra|kapa (?:stranded )?(?:mrna|rna)(?: hyperprep| hyperplus)?"
    r"|smarter stranded total rna|illumina stranded (?:mrna|total rna)|mgieasy rna"
    r"|lexogen (?:quant\s*seq|corall))\b"
)
RNA_EXTRACTION = re.compile(
    r"\b(?:rna\b[^.;]{0,70}\b(?:extract|isolat|purif|harvest)\w*"
    r"|(?:extract|isolat|purif|harvest)\w*[^.;]{0,70}\brna\b|from (?:the )?(?:total|extracted) rna\b)"
)
POOLED_RNA_SOURCE = re.compile(
    r"\b(?:pooled rna|rna (?:was )?pooled|(?:whole|homogeni[sz]ed) (?:tissue|cells?)"
    r"|tissue homogenates?|cell pellets?|pooled cells|tissue lysates?|from (?:each|the) pellet"
    r"|(?:extract|isolat|harvest)\w* from [^.;]{0,65}\b(?:tissues?(?! cells?)|biops(?:y|ies)|ffpe blocks?))\b"
)
RNA_INPUT_AMOUNT = re.compile(
    r"\b(\d+(?:\.\d+)?)\s*(ng|[uμµ]g)\s*(?:of )?(?:(?:total|input|purified|isolated|extracted) )*rna\b"
)
RNA_INPUT_AMOUNT_PAREN = re.compile(
    r"\b(?:total|input|purified|isolated|extracted) rna\s*\(\s*(\d+(?:\.\d+)?)\s*(ng|[uμµ]g)\s*\)"
)
LIBRARY_PREP = re.compile(r"\blibrar(?:y|ies)\b")
RNA_INPUT_CONTEXT = re.compile(r"\b(?:librar(?:y|ies)|reverse transcription|(?:mrna|poly\s*\(a\) rna) (?:was )?purif\w*)\b")
CONVENTIONAL_CDNA_LIBRARY = re.compile(
    r"\b(?:cdna|rna(?:\s*seq(?:uencing)?)?) librar(?:y|ies)\b[^.;]{0,160}"
    r"\bfirst (?:strand synthesis[^.;]{0,60}second|and second) strand synthesis\b"
)
PER_SAMPLE_EXPRESSION = re.compile(
    r"\b(?:rpkm|fpkm|tpm|(?:gene|read|normalized) counts?)\b[^.;]{0,140}\b(?:per|each) sample\b"
)
POOLED_CELL_CDNA = re.compile(
    r"\bm?rna (?:was |were )?(?:isolated|extracted|purified|harvested) from "
    r"(?:all (?:the )?|pooled |a pool of )cells\b(?! (?:individually|separately)\b)"
    r"[^.;]{0,150}\b(?:converted (?:to|into) (?:double stranded )?cdna|reverse transcribed)\b"
)
CELL_RESOLVED_CONTEXT = re.compile(r"\b(?:pseudo\s*bulk|individual cells?|each single cell|per cell)\b")
BULK_DEFAULT_BLOCKER = re.compile(
    r"\b(?:single (?:cells?|nucle(?:us|i|ar))|(?:isolated|sorted) nuclei|cells (?:individually|separately)"
    r"|scrna|chromium|10x genomics"
    r"|multiome|cite\s*seq|immune repertoire|ribosome profiling|polysome profiling"
    r"|cut\s*(?:and\s*|&\s*)?(?:tag|run)|hi\s*c"
    r"|(?:(?:sc|sn)?atac|chip|bisulfite|tcr|bcr|v\s*d\s*j|small rna|mirna|ncrna|rip|ribo"
    r"|exome|whole genome)\s*seq(?:uencing)?)\b"
)
DESIGN_REFERENCE = re.compile(
    r"\b(?:publicly available|previously published|reference (?:atlas|dataset)|reanaly[sz]\w*"
    r"|(?:subset|half|part|some|\d+) of (?:the |these )?(?:samples?|specimens?|libraries))\b"
)
MISSING_MATERIAL = {
    "", "-", "missing", "n/a", "na", "none", "not applicable", "not available", "not collected",
    "not provided", "restricted access", "unknown", "unspecified",
}
EXPORT_FIELDS = {
    "title": ("title",),
    "characteristics": ("characteristics_ch1", "characteristics_ch2"),
    "organism": ("organism_ch1", "organism_ch2"),
    "source_name": ("source_name_ch1", "source_name_ch2"),
    "library_strategy": ("library_strategy",),
    "platform_id": ("platform_id",),
    "instrument_model": ("instrument_model",),
    "description": ("description",),
    "data_processing": ("data_processing",),
    "submission_date": ("submission_date",),
    "library_source": ("library_source",),
    "library_selection": ("library_selection",),
    "molecule": ("molecule_ch1", "molecule_ch2"),
}
GEO_FIELDS = {"series_id", "relation", *EXTRACT_PROTOCOLS} | {key for keys in EXPORT_FIELDS.values() for key in keys}
SAMPLE_SEARCH_FIELDS = ("title", *EXPORT_FIELDS["source_name"], *EXPORT_FIELDS["characteristics"], "description")
PRIMARY_CANCER_FIELDS = {"cancer type", "primary cancer", "primary tumor", "primary tumour"}
HISTOLOGY_FIELDS = {"histology", "histologic type", "histological type"}
SPECIMEN_STATUS_FIELDS = {
    "diagnosis", "disease", "disease state", "group", "sample type", "sample status", "sample group", "tissue",
    "tissue type", "tumor status", "tumour status",
}
SAMPLE_DIAGNOSIS_FIELDS = PRIMARY_CANCER_FIELDS | HISTOLOGY_FIELDS | {
    "diagnosis", "primary diagnosis", "disease", "disease state", "cell type", "tissue", "tumor", "tumour",
    "tumor type", "tumour type", "group",
}
NON_CRC_CANCER_SITE = (
    r"adrenal|adrenocortical|anal|appendiceal|appendix|bile duct|bladder|brain|breast|cervical|endometrial|esophageal|oesophageal"
    r"|gallbladder|gastric|gastroesophageal|head and neck|hepatobiliary|hepatocellular|kidney|liver|lung|mammary|oral"
    r"|ovarian|ovary|pancreas|pancreatic|prostate|renal|salivary|skin|stomach|testicular|thyroid"
    r"|urothelial|uterine|vaginal|vulvar"
)
MALIGNANCY = r"adenocarcinoma|carcinoma|cancer|sarcoma"
NON_CRC_CANCER = re.compile(
    rf"\b(?:(?:{NON_CRC_CANCER_SITE}) "
    rf"(?:(?:clear cell|ductal|lobular|squamous cell|non small cell|small cell|serous|papillary|cell) )?"
    rf"(?:{MALIGNANCY})|(?:{MALIGNANCY}) of (?:the )?(?:{NON_CRC_CANCER_SITE})"
    r"|cholangiocarcinoma|glioblastoma|leuk(?:a?e)mia|lymphoma|melanoma|mesothelioma|myeloma"
    r"|neuroblastoma|osteosarcoma|retinoblastoma)\b"
)
NON_CRC_CANCER_TYPE = re.compile(rf"(?:{NON_CRC_CANCER_SITE}|gbm|hcc|nsclc|pdac|sclc)")
APPENDICEAL_TUMOR_HISTOLOGY = re.compile(r"(?:mucinous|goblet cell) appendiceal")
CANCER_HISTORY_OR_NEGATION = re.compile(
    r"\b(?:history of|no(?: evidence of)?|without|negative for) (?:\w+ ){0,2}$"
)
CRC_ORIGIN = re.compile(r"(?: metastas(?:is|es))? (?:from (?:a |the )?|of )(?:colorectal|colonic|colon|rectal|crc)\b")
NON_TUMOR_STATUS = (
    r"(?:adjacent normal|normal adjacent|normal(?: control)?|healthy(?: control| donor)?|benign"
    r"|non ?(?:tumou?r(?:ous)?|cancer(?:ous)?|malignant|neoplastic))"
)
NON_TUMOR_SPECIMEN = re.compile(NON_TUMOR_STATUS)
NON_TUMOR_TISSUE = re.compile(
    rf"\b{NON_TUMOR_STATUS} (?:\w+ ){{0,2}}(?:tissue|mucosa|epithelium)\b"
)


def series_matrices(accession, *, refresh=False, timeout=45):
    """List actual GEO series matrix files, including platform-specific matrices."""
    if not re.fullmatch(r'GSE\d+', accession):
        raise ValueError('Invalid GEO series accession')
    prefix = accession[:-3] + 'nnn' if len(accession) > 6 else 'GSEnnn'
    base = f'https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{accession}/matrix/'

    class Links(HTMLParser):
        def __init__(self):
            super().__init__(); self.names = set()
        def handle_starttag(self, tag, attrs):
            if tag.lower() != 'a': return
            href = dict(attrs).get('href', '')
            if re.fullmatch(re.escape(accession) + r'(?:-GPL\d+)?_series_matrix\.txt\.gz', href, re.I):
                self.names.add(href)

    headers = {'User-Agent': USER_AGENT}
    if refresh:
        headers['Cache-Control'] = 'no-cache'
    try:
        with open_geo_metadata(Request(base, headers=headers), timeout=timeout) as response:
            secure_url(response.geturl())
            listing = response.read(1024 * 1024 + 1)
    except HTTPError as exc:
        if exc.code == 404: return []
        raise
    if len(listing) > 1024 * 1024: raise ValueError('GEO matrix directory listing is too large')
    parser = Links(); parser.feed(listing.decode('utf-8', errors='replace'))
    return [{'level': 'series matrix', 'accession': accession, 'filename': name,
             'url': base + name, 'count_candidate': False, 'issue': ''}
            for name in sorted(parser.names)]


def request_geo_text(accession, target, timeout, before_request=None, *, attempts=3):
    query = urlencode({'acc': accession, 'targ': target, 'view': 'brief', 'form': 'text'})
    request = Request(GEO_URL + '?' + query, headers={'User-Agent': USER_AGENT})
    for attempt in range(attempts):
        try:
            if before_request:
                before_request()
            with open_geo_metadata(request, timeout=timeout) as response:
                return response.read().decode('utf-8', errors='replace')
        except (HTTPError, URLError, TimeoutError) as exc:
            if isinstance(exc, HTTPError) and exc.code not in (429, 500, 502, 503, 504): raise
            if attempt == attempts - 1: raise
            time.sleep(2 ** attempt)


def geo_metadata(accession, series_only=False, *, timeout=90, before_request=None, attempts=3):
    text = request_geo_text(accession, 'self' if series_only else 'all', timeout, before_request, attempts=attempts)
    if not re.search(r'^\^SERIES\s*=\s*' + re.escape(accession) + r'\s*$', text, re.I | re.M):
        plain = ' '.join(re.sub(r'<[^>]*>', ' ', html.unescape(text)).split())
        msg = re.search(r'Accession\s+"?' + re.escape(accession) + r'"?\s+(?:is currently private|was deleted)[^.]*\.', plain, re.I)
        raise ValueError(msg.group(0) if msg else 'GEO did not return the requested series in SOFT format')
    return text


def secure_url(value):
    parsed = urlparse(value.strip())
    if parsed.scheme.lower() not in ('ftp', 'https') or (parsed.hostname or '').lower() not in TRUSTED_HOSTS or parsed.username or parsed.password or parsed.port:
        raise ValueError(f'Unsupported supplementary link: {value}')
    return urlunparse(('https', parsed.netloc, parsed.path, '', parsed.query, ''))


class GeoMetadataRedirect(HTTPRedirectHandler):
    """Do not permit metadata requests to follow a redirect off GEO's hosts."""
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        if urlparse(newurl).scheme.lower() != 'https':
            raise ValueError('Non-HTTPS GEO metadata redirect')
        secure_url(newurl)
        return super().redirect_request(req, fp, code, msg, headers, newurl)


def open_geo_metadata(request, *, timeout):
    if urlparse(request.full_url).scheme.lower() != 'https':
        raise ValueError('Non-HTTPS GEO metadata request')
    secure_url(request.full_url)
    return build_opener(GeoMetadataRedirect()).open(request, timeout=timeout)


def extract_files(text, accession):
    entries, seen, relations = [], set(), []
    current_type, current_accession = None, None
    for line in text.splitlines():
        entity = re.match(r'^\^(SERIES|SAMPLE|PLATFORM)\s*=\s*(\S+)', line, re.I)
        if entity:
            current_type, current_accession = entity.group(1).lower(), entity.group(2).upper()
            continue
        if current_type == 'series' and re.match(r'^!Series_relation\s*=', line, re.I):
            relations.append(line.split('=', 1)[1].strip())
        field = re.match(r'^!(Series|Sample)_supplementary_file(?:_\d+)?\s*=\s*(.*?)\s*$', line, re.I)
        if not field or field.group(2).upper() in ('', 'NONE', 'N/A'): continue
        if field.group(1).lower() != current_type: continue
        raw = field.group(2)
        try:
            url = secure_url(raw); issue = ''
        except ValueError as exc:
            url = raw; issue = str(exc)
        key = (current_accession, url)
        if key in seen: continue
        seen.add(key)
        filename = unquote(Path(urlparse(url).path).name)
        entries.append({'level': current_type, 'accession': current_accession or accession, 'filename': filename,
                        'url': url, 'count_candidate': bool(COUNT_PATTERN.search(filename)), 'issue': issue})
    return entries, relations


def summarize_filenames(names, limit=8):
    names = list(dict.fromkeys(name for name in names if name))
    return ' | '.join(names[:limit]) + (f' | (+{len(names) - limit} additional files)' if len(names) > limit else '')


def classify_counts(accession, metadata=None, *, before_request=None, sample_cache=None, series_first=False):
    """Screen GEO descriptions and supplementary filenames without opening the files."""
    if metadata is None:
        # Separate targets omit the often large platform record included by targ=all.
        metadata = geo_metadata(accession, series_only=True, timeout=12 if series_first else 25,
                                before_request=before_request, attempts=1 if series_first else 3)
        series_entries, relations = extract_files(metadata, accession)
        super_relations = [relation for relation in relations if re.match(r'^SuperSeries of:', relation, re.I)]
        if super_relations:
            return dict(zip(COUNT_FIELDS, ('super_series', '', summarize_filenames(super_relations))))
        expected = set(re.findall(r'^!Series_sample_id\s*=\s*(GSM\d+)', metadata, re.M))
        if expected:
            cached = sample_cache.get(accession, {}) if sample_cache is not None else {}
            usable = {gsm: cached[gsm] for gsm in expected & cached.keys() if cached[gsm].strip()}
            if series_first and series_entries and usable:
                # GSE-level filenames are current GEO listings. Saved notes
                # from matching samples supply evidence without claiming an
                # exhaustive assessment of sample-level supplementary files.
                samples = '\n'.join(f'^SAMPLE = {gsm}\n' + '\n'.join(
                    f'!Sample_data_processing = {line}' for line in usable[gsm].splitlines()) for gsm in sorted(usable))
                return classify_counts(accession, metadata=metadata.rstrip()+'\n'+samples)
            # A complete saved sample set can supply processing notes when the
            # series itself lists files. Otherwise retrieve actual GSM file links.
            if series_entries and expected == cached.keys() and all(cached.values()):
                samples = '\n'.join(f'^SAMPLE = {gsm}\n' + '\n'.join(
                    f'!Sample_data_processing = {line}' for line in cached[gsm].splitlines()) for gsm in sorted(expected))
                provisional = classify_counts(accession, metadata=metadata.rstrip()+'\n'+samples)
                # Uninformative archive names can hide count-specific GSM files.
                # Inspect their listings when cache-based evidence is inconclusive.
                archive_only = all(re.fullmatch(r'GSE\d+_RAW\.tar(?:\.gz)?', entry['filename'], re.I) for entry in series_entries)
                if not archive_only or provisional['count_status'] not in ('needs_review', 'no_count_file_found'):
                    return provisional
            samples = request_geo_text(accession, 'gsm', 12 if series_first else 45, before_request,
                                       attempts=1 if series_first else 3)
            returned = set(re.findall(r'^\^SAMPLE\s*=\s*(GSM\d+)', samples, re.M))
            if returned != expected:
                raise ValueError(f'GEO returned metadata for {len(returned & expected)} of {len(expected)} expected samples')
            metadata = metadata.rstrip() + '\n' + samples
        # Check the real matrix directory only when there are no supplementary
        # links; a standard GEO matrix is not automatically a count matrix.
        if not extract_files(metadata, accession)[0]:
            try:
                if before_request:
                    before_request()
                matrices = series_matrices(accession, timeout=12 if series_first else 45)
            except (OSError, ValueError, HTTPException) as exc:
                return dict(zip(COUNT_FIELDS, ('needs_review', '', f'No supplementary files listed; series matrix lookup failed: {exc}')))
            if matrices:
                return dict(zip(COUNT_FIELDS, ('needs_review', '', summarize_filenames(entry['filename'] for entry in matrices) + ' (series matrix; count content not verified)')))
    entries, relations = extract_files(metadata, accession)
    super_relations = [relation for relation in relations if re.match(r'^SuperSeries of:', relation, re.I)]
    if super_relations:
        return dict(zip(COUNT_FIELDS, ('super_series', '', summarize_filenames(super_relations))))
    sample, processing, descriptions = '', [], []
    for line in metadata.splitlines():
        if line.startswith('^'):
            sample = line.split('=', 1)[-1].strip() if line.startswith('^SAMPLE') else ''
        if not sample or not line.startswith('!Sample_data_processing'):
            continue
        value = line.split('=', 1)[-1].strip()
        processing.append((sample, value))
        match = re.match(r'supplementary[ _]+files?(?:[ _]+format[ _]+and[ _]+content)?\s*:\s*(.*)', value, re.I)
        if match and entries:
            descriptions.append((sample, match.group(1)))

    terms = set()
    patterns = (SCREEN_TERMS, STAR_COUNTS, ESTIMATED_COUNTS, SINGLE_CELL_COUNTS, TRANSFORMED)
    for value in [text for _, text in processing] + [entry['filename'] for entry in entries]:
        for pattern in patterns:
            for match in pattern.finditer(value):
                term = match.group().upper()
                terms.add({'FBKM': 'FPKM', 'BAYESIAN': 'BAYES'}.get(term, term))

    raw_notes, normalized_notes, ambiguous_notes = [], [], []
    raw_candidate_notes, estimated_notes, single_cell_notes, generic_count_notes = [], [], [], []
    for sample, description in descriptions:
        raw = bool(RAW_COUNTS.search(description)) and not RAW_UNAVAILABLE.search(description)
        # Normalized enrichment scores in a pathway report are not normalized
        # gene expression, even when submitted alongside gene-count workbooks.
        expression_description = re.sub(r'(?i)\bnormali[sz]ed enrichment scores?\b', '', description)
        normalized = bool(NORMALIZED.search(expression_description))
        evidence = f'{sample}: {description}'
        estimated_matches = list(ESTIMATED_COUNTS.finditer(description))
        if SINGLE_CELL_COUNTS.search(description) and not normalized:
            single_cell_notes.append(evidence)
        elif estimated_matches and (any(match.group(1) for match in estimated_matches) or not (raw or normalized)):
            estimated_notes.append(evidence)
        elif raw and normalized:
            # A single description may explain that the raw counts were transformed.
            ambiguous_notes.append(evidence)
        elif raw:
            raw_notes.append(evidence)
        elif normalized:
            normalized_notes.append(evidence)
        elif STAR_COUNTS.search(description):
            raw_candidate_notes.append(evidence)
        elif GENERIC_COUNT_DESCRIPTION.search(description):
            generic_count_notes.append(evidence)

    normalized_names, count_names, archive_names = [], [], []
    raw_names, estimated_names, single_cell_names, other_names = [], [], [], []
    # Prefer a series-wide matrix to individual sample files of the same type.
    for entry in sorted(entries, key=lambda entry: entry['level'] != 'series'):
        name = entry['filename']
        if NORMALIZED.search(name):
            normalized_names.append(name)
        elif SINGLE_CELL_COUNTS.search(name):
            single_cell_names.append(name)
        elif ESTIMATED_COUNTS.search(name):
            estimated_names.append(name)
        elif RAW_COUNTS.search(name) or STAR_COUNTS.search(name):
            raw_names.append(name)
        elif re.fullmatch(r'GSE\d+_RAW\.tar(?:\.gz)?', name, re.I):
            archive_names.append(name)
        elif COUNT_PATTERN.search(name) or RAW_DATA_TABLE.search(name):
            count_names.append(name)
        elif name:
            other_names.append(name)

    def prefer_file(notes, *groups):
        """Use a listed filename; retain metadata only when no match is identifiable."""
        names = list(dict.fromkeys(name for group in groups for name in group))
        # An explicitly named supplementary file is more precise than a heuristic
        # match, even if its filename does not advertise its expression units.
        def mentioned_in_note(name, note):
            # GEO can prepend an accession and append a compression suffix to
            # the submitter's original filename in the supplementary listing.
            original = re.sub(r'^(?:GSE|GSM)\d+[_-]', '', name, flags=re.I)
            aliases = {name, original}
            aliases.update(re.sub(r'\.(?:gz|bz2|xz)$', '', alias, flags=re.I)
                           for alias in tuple(aliases))
            return any(re.search(r'(?<![\w])' + re.escape(alias) + r'(?![\w])', note, re.I)
                       for alias in aliases if alias)

        mentioned = [name for name in names + other_names
                     if any(mentioned_in_note(name, note) for note in notes)]
        return (mentioned or names or [note[:280] for note in notes])[:1]

    raw_candidates = raw_candidate_notes + raw_names
    estimated = estimated_notes + estimated_names
    single_cell = single_cell_notes + single_cell_names
    candidate_names = count_names + archive_names
    normalized_evidence = prefer_file(normalized_notes, normalized_names)
    raw_evidence = prefer_file(raw_notes, raw_names, count_names, archive_names)
    if raw_notes and normalized_evidence:
        status, evidence = 'raw_and_normalized_indicated', raw_evidence + normalized_evidence
    elif raw_notes:
        status, evidence = 'raw_counts_reported', raw_evidence
    elif ambiguous_notes or (raw_candidates and normalized_evidence):
        status = 'needs_review'
        evidence = (prefer_file(ambiguous_notes, raw_names, count_names, archive_names)
                    if ambiguous_notes else prefer_file(raw_candidate_notes, raw_names))
        evidence += normalized_evidence or (normalized_names[:1] if ambiguous_notes else [])
    elif raw_candidates:
        status, evidence = 'raw_count_candidate', prefer_file(raw_candidate_notes, raw_names, count_names, archive_names)
    elif estimated and single_cell:
        status, evidence = 'needs_review', prefer_file(estimated_notes, estimated_names) + prefer_file(single_cell_notes, single_cell_names)
    elif estimated:
        status, evidence = 'estimated_count_candidate', prefer_file(estimated_notes, estimated_names) + normalized_evidence
    elif single_cell:
        status, evidence = 'single_cell_count_candidate', prefer_file(single_cell_notes, single_cell_names, archive_names) + normalized_evidence
    elif generic_count_notes and not normalized_evidence:
        status, evidence = 'needs_review', prefer_file(generic_count_notes, count_names, archive_names)
    elif normalized_notes or (normalized_names and not candidate_names):
        status, evidence = 'normalized_file_indicated', normalized_evidence[:1]
    elif candidate_names:
        status, evidence = 'needs_review', candidate_names[:1] + normalized_evidence[:1]
    else:
        possible = [name for name in other_names if POSSIBLE_DATA_FILE.search(name)]
        if possible:
            status, evidence = 'needs_review', [summarize_filenames(possible)]
        elif other_names:
            status, evidence = 'no_count_file_found', [summarize_filenames(other_names) + ' (no count-specific file identified)']
        else:
            status, evidence = 'no_count_file_found', ['No supplementary files listed in GEO metadata']
    note_evidence = [item for item in evidence if re.match(r'^GSM\d+:', item)]
    if note_evidence and entries:
        # Retain the explanatory note without falsely attributing it to an
        # unrelated file; also expose the actual files for manual inspection.
        filename_list = summarize_filenames(entry['filename'] for entry in entries)
        if filename_list:
            evidence = [item for item in evidence if item not in note_evidence]
            evidence.extend([filename_list+' (listed supplements; count-file association unverified)', *note_evidence])
    return dict(zip(COUNT_FIELDS, (status, '; '.join(sorted(terms)), ' | '.join(dict.fromkeys(evidence)))))


def load_count_sample_cache(path):
    """Use only saved GEO processing notes; do not infer missing file listings."""
    by_study = defaultdict(dict)
    with path.open(encoding='utf-8-sig', newline='') as stream:
        reader = csv.DictReader(stream)
        if not {'gsm', 'gse_ids', 'data_processing'}.issubset(reader.fieldnames or []):
            raise ValueError('Sample cache requires gsm, gse_ids, and data_processing columns')
        for row in reader:
            for accession in json.loads(row['gse_ids']):
                by_study[accession][row['gsm']] = row['data_processing']
    return by_study


def classify_csv(path, output=None, *, refresh_evidence=False, refresh_all=False, sample_cache=None, screen_limit=None, series_first=False, skip_failed=False):
    """Screen new or failed rows, optionally refreshing all classifications."""
    started = time.perf_counter()
    target = output or path
    target_mtime = target.stat().st_mtime_ns if target.exists() else None
    with path.open(encoding='utf-8-sig', newline='') as source:
        reader = csv.DictReader(source)
        if 'gse' not in (reader.fieldnames or []):
            raise ValueError('The input CSV must have a gse column')
        fields = list(dict.fromkeys(reader.fieldnames + list(COUNT_FIELDS)))
        rows = list(reader)
    accessions = [row['gse'].strip().upper() for row in rows]
    if not accessions or any(not re.fullmatch(r'GSE\d+', accession) for accession in accessions):
        raise ValueError('The input CSV must contain valid GSE accessions')

    start_lock = Lock()
    next_start = 0.0

    def pace_requests():
        nonlocal next_start
        with start_lock:
            time.sleep(max(0, next_start - time.monotonic()))
            next_start = time.monotonic() + 0.35

    def screen(accession):
        try:
            return classify_counts(accession, before_request=pace_requests, **({'sample_cache': sample_cache, 'series_first': series_first} if sample_cache is not None else {}))
        except (OSError, ValueError, HTTPException) as exc:
            return dict(zip(COUNT_FIELDS, ('lookup_failed', '', str(exc))))

    def checkpoint():
        nonlocal target_mtime
        with NamedTemporaryFile(
            mode='w', encoding='utf-8-sig', newline='', dir=target.parent,
            prefix=target.stem + '_screened_', suffix='.csv', delete=False,
        ) as temp:
            staged = Path(temp.name)
            writer = csv.DictWriter(temp, fieldnames=fields)
            writer.writeheader()
            writer.writerows(rows)
        for attempt in range(3):
            current_mtime = target.stat().st_mtime_ns if target.exists() else None
            if current_mtime != target_mtime:
                raise ValueError(f'{target} changed during screening. Results saved to {staged.resolve()}')
            try:
                staged.replace(target)
            except PermissionError as exc:
                if attempt == 2:
                    raise PermissionError(f'Could not replace {target}. Results saved to {staged.resolve()}') from exc
                time.sleep(0.25)
            else:
                target_mtime = target.stat().st_mtime_ns
                return

    pending = [(row, accession) for row, accession in zip(rows, accessions)
               if refresh_all or row.get('count_status') in (None, '', 'lookup_failed')
               or (refresh_evidence and (row.get('count_status') == 'no_count_file_found'
                   or re.search(r'\bGSM\d+:', row.get('count_evidence') or '')))]
    if skip_failed:
        pending = [(row, accession) for row, accession in pending if row.get('count_status') != 'lookup_failed']
    already_saved = len(rows) - len(pending)
    if screen_limit is not None:
        pending = pending[:screen_limit]
    print(f'{len(rows)} records, {already_saved} already screened, {len(pending)} to look up', flush=True)
    pool = ThreadPoolExecutor(max_workers=6)
    refresh_failures = 0
    try:
        tasks = {pool.submit(screen, accession): row for row, accession in pending}
        for i, task in enumerate(as_completed(tasks), 1):
            row, result = tasks[task], task.result()
            if result['count_status'] == 'lookup_failed' and row.get('count_status') not in (None, '', 'lookup_failed') and row.get('count_evidence'):
                # Do not destroy saved evidence if a refresh fails.
                refresh_failures += 1
            else:
                row.update(result)
            if i % 10 == 0 or i == len(tasks):
                checkpoint()
                print(f'{already_saved + i}/{len(rows)} saved in {time.perf_counter() - started:.1f} s', flush=True)
        if not pending and output is not None and output != path:
            checkpoint()
    finally:
        pool.shutdown(cancel_futures=True)

    print(f'Saved {len(rows)} records to {target.resolve()}')
    totals = Counter(row['count_status'] for row in rows)
    for status, count in sorted(totals.items()):
        print(f'{status}: {count}')
    print(f'Elapsed: {time.perf_counter() - started:.1f} s')
    if refresh_failures:
        print(f'{refresh_failures} refresh lookups failed; previous evidence retained.')
    return int(totals['lookup_failed'] > 0 or refresh_failures > 0)


def download_file(entry, root):
    if entry['issue']: raise ValueError(entry['issue'])
    url = secure_url(entry['url'])
    name = entry['filename']
    if not name or name in ('.', '..') or '/' in name or '\\' in name or ':' in name or any(ord(c) < 32 for c in name):
        raise ValueError(f'Unsafe file name: {name!r}')
    directory = root / entry['level'] / entry['accession']
    directory.mkdir(parents=True, exist_ok=True)
    target = directory / name
    if target.exists(): raise FileExistsError(f'Already exists, not overwritten: {target}')
    request = Request(url, headers={'User-Agent': USER_AGENT})
    with urlopen(request, timeout=90) as response:
        secure_url(response.geturl())
        expected = response.headers.get('Content-Length')
        expected = int(expected) if expected and expected.isdigit() else None
        # Exclusive creation avoids clobbering an existing file. On failure the
        # partial file is removed so a future run can retry it.
        with target.open('xb') as out:
            try:
                written = 0
                while True:
                    block = response.read(1024 * 1024)
                    if not block: break
                    out.write(block); written += len(block)
                if expected is not None and written != expected:
                    raise IOError(f'Incomplete download: received {written} of {expected} bytes')
            except BaseException:
                out.close(); target.unlink(missing_ok=True); raise
    return target


def read_catalog(catalog_path):
    with catalog_path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        if "gse" not in (reader.fieldnames or []):
            raise ValueError(f"{catalog_path} must have a gse column.")
        return [row["gse"] or "" for row in reader]


def parse_samples(text, expected):
    by_sample = {}
    record = None
    for line in text.splitlines():
        if line.startswith("^"):
            gsm = SAMPLE.fullmatch(line)
            record = by_sample.setdefault(gsm[1].upper(), {"relation": [], EXTRACT_PROTOCOLS[0]: []}) if gsm and gsm[1].upper() in expected else None
        elif record is not None and (field := SAMPLE_FIELD.fullmatch(line)):
            key, value = field[1].lower(), field[2].strip()
            if key in GEO_FIELDS and value:
                record.setdefault(key, []).append(value)
    return {gsm: record for gsm, record in by_sample.items() if record.get("title")}


def fetch_study(gse, pace, *, series=None):
    if series is None:
        series = geo_metadata(gse, series_only=True, timeout=45, before_request=pace)
    design = "\n".join(series_values(series, "overall_design"))
    expected = {gsm.upper() for gsm in SERIES_SAMPLE.findall(series)}
    if not expected:
        if REANALYSIS.search(series) and not request_geo_text(gse, "gsm", 60, pace).strip():
            return {}, design
        raise ValueError("GEO lists no sample accessions for this series.")
    usable = parse_samples(request_geo_text(gse, "gsm", 60, pace), expected)
    if usable.keys() != expected:
        raise ValueError(f"GEO returned metadata for {len(usable)} of {len(expected)} listed samples.")
    return usable, design


def field_values(record, keys):
    values = []
    for key in keys:
        value = record.get(key)
        values.extend(value if isinstance(value, list) else [value])
    return "\n".join(dict.fromkeys(v.strip() for v in values if isinstance(v, str) and v.strip()))


def rna_seq_strategy(row):
    return re.sub(r"[\W_]+", "", row.get("library_strategy", "").casefold())


def normalize_seq_text(text):
    text = text.casefold().replace("×", "x").replace("®", "").replace("™", "")
    return re.sub(r"[\s_\-\u2010-\u2015]+", " ", text).strip()


def is_ribo_seq(row, strategy):
    if strategy in RIBO_SEQ_STRATEGIES:
        return True
    if strategy not in {"rnaseq", "other"}:
        return False
    raw_title = row.get("title", "")
    title = normalize_seq_text(raw_title)
    characteristics = normalize_seq_text(row.get("characteristics", ""))
    if (RNA_SEQ.search(title) or OTHER_FOOTPRINTING_ASSAY.search(title)
            or RIBO_SEQ_INPUT_TITLE.match(raw_title) or RIBO_SEQ_INPUT_LIBRARY.search(characteristics)):
        return False
    # Whole assay labels distinguish this library from shared filenames and methods.
    return bool(
        (RIBO_SEQ_METHOD.search(title) and not DESIGN_REFERENCE.search(title))
        or RIBO_SEQ_LIBRARY.search(characteristics)
        or any(RIBO_SEQ_DESCRIPTION.fullmatch(normalize_seq_text(line).rstrip("."))
               for line in row.get("description", "").splitlines())
        or any(RIBO_SEQ_LIBRARY.fullmatch(normalize_seq_text(line).rstrip("."))
               for line in row.get("data_processing", "").splitlines() if ":" in line)
    )


def study_seq_type(designs):
    evidence = set()
    for design in designs:
        single = bool(SINGLE_CELL_RNA.search(design))
        bulk = bool(BULK_RNA.search(design))
        if not (single or bulk):
            continue
        untyped = RNA_SEQ.search(SINGLE_CELL_RNA.sub("", BULK_RNA.sub("", design)))
        if (single == bulk or untyped or MIXED_RNA_METHODS.search(design)
                or DESIGN_REFERENCE.search(design) or OTHER_RNA_METHOD.search(design)):
            return UNKNOWN_SEQ
        evidence.add(SINGLE_CELL_SEQ if single else BULK_SEQ)
    return evidence.pop() if len(evidence) == 1 else UNKNOWN_SEQ


def classify_seq_type(row, protocol="", designs=(), *, allow_fallback=True):
    """Classify from GSM evidence, study design, then the transcriptomic bulk default."""
    strategy = rna_seq_strategy(row)
    if is_ribo_seq(row, strategy):
        return RIBO_SEQ
    if strategy not in RNA_SEQ_STRATEGIES:
        return UNKNOWN_SEQ

    names = normalize_seq_text(" ".join(row.get(key, "") for key in ("title", "description", "characteristics")))
    processing = normalize_seq_text(row.get("data_processing", ""))
    methods = f"{normalize_seq_text(protocol)} {processing}".strip()
    sample_text = f"{names}. {methods}"
    source = normalize_seq_text(row.get("library_source", ""))
    if source == "transcriptomic single cell":
        title = normalize_seq_text(row.get("title", ""))
        if strategy == "bulkrnaseq" or BULK_RNA.search(title) or SPATIAL_RNA_METHOD.search(sample_text):
            return UNKNOWN_SEQ
        return SINGLE_CELL_SEQ
    if (OTHER_RNA_METHOD.search(sample_text) or MIXED_RNA_METHODS.search(sample_text)
            or source.startswith("genomic") or normalize_seq_text(row.get("molecule", "")) == "nuclear rna"):
        return UNKNOWN_SEQ
    sentences = [sentence for sentence in re.split(r"(?<=[.;!?])\s+", methods)
                 if not DESIGN_REFERENCE.search(sentence)]
    assay_methods = " ".join(sentences)
    assay_text = f"{names}. {assay_methods}"
    single = (strategy in {"scrnaseq", "singlecellrnaseq"} or SINGLE_CELL_RNA.search(assay_text)
              or SINGLE_CELL_LIBRARY.search(assay_methods)
              or (CELL_BARCODES.search(assay_methods) and CELL_COUNTS.search(assay_methods)))
    bulk = strategy == "bulkrnaseq" or BULK_RNA.search(assay_text)
    if bulk and single:
        return UNKNOWN_SEQ
    if single:
        return SINGLE_CELL_SEQ
    if bulk:
        return BULK_SEQ

    designs = [normalize_seq_text(design) for design in designs if design]
    other_design = any(OTHER_RNA_METHOD.search(design) for design in designs)
    library = LIBRARY_PREP.search(methods)
    extracted = RNA_EXTRACTION.search(methods)
    pooled_input = library and any(
        float(amount) >= (1 if unit == "ng" else 0.001)
        for sentence in sentences if RNA_INPUT_CONTEXT.search(sentence)
        for amount, unit in RNA_INPUT_AMOUNT.findall(sentence) + RNA_INPUT_AMOUNT_PAREN.findall(sentence)
    )
    cell_resolved = CELL_BARCODES.search(methods) or CELL_RESOLVED_CONTEXT.search(methods)
    sample_library = (CONVENTIONAL_CDNA_LIBRARY.search(assay_methods) and PER_SAMPLE_EXPRESSION.search(processing)
                      and not cell_resolved)
    pooled_cdna = POOLED_CELL_CDNA.search(assay_methods) and not cell_resolved
    bulk_prep = pooled_input or pooled_cdna or (extracted and (BULK_RNA_KIT.search(methods)
                                                              or sample_library
                                                              or (library and POOLED_RNA_SOURCE.search(methods))))
    if bulk_prep:
        competing_design = other_design or any(SINGLE_CELL_RNA.search(design) for design in designs)
        return UNKNOWN_SEQ if competing_design else BULK_SEQ
    if other_design or not allow_fallback:
        return UNKNOWN_SEQ
    design_type = study_seq_type(designs)
    if design_type != UNKNOWN_SEQ:
        return design_type
    if strategy == "rnaseq" and source == "transcriptomic":
        details = normalize_seq_text(f"{row.get('source_name', '')} {row.get('instrument_model', '')}")
        metadata = " ".join((sample_text, details, *designs))
        if not any(pattern.search(metadata) for pattern in (
            BULK_DEFAULT_BLOCKER, OTHER_RNA_METHOD, CELL_BARCODES, CELL_COUNTS, CELL_RESOLVED_CONTEXT
        )):
            return BULK_SEQ
    return UNKNOWN_SEQ


def prepare_seq_type_cache(database):
    database.execute("""CREATE TABLE IF NOT EXISTS sample_extract_protocol (
        gsm TEXT PRIMARY KEY, protocol TEXT NOT NULL
    )""")
    database.execute("""CREATE TABLE IF NOT EXISTS study_design (
        gse TEXT PRIMARY KEY, overall_design TEXT NOT NULL
    )""")


def fetch_sample_protocols(accession, expected, pace):
    target = "gsm" if GSE.fullmatch(accession) else "self"
    text = request_geo_text(accession, target, 35, pace)
    protocols = {gsm: field_values(record, EXTRACT_PROTOCOLS)
                 for gsm, record in parse_samples(text, expected).items()}
    if not protocols and target == "self":
        if accession in text and re.search(r"was deleted|is currently private", text, re.I):
            return {accession: ""}
        raise ValueError("GEO did not return the requested sample record.")
    return protocols


def cache_sample_protocols(database, rows, pace):
    prepare_seq_type_cache(database)
    protocols = dict(database.execute("SELECT gsm, protocol FROM sample_extract_protocol"))
    pending = {gsm for gsm, row in rows.items()
               if rna_seq_strategy(row) in RNA_SEQ_STRATEGIES and gsm not in protocols}
    if not pending:
        return protocols, False
    by_study = defaultdict(set)
    for gsm in pending:
        for gse in GSE.findall(rows[gsm]["gse_ids"]):
            by_study[gse].add(gsm)
    requests = {}
    unassigned = set(pending)
    for gse, members in sorted(by_study.items(), key=lambda item: (-len(item[1]), item[0])):
        if expected := members & unassigned:
            requests[gse] = expected
            unassigned -= expected
    print(f"Checking extraction protocols for {len(pending):,} GSMs across {len(requests):,} series.", flush=True)
    failed = 0
    with ThreadPoolExecutor(max_workers=4) as pool:
        jobs = {pool.submit(fetch_sample_protocols, gse, members, pace): gse for gse, members in requests.items()}
        for index, job in enumerate(as_completed(jobs), 1):
            gse = jobs[job]
            try:
                found = job.result()
            except (OSError, HTTPException, ValueError) as exc:
                failed += 1
                print(f"{gse} protocol lookup failed. {exc}", file=sys.stderr)
                if index == failed == 4:
                    for remaining in jobs:
                        remaining.cancel()
                    return protocols, True
            else:
                unassigned.update(requests[gse] - found.keys())
                with database:
                    database.executemany("INSERT OR REPLACE INTO sample_extract_protocol VALUES (?, ?)", found.items())
                protocols.update(found)
            if index % 100 == 0 or index == len(jobs):
                print(f"Checked extraction protocols for {index:,}/{len(jobs):,} series.", flush=True)

        jobs = {pool.submit(fetch_sample_protocols, gsm, {gsm}, pace): gsm for gsm in sorted(unassigned)}
        for job in as_completed(jobs):
            try:
                found = job.result()
            except (OSError, HTTPException, ValueError) as exc:
                failed += 1
                print(f"{jobs[job]} protocol lookup failed. {exc}", file=sys.stderr)
                continue
            with database:
                database.executemany("INSERT OR REPLACE INTO sample_extract_protocol VALUES (?, ?)", found.items())
            protocols.update(found)
    return protocols, bool(failed)


def biosample_accessions(text):
    return {accession.upper() for accession in SAMN.findall(text)}


def geo_biosample_links(record):
    accessions = set()
    for relation in record.get("relation", ()):
        label, _, value = relation.partition(":")
        if label.strip().casefold() == "biosample":
            accessions.update(biosample_accessions(value))
    return accessions


def biological_material(attributes):
    fields = {}
    for name, value in attributes:
        key = re.sub(r"[\s_-]+", "_", name.strip().lower())
        value = " ".join(value.split())
        if value.casefold() not in MISSING_MATERIAL:
            fields.setdefault(key, value)
    for key in ("bio_material", "biological_material", "biomaterial"):
        if key in fields:
            return fields[key]
    if cell_line := fields.get("cell_line"):
        culture = fields.get("culture_conditions")
        return f"{cell_line} ({culture})" if culture else cell_line
    material_fields = ("tissue", "host_tissue_sampled", "source_name", "isolation_source", "cell_type", "sample_type")
    return next((fields[key] for key in material_fields if key in fields), "")


def geo_biological_material(row):
    # Some older exports separate submitted characteristic labels with commas.
    characteristics = re.split(r"\n|,(?=\s*[\w /-]+:)", row.get("characteristics", ""))
    fields = [tuple(value.split(":", 1)) for value in characteristics if ":" in value]
    fields.extend(("source_name", source) for source in row.get("source_name", "").splitlines())
    return biological_material(fields)


def fetch_biosample_batch(links, pace):
    """Resolve explicit GEO links and match other records using their submitted GSM IDs."""
    accessions = set().union(*links.values())
    ids = set(accessions)
    unlinked = {gsm for gsm, known in links.items() if not known}
    if unlinked:
        term = " OR ".join(f"{gsm}[Accession]" for gsm in sorted(unlinked))
        search = entrez_json("esearch", before_request=pace, post=True, db="biosample",
                             term=term, retmax=10000, tool="crc_platform")["esearchresult"]
        if int(search["count"]) != len(search["idlist"]):
            raise ValueError("NCBI returned an incomplete BioSample search response.")
        ids.update(search["idlist"])

    matched = {gsm: set(known) for gsm, known in links.items()}
    materials = {}
    ids = sorted(ids)
    for start in range(0, len(ids), BIOSAMPLE_BATCH_SIZE):
        params = {"db": "biosample", "id": ",".join(ids[start:start + BIOSAMPLE_BATCH_SIZE]),
                  "retmode": "xml", "tool": "crc_platform"}
        root = request_entrez("efetch", params, ET.parse, before_request=pace).getroot()
        if root.tag != "BioSampleSet" or root.find(".//ERROR") is not None:
            raise ValueError("Unexpected NCBI BioSample XML response.")
        for record in root.findall("BioSample"):
            accession = record.get("accession", "").upper()
            if not SAMN.fullmatch(accession):
                continue
            gsm_ids = set()
            for identifier in record.findall("./Ids/Id"):
                gsm = (identifier.text or "").strip().upper()
                if identifier.get("db", "").casefold() == "geo" and gsm in unlinked:
                    gsm_ids.add(gsm)
            for gsm in gsm_ids:
                matched[gsm].add(accession)
            if accession in accessions or gsm_ids:
                materials[accession] = biological_material(
                    (attribute.get("harmonized_name") or attribute.get("attribute_name", ""), attribute.text or "")
                    for attribute in record.findall("./Attributes/Attribute")
                )
    results = {}
    for gsm, accessions in matched.items():
        known = sorted(accessions)
        labels = dict.fromkeys(materials[accession] for accession in known if materials.get(accession))
        results[gsm] = ("\n".join(known), "\n".join(labels))
    return results


def cached_biosamples(database, links, pace):
    database.execute("""CREATE TABLE IF NOT EXISTS sample_biosample (
        gsm TEXT PRIMARY KEY, biosample TEXT NOT NULL, biological_material TEXT NOT NULL
    )""")
    cached = {gsm: (biosample, material) for gsm, biosample, material in database.execute(
        "SELECT gsm, biosample, biological_material FROM sample_biosample"
    )}
    pending_links = {}
    for gsm, known in links.items():
        previous = biosample_accessions(cached.get(gsm, ("", ""))[0])
        if gsm not in cached or known - previous:
            pending_links[gsm] = known | previous
    pending = list(pending_links)
    if not pending:
        return cached, False
    print(f"Looking up BioSample metadata for {len(pending):,} GSMs.", flush=True)
    completed = 0
    batches = (pending[start:start + BIOSAMPLE_BATCH_SIZE] for start in range(0, len(pending), BIOSAMPLE_BATCH_SIZE))
    with ThreadPoolExecutor(max_workers=4) as pool:
        jobs = [pool.submit(fetch_biosample_batch, {gsm: pending_links[gsm] for gsm in batch}, pace) for batch in batches]
        for i, job in enumerate(as_completed(jobs), 1):
            try:
                results = job.result()
            except (OSError, HTTPException, ValueError, ET.ParseError, KeyError) as exc:
                for remaining in jobs:
                    remaining.cancel()
                print(f"BioSample lookup stopped after {completed:,}/{len(pending):,} GSMs: {exc}", file=sys.stderr)
                return cached, True
            with database:
                database.executemany("""INSERT INTO sample_biosample VALUES (?, ?, ?)
                    ON CONFLICT(gsm) DO UPDATE SET biosample=excluded.biosample,
                        biological_material=excluded.biological_material
                """, ((gsm, *fields) for gsm, fields in results.items()))
            cached.update(results)
            completed += len(results)
            if i % 10 == 0 or i == len(jobs):
                print(f"Checked BioSample metadata for {completed:,}/{len(pending):,} GSMs.", flush=True)
    return cached, False


def fill_biosample_fields(row, annotations, direct_links=()):
    accessions = biosample_accessions(row.get("biosample", ""))
    accessions.update(direct_links)
    if annotations is not None:
        reported, material = annotations
        accessions.update(biosample_accessions(reported))
        if material or not row.get("biological_material", "").strip():
            row["biological_material"] = material or geo_biological_material(row)
    if accessions:
        row["biosample"] = "\n".join(sorted(accessions))


def read_sample_export(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        columns = reader.fieldnames or []
        if not {"gsm", "gse_ids"}.issubset(columns) or len(columns) != len(set(columns)):
            raise ValueError(f"{path} must have unique columns including gsm and gse_ids.")
        rows = {}
        for row in reader:
            gsm = row["gsm"]
            if None in row or None in row.values() or not re.fullmatch(r"GSM\d+", gsm or ""):
                raise ValueError(f"{path} has an invalid sample record ending at line {reader.line_num}.")
            if gsm in rows:
                raise ValueError(f"{path} contains duplicate GSM accession {gsm}.")
            rows[gsm] = row
        return columns, rows


def write_sample_export(output, columns, rows):
    with TemporaryDirectory(dir=output.parent) as directory:
        staged = Path(directory) / "sample_export.tmp"
        with staged.open("w", encoding="utf-8-sig", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=columns)
            writer.writeheader()
            writer.writerows(rows.values())
        staged.replace(output)


def read_study_samples(database, studies):
    for gse in studies:
        row = database.execute("SELECT payload FROM study_metadata WHERE gse=?", (gse,)).fetchone()
        if row is not None and row[0] is not None:
            yield gse, json.loads(row[0])


def seq_type_study_designs(database, catalog=None):
    source = catalog or STUDY_CATALOG
    designs = {}
    if catalog is not None or source.is_file():
        _, rows = read_catalog_rows(source)
        designs.update((row["gse"].strip().upper(), row["geo_overall_design"])
                       for row in rows if row.get("gse") and row.get("geo_overall_design"))
    designs.update(database.execute("SELECT gse, overall_design FROM study_design WHERE overall_design <> ''"))
    return designs


def label_seq_types(rows, protocols, designs, *, selected=None):
    update = {gsm for gsm, row in rows.items()
              if selected is None or gsm in selected or row.get("seq_type") not in SEQ_TYPES}
    affected_studies = {gse for gsm in update for gse in GSE.findall(rows[gsm]["gse_ids"])}
    observed = defaultdict(set)
    unresolved = []
    for gsm, row in rows.items():
        gses = GSE.findall(row["gse_ids"])
        if gsm not in update and affected_studies.isdisjoint(gses):
            continue
        notes = [designs[gse] for gse in gses if gse in designs]
        protocol = protocols.get(gsm, "")
        measured = classify_seq_type(row, protocol, notes, allow_fallback=False)
        if gsm in update:
            row["seq_type"] = measured
            if measured == UNKNOWN_SEQ and rna_seq_strategy(row) in RNA_SEQ_STRATEGIES:
                unresolved.append((row, protocol, gses, notes))
        if measured in (BULK_SEQ, SINGLE_CELL_SEQ):
            for gse in gses:
                observed[gse].add(measured)
    # Only sample evidence can rule out a fallback for other GSMs in its study.
    for row, protocol, gses, notes in unresolved:
        proposed = classify_seq_type(row, protocol, notes)
        if proposed != UNKNOWN_SEQ and all(observed[gse] <= {proposed} for gse in gses):
            row["seq_type"] = proposed


def resolve_geo_biosamples(database, links, memberships, annotations, pace):
    unlinked = {gsm for gsm in memberships if not annotations[gsm][0]}
    if not unlinked:
        return annotations, False
    studies = sorted({gse for gsm in unlinked for gse in memberships[gsm]})
    print(f"Checking GEO relations for {len(unlinked):,} GSMs.", flush=True)
    _, failed = cache_study_samples(database, studies, pace, require_relations=True)
    direct = defaultdict(set)
    for _, records in read_study_samples(database, studies):
        for gsm in unlinked.intersection(records):
            if accessions := geo_biosample_links(records[gsm]):
                direct[gsm].update(accessions)
    links.update(direct)
    if direct:
        annotations, lookup_failed = cached_biosamples(database, direct, pace)
        failed += lookup_failed
    return annotations, bool(failed)


def export_samples(database, studies, output, pace, *, merge=False, catalog=None):
    prepare_seq_type_cache(database)
    samples, queried = defaultdict(dict), defaultdict(set)
    for gse, records in read_study_samples(database, studies):
        for gsm, record in records.items():
            queried[gsm].add(gse)
            for key, values in record.items():
                samples[gsm].setdefault(key, {}).update(dict.fromkeys(values))
    if merge and not samples:
        return 0, False

    links = {gsm: geo_biosample_links(record) for gsm, record in samples.items()}
    annotations, failed = cached_biosamples(database, links, pace)
    if not failed:
        legacy_memberships = {gsm: queried[gsm] for gsm, record in samples.items() if "relation" not in record}
        annotations, failed = resolve_geo_biosamples(database, links, legacy_memberships, annotations, pace)

    membership_fields = ("gse_ids", "queried_gse_ids")
    columns = ["gsm", *membership_fields, *EXPORT_FIELDS, *BIOSAMPLE_FIELDS, "seq_type"]
    with database:
        # Serialize writes to CSVs that share a checkpoint.
        database.execute("BEGIN IMMEDIATE")
        existing_columns, rows = read_sample_export(output) if merge else ([], {})
        columns = list(dict.fromkeys(existing_columns + columns))
        for gsm in sorted(samples, key=lambda accession: int(accession[3:])):
            record = {key: list(values) for key, values in samples[gsm].items()}
            reported = {gse for value in record.get("series_id", []) for gse in GSE.findall(value)}
            saved = rows.setdefault(gsm, {"gsm": gsm})
            for field, accessions in zip(membership_fields, (reported | queried[gsm], queried[gsm])):
                previous = json.loads(saved.get(field) or "[]")
                if not isinstance(previous, list) or any(
                    not isinstance(gse, str) or not GSE.fullmatch(gse) for gse in previous
                ):
                    raise ValueError(f"{output} has invalid {field} for {gsm}.")
                saved[field] = json.dumps(sorted(set(previous) | accessions))
            for field, keys in EXPORT_FIELDS.items():
                if not saved.get(field, "").strip():
                    saved[field] = field_values(record, keys)
            fill_biosample_fields(saved, annotations.get(gsm), links[gsm])
        protocols = dict(database.execute("SELECT gsm, protocol FROM sample_extract_protocol"))
        label_seq_types(rows, protocols, seq_type_study_designs(database, catalog), selected=samples)
        write_sample_export(output, columns, rows)
    return len(samples), failed


def backfill_biosamples(args, pace):
    output = (args.output or SAMPLE_METADATA).resolve()
    _, rows = read_sample_export(output)
    if args.dry_run:
        print(f"Selected {len(rows):,} saved GEO samples.")
        return 0
    links = {gsm: biosample_accessions(row.get("biosample", "")) for gsm, row in rows.items()}
    checkpoint = output.with_suffix(".gse.checkpoint.sqlite")
    with closing(sqlite3.connect(checkpoint)) as db:
        annotations, failed = cached_biosamples(db, links, pace)
        if not failed:
            memberships = {gsm: GSE.findall(row["gse_ids"]) for gsm, row in rows.items() if not annotations[gsm][0]}
            annotations, failed = resolve_geo_biosamples(db, links, memberships, annotations, pace)
        with db:
            db.execute("BEGIN IMMEDIATE")
            columns, rows = read_sample_export(output)
            for gsm, row in rows.items():
                fill_biosample_fields(row, annotations.get(gsm), links.get(gsm, ()))
            write_sample_export(output, list(dict.fromkeys([*columns, *BIOSAMPLE_FIELDS])), rows)
    print(f"Saved {len(rows):,} GSMs to {output}. "
          f"{sum(bool(row.get('biosample')) for row in rows.values()):,} with SAMN accessions, "
          f"{sum(bool(row.get('biological_material')) for row in rows.values()):,} with biological material.")
    return int(failed)


def backfill_seq_types(args, pace):
    output = (args.output or SAMPLE_METADATA).resolve()
    _, rows = read_sample_export(output)
    if args.dry_run:
        print(f"Selected {len(rows):,} saved GEO samples.")
        return 0
    checkpoint = output.with_suffix(".gse.checkpoint.sqlite")
    if args.catalog is not None and args.catalog.resolve() in {output, checkpoint}:
        raise ValueError("Choose an output path separate from the input catalog.")
    with closing(sqlite3.connect(checkpoint)) as database:
        if args.catalog is not None:
            read_catalog_rows(args.catalog)
        _, failed = cache_sample_protocols(database, rows, pace)
        if failed:
            print("Repeat the command to resume the extraction protocol lookups.", file=sys.stderr)
            return 1
        with database:
            database.execute("BEGIN IMMEDIATE")
            columns, rows = read_sample_export(output)
            protocols = dict(database.execute("SELECT gsm, protocol FROM sample_extract_protocol"))
            designs = seq_type_study_designs(database, args.catalog)
            label_seq_types(rows, protocols, designs)
            write_sample_export(output, list(dict.fromkeys([*columns, "seq_type"])), rows)
    counts = Counter(row["seq_type"] for row in rows.values())
    print(f"Saved {len(rows):,} GSMs to {output}.")
    for seq_type in SEQ_TYPES:
        print(f"  {seq_type} {counts[seq_type]:,}")
    return 0


def sample_request_pacer():
    lock = Lock()
    next_request = 0.0

    def pace():
        nonlocal next_request
        with lock:
            time.sleep(max(0, next_request - time.monotonic()))
            next_request = time.monotonic() + 0.4

    return pace


def cache_study_samples(db, studies, pace, *, limit=None, require_relations=False):
    db.execute("""CREATE TABLE IF NOT EXISTS study_metadata (
        gse TEXT PRIMARY KEY, payload TEXT, error TEXT
    )""")
    prepare_seq_type_cache(db)
    if require_relations:
        complete = {gse for gse, records in read_study_samples(db, studies)
                    if all("relation" in record for record in records.values())}
    else:
        complete = {gse for gse, in db.execute("SELECT gse FROM study_metadata WHERE payload IS NOT NULL")}
    pending = [gse for gse in studies if gse not in complete][:limit]
    print(f"Fetching {len(pending):,} series.", flush=True)
    failed = 0
    with ThreadPoolExecutor(max_workers=4) as pool:
        futures = {pool.submit(fetch_study, gse, pace): gse for gse in pending}
        for i, future in enumerate(as_completed(futures), 1):
            gse = futures[future]
            try:
                records, design = future.result()
                payload, error = json.dumps(records, ensure_ascii=False), None
                complete.add(gse)
            except (OSError, HTTPException, ValueError) as exc:
                payload, error = None, str(exc)
                failed += 1
                print(f"{gse}: {error}", flush=True)
            with db:
                db.execute("""INSERT INTO study_metadata (gse,payload,error) VALUES (?,?,?)
                    ON CONFLICT(gse) DO UPDATE SET payload=excluded.payload, error=excluded.error
                    WHERE excluded.payload IS NOT NULL OR study_metadata.payload IS NULL
                """, (gse, payload, error))
                if payload is not None:
                    db.execute("INSERT OR REPLACE INTO study_design VALUES (?, ?)", (gse, design))
                    db.executemany("""INSERT INTO sample_extract_protocol VALUES (?, ?)
                        ON CONFLICT(gsm) DO UPDATE SET protocol=excluded.protocol
                        WHERE excluded.protocol <> '' OR sample_extract_protocol.protocol = ''
                    """, ((gsm, field_values(record, EXTRACT_PROTOCOLS)) for gsm, record in records.items()
                          if rna_seq_strategy({"library_strategy": field_values(record, ("library_strategy",))})
                          in RNA_SEQ_STRATEGIES))
            if i % 25 == 0 or i == len(pending):
                print(f"Processed {i:,}/{len(pending):,} requested series.", flush=True)
    completed = len(complete.intersection(studies))
    print(f"Completed {completed:,}/{len(studies):,} series.")
    return completed, failed


def export_study_samples(args, pace):
    accessions = read_catalog(args.catalog) if args.catalog is not None else args.gse
    studies = list(dict.fromkeys(accession.strip().upper() for accession in accessions))
    if not studies or any(not GSE.fullmatch(gse) for gse in studies):
        raise ValueError("Provide one or more valid GSE accessions, such as GSE350441.")
    print(f"Selected {len(studies):,} GEO studies.", flush=True)
    if args.dry_run:
        return 0
    output = (args.output or DEFAULT_SAMPLE_OUTPUT).resolve()
    if args.merge and not output.is_file():
        raise ValueError(f"--merge requires an existing sample CSV at {output}.")
    checkpoint = output.with_suffix(".gse.checkpoint.sqlite")
    if args.catalog is not None and args.catalog.resolve() in {output, checkpoint}:
        raise ValueError("Choose an output path separate from the input catalog.")
    output.parent.mkdir(parents=True, exist_ok=True)

    print(f"Checkpoint: {checkpoint}", flush=True)
    with closing(sqlite3.connect(checkpoint)) as db:
        completed, failed = cache_study_samples(db, studies, pace, limit=args.limit)
        if completed:
            exported, lookup_failed = export_samples(db, studies, output, pace, merge=args.merge, catalog=args.catalog)
            failed += lookup_failed
            if args.merge:
                print(f"Merged {exported:,} unique GSMs into {output}")
            else:
                print(f"Saved {exported:,} unique GSMs to {output}")
    return int(failed > 0)


def run_files(args, parser):
    if args.classify_csv:
        if args.accession or args.series_only:
            parser.error('--classify-csv reads all accessions and includes sample metadata')
        try:
            cache = load_count_sample_cache(args.sample_cache) if args.sample_cache else None
            if args.screen_limit is not None and args.screen_limit < 1:
                parser.error('--screen-limit must be positive')
            if args.series_first and cache is None:
                parser.error('--series-first requires --sample-cache')
            return classify_csv(args.classify_csv, args.output, refresh_evidence=args.refresh_evidence,
                                refresh_all=args.refresh_all, sample_cache=cache, screen_limit=args.screen_limit,
                                series_first=args.series_first, skip_failed=args.skip_failed)
        except (OSError, ValueError) as exc:
            print(f'CSV screening failed: {exc}', file=sys.stderr)
            return 1
    if args.refresh_evidence or args.refresh_all or args.sample_cache or args.screen_limit is not None or args.series_first or args.skip_failed:
        parser.error('Count screening options require --classify-csv')
    if not args.accession:
        parser.error('Provide a GEO accession or --classify-csv')
    accession = args.accession.strip().upper()
    if not re.fullmatch(r'GSE\d+', accession): parser.error('Accession must be a GSE followed by digits')
    if args.classify_counts:
        if args.series_only or args.output:
            parser.error('--classify-counts uses sample metadata and prints the result')
        try:
            print(json.dumps({'gse': accession, **classify_counts(accession)}, indent=2))
        except (OSError, ValueError) as exc:
            print(f'GEO lookup failed: {exc}', file=sys.stderr)
            return 1
        return 0
    try:
        metadata = geo_metadata(accession, args.series_only)
        entries, relations = extract_files(metadata, accession)
    except (ValueError, HTTPError, URLError, TimeoutError) as exc:
        print(f'GEO lookup failed: {exc}', file=sys.stderr); return 1
    matrix_error = None
    try:
        matrices = series_matrices(accession)
    except (ValueError, HTTPError, URLError, TimeoutError, OSError) as exc:
        matrices = []
        matrix_error = exc
    print(f'{accession}: {len(entries)} supplementary file links (series' + (' only' if args.series_only else ' and samples') + ')')
    for i, e in enumerate(entries, 1):
        print(f"{i}. [{e['level']} {e['accession']}] {e['filename']}" + (' [possible count file]' if e['count_candidate'] else '') + (' [unsupported link]' if e['issue'] else ''))
        print(f"   {e['url']}")
    print(f'\n{accession}: {len(matrices)} series matrix file(s)')
    for e in matrices:
        print(f"  [series matrix {e['accession']}] {e['filename']}")
        print(f"   {e['url']}")
    if matrix_error:
        print(f'  Could not check series matrix directory: {matrix_error}', file=sys.stderr)
    elif not matrices:
        print('  No series matrix files found.')
    if relations:
        print('\nRelated records (raw reads may be in SRA):')
        for relation in relations: print('  ' + relation)
    if not args.download_counts and not args.download_all:
        print('\nListing only. Use --download-counts or --download-all to download.')
        return 1 if matrix_error else 0
    selected = [e for e in entries if args.download_all or e['count_candidate']]
    if args.download_all: selected += matrices
    if not selected:
        print('\nNo matching files found. Check the complete listing and GEO record.'); return 1 if matrix_error else 0
    root = args.output if args.output else Path(__file__).resolve().parent / 'test_data' / accession
    failures = 0
    for entry in selected:
        try:
            print(f"Downloading {entry['filename']} ...", flush=True)
            saved = download_file(entry, root)
            print(f'  Saved: {saved}')
        except (ValueError, OSError, HTTPError, URLError, TimeoutError) as exc:
            failures += 1; print(f'  Failed: {exc}', file=sys.stderr)
    print(f'\nSelected {len(selected)} files; failures: {failures}')
    print('Inspect the data format before analysis; count-like names can refer to normalized data.')
    return 1 if failures or matrix_error else 0


def run_samples(args, parser):
    if args.biosample_only or args.seq_type_only:
        if args.biosample_only and (args.gse or args.catalog is not None or args.merge or args.limit is not None):
            parser.error("--biosample-only reads the saved CSV and takes only --output or --dry-run.")
        if args.seq_type_only and (args.gse or args.merge or args.limit is not None):
            parser.error("--seq-type-only reads the saved CSV and takes --catalog, --output, and --dry-run.")
    elif bool(args.gse) == (args.catalog is not None):
        parser.error("Provide GSE accessions, --catalog, --biosample-only, or --seq-type-only.")
    if args.limit is not None and args.limit < 1:
        parser.error("--limit must be positive")
    try:
        pace = sample_request_pacer()
        if args.seq_type_only:
            return backfill_seq_types(args, pace)
        if args.biosample_only:
            return backfill_biosamples(args, pace)
        return export_study_samples(args, pace)
    except (OSError, ValueError, csv.Error, sqlite3.Error) as exc:
        parser.exit(1, f"{exc}\n")


# Study catalog search and enrichment

DEFAULT_SEARCH_CONFIG = Path(__file__).resolve().with_name('geo_search.yaml')
DEFAULT_CATALOG = Path('crc_geo_search_results.csv')
DEFAULT_ENRICHMENT_INPUT = Path('pephub_colorectal_extended.csv')
DEFAULT_ENRICHMENT_OUTPUT = Path('pephub_colorectal_geo_types.csv')
FIELDS = ['gse', 'title', 'geo_release_status', 'sample_count', 'geo_experiment_type', 'geo_overall_design', 'geo_species']


def load_search_config(path):
    try:
        import yaml
    except ImportError as exc:
        raise ValueError(
            'YAML discovery settings require PyYAML. From CRC_platform, run '
            'python -m pip install -r scripts/api_scripts/requirements.txt'
        ) from exc

    with path.open(encoding='utf-8-sig') as stream:
        try:
            config = yaml.safe_load(stream)
        except yaml.YAMLError as exc:
            raise ValueError(f'Invalid YAML in {path}: {exc}') from exc
    if not isinstance(config, dict) or config.keys() != {'species', 'assay', 'search_terms'}:
        raise ValueError(f'{path} must define species, assay, and search_terms.')

    terms = config['search_terms']
    if not isinstance(terms, list) or not terms:
        raise ValueError(f'{path}: search_terms must be a nonempty list.')
    for name, values in (('species', [config['species']]), ('assay', [config['assay']]),
                         ('search_terms', terms)):
        if any(not isinstance(value, str) or not value.strip() or re.search(r'["\x00-\x1f\x7f]', value)
               for value in values):
            raise ValueError(f'{path}: {name} must contain nonempty text without double quotes or control characters.')
    return {
        'species': config['species'].strip(),
        'assay': config['assay'].strip(),
        'search_terms': [term.strip() for term in terms],
    }


def build_search_query(config):
    terms = ' OR '.join(f'"{term}"' for term in config['search_terms'])
    return (
        f'GSE[Entry Type] AND "{config["species"]}"[Organism] '
        f'AND "{config["assay"]}"[DataSet Type] AND ({terms})'
    )


def read_catalog_rows(path):
    with path.open(encoding='utf-8-sig', newline='') as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames or 'gse' not in reader.fieldnames:
            raise ValueError(f'{path} must have a gse column')
        return reader.fieldnames, list(reader)


def fetch_geo_series(gse, *, before_request=None):
    """Fetch a validated GEO series in brief SOFT format."""
    if not GSE.fullmatch(gse.upper()):
        raise ValueError(f'Invalid GSE accession: {gse!r}')
    return geo_metadata(gse, series_only=True, timeout=60, before_request=before_request)


def series_values(record, field):
    return [value.strip() for value in re.findall(
        rf'^!Series_{field}[ \t]*=[ \t]*(.*)$', record, re.I | re.M
    ) if value.strip()]


def request_entrez(endpoint, params, read, *, before_request=None, post=False):
    url = f'{ENTREZ_URL}/{endpoint}.fcgi'
    query = urlencode(params)
    request = Request(url, data=query.encode('ascii')) if post else f'{url}?{query}'
    for attempt in range(3):
        try:
            if before_request:
                before_request()
            with urlopen(request, timeout=30) as response:
                return read(response)
        except (URLError, TimeoutError, HTTPException) as exc:
            if attempt == 2 or (isinstance(exc, HTTPError) and exc.code not in (429, 500, 502, 503, 504)):
                raise
            time.sleep(2 ** attempt)


def entrez_json(endpoint, *, before_request=None, post=False, **params):
    result = request_entrez(endpoint, {'db': 'gds', 'retmode': 'json', **params}, json.load,
                            before_request=before_request, post=post)
    if result.get('error') or result.get('ERROR'):
        raise ValueError(f'NCBI {endpoint} returned {result.get("error") or result["ERROR"]}')
    return result


def search_accessions(query):
    """Page through a single GEO search, resolving each hit to a GSE accession."""
    search = entrez_json('esearch', term=query, retmax=0, usehistory='y')['esearchresult']
    if search.get('errorlist'):
        raise ValueError(f'GEO query contains unrecognized terms: {search["errorlist"]}')
    total = int(search['count'])
    print(f'GEO search matched {total} series before CSV exclusions.', flush=True)
    for start in range(0, total, 200):
        time.sleep(0.4)
        result = entrez_json(
            'esummary', query_key=search['querykey'], WebEnv=search['webenv'],
            retstart=start, retmax=200,
        )['result']
        uids = result['uids']
        if len(uids) != min(200, total - start):
            raise ValueError(f'GEO returned an incomplete search page at offset {start}')
        for uid in uids:
            accession = result[uid].get('accession', '').upper()
            if not re.fullmatch(r'GSE\d+', accession):
                raise ValueError(f'GEO search did not return a series accession for UID {uid}')
            yield accession


def study_row(accession, record):
    sample_ids = set(series_values(record, 'sample_id'))
    return {
        'gse': accession,
        'title': next(iter(series_values(record, 'title')), ''),
        'geo_release_status': next(iter(series_values(record, 'status')), ''),
        'sample_count': len(sample_ids) if sample_ids else '',
        'geo_experiment_type': '; '.join(series_values(record, 'type')),
        'geo_overall_design': '\n'.join(series_values(record, 'overall_design')),
        'geo_species': '; '.join(dict.fromkeys(series_values(record, 'sample_organism'))),
    }


def is_non_tumor_specimen(value):
    text = normalize_seq_text(value)
    return bool(NON_TUMOR_SPECIMEN.fullmatch(text) or NON_TUMOR_TISSUE.search(text))


def other_cancer_label(sample):
    """Find explicit evidence of a non-CRC cancer in a sample's own metadata."""
    labels = field_values(sample, ("title", *EXPORT_FIELDS["source_name"])).splitlines()
    if any(is_non_tumor_specimen(label) for label in labels):
        return ""
    primary_label = ""
    for value in field_values(sample, EXPORT_FIELDS["characteristics"]).splitlines():
        for characteristic in re.split(r"[,;](?=\s*[\w /_-]+:)", value):
            key, _, label = characteristic.partition(":")
            name = normalize_seq_text(key)
            if name in SPECIMEN_STATUS_FIELDS and is_non_tumor_specimen(label):
                return ""
            normalized_label = normalize_seq_text(label)
            if ((name in PRIMARY_CANCER_FIELDS and NON_CRC_CANCER_TYPE.fullmatch(normalized_label))
                    or (name in HISTOLOGY_FIELDS and APPENDICEAL_TUMOR_HISTOLOGY.fullmatch(normalized_label))):
                primary_label = primary_label or label.strip()
            if name in SAMPLE_DIAGNOSIS_FIELDS:
                labels.append(label)

    if primary_label:
        return primary_label
    for label in labels:
        text = normalize_seq_text(label)
        for match in NON_CRC_CANCER.finditer(text):
            if not (CANCER_HISTORY_OR_NEGATION.search(text[:match.start()])
                    or CRC_ORIGIN.match(text, match.end())):
                return match[0]
    return ""


def study_search_phrases(config):
    if config is None:
        return None, None
    terms = [normalize_seq_text(term) or term.casefold() for term in config['search_terms']]

    def compile_phrases(values):
        phrases = '|'.join(map(re.escape, values))
        return re.compile(rf'(?<!\w)(?<!non )(?:{phrases})(?!\w)')

    title_phrase = compile_phrases(terms)
    crc_terms = {'colorectal cancer', 'colorectal carcinoma', 'colorectal adenocarcinoma'}
    fallback_phrase = compile_phrases([*terms, 'crc']) if crc_terms.intersection(terms) else title_phrase
    return title_phrase, fallback_phrase


def screen_study(row, config, phrases, load_samples):
    """Return status, reason, evidence GSM, and detail for a catalog candidate."""
    if config is not None:
        species = {value.strip().casefold() for value in row['geo_species'].split(';')}
        types = {value.strip().casefold() for value in row['geo_experiment_type'].split(';')}
        if species != {config['species'].casefold()}:
            detail = f"Expected {config['species']} only. Saved species: {row['geo_species'] or 'unreported'}."
            return 'excluded', 'species_mismatch', '', detail
        if config['assay'].casefold() not in types:
            detail = f"Expected {config['assay']}. Saved experiment type: {row['geo_experiment_type'] or 'unreported'}."
            return 'excluded', 'assay_mismatch', '', detail
    title_phrase, fallback_phrase = phrases
    if title_phrase is not None and title_phrase.search(normalize_seq_text(row['title'])):
        return 'eligible', 'series_title_match', '', ''
    relevant = fallback_phrase is None or bool(fallback_phrase.search(normalize_seq_text(row['geo_overall_design'])))
    try:
        samples = load_samples()
    except (OSError, HTTPException, ValueError) as exc:
        return 'unverified', 'sample_metadata_unavailable', '', f'Could not verify sample metadata: {exc}'
    for gsm, sample in samples.items():
        if label := other_cancer_label(sample):
            return 'excluded', 'non_colorectal_cancer', gsm, f'Excluded because {gsm} is annotated as {label}.'
        if fallback_phrase is not None and not relevant:
            relevant = any(fallback_phrase.search(normalize_seq_text(value))
                           for value in field_values(sample, SAMPLE_SEARCH_FIELDS).splitlines())
    if not relevant:
        return 'excluded', 'no_search_phrase', '', 'No search phrase found in the Series title, design, or samples.'
    return 'eligible', 'sample_screen_passed', '', ''


def enrich_overall_design(input_path, output_path):
    fields, rows = read_catalog_rows(input_path)
    extra = ['geo_overall_design', 'geo_design_status']
    if any(name in fields for name in extra):
        raise ValueError('Input already contains GEO overall design columns')

    success = missing = failures = 0
    with output_path.open('x', encoding='utf-8-sig', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields + extra)
        writer.writeheader()
        handle.flush()
        for index, row in enumerate(rows, 1):
            print(f"{index}/{len(rows)}: {row['gse']}", file=sys.stderr, flush=True)
            row['geo_overall_design'] = ''
            try:
                record = fetch_geo_series(row['gse'].strip())
                row['geo_overall_design'] = '\n'.join(series_values(record, 'overall_design'))
                if row['geo_overall_design']:
                    row['geo_design_status'] = 'ok'
                    success += 1
                else:
                    row['geo_design_status'] = 'not reported'
                    missing += 1
            except (ValueError, HTTPError, URLError, TimeoutError) as exc:
                row['geo_design_status'] = f'error: {exc}'
                failures += 1
                print(f"  {row['geo_design_status']}", file=sys.stderr, flush=True)
            writer.writerow(row)
            handle.flush()
            time.sleep(0.4)
    print(f'Saved {len(rows)} records to {output_path}: {success} found, {missing} not reported, {failures} errors')
    return int(failures > 0)


def enrich_experiment_types(input_path, output_path):
    fields, rows = read_catalog_rows(input_path)
    if not {'genome_build', 'status'}.issubset(fields):
        raise ValueError('Input must include gse, genome_build and status columns')
    extra = ['geo_experiment_type', 'geo_lookup_status']
    if any(name in fields for name in extra):
        raise ValueError('Input already contains GEO lookup columns')

    with output_path.open('x', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields + extra)
        writer.writeheader()
        for index, row in enumerate(rows, 1):
            row['geo_experiment_type'] = ''
            if row['status'] == 'error':
                row['geo_lookup_status'] = 'PEPHub fetch failed; not checked'
            else:
                try:
                    build = json.loads(row['genome_build'])
                    missing = not build.get('values') or build.get('missing_samples', 0) > 0
                    if not missing:
                        row['geo_lookup_status'] = 'not needed: genome build reported'
                    else:
                        print(f"{index}/{len(rows)}: {row['gse']}", file=sys.stderr, flush=True)
                        record = fetch_geo_series(row['gse'])
                        types = series_values(record, 'type')
                        row['geo_experiment_type'] = '; '.join(types)
                        row['geo_lookup_status'] = 'ok' if types else 'no GEO series type found'
                        time.sleep(0.4)
                except (ValueError, TypeError, AttributeError, HTTPError, URLError, TimeoutError) as exc:
                    row['geo_lookup_status'] = f'error: {exc}'
                    time.sleep(0.4)
            writer.writerow(row)
            handle.flush()
    print(f'Saved {len(rows)} records to {output_path}')
    return 0


def retrieve_studies(accessions, excluded, limit, *, config=None):
    """Fill the requested quota after exclusions, lookup failures, and eligibility checks."""
    def new_accessions():
        seen = set(excluded)
        for accession in accessions:
            if accession not in seen:
                seen.add(accession)
                yield accession

    pace_requests = sample_request_pacer()
    phrases = study_search_phrases(config)

    def fetch(accession):
        try:
            series = fetch_geo_series(accession, before_request=pace_requests)
            row = study_row(accession, series)
        except (OSError, HTTPException, ValueError) as exc:
            print(f'{accession}: could not retrieve the Series record: {exc}', file=sys.stderr, flush=True)
            return None
        status, reason, _, detail = screen_study(
            row, config, phrases, lambda: fetch_study(accession, pace_requests, series=series)[0],
        )
        if detail and reason not in {'species_mismatch', 'assay_mismatch'}:
            print(f'{accession}: {detail}', file=sys.stderr, flush=True)
        return row if status == 'eligible' else None

    rows, attempted = [], 0
    candidates = new_accessions()
    with ThreadPoolExecutor(max_workers=3) as pool:
        while limit is None or len(rows) < limit:
            size = 25 if limit is None else min(25, limit - len(rows))
            batch = list(islice(candidates, size))
            if not batch:
                break
            rows.extend(row for row in pool.map(fetch, batch) if row is not None)
            attempted += len(batch)
            print(f'{len(rows)} eligible studies retrieved from {attempted} new lookups.', flush=True)
    return rows


def save_results(path, rows, merge):
    fields = FIELDS
    if merge:
        existing_fields, existing = read_catalog_rows(path)
        fields = list(dict.fromkeys(existing_fields + FIELDS))
        by_accession = {row['gse'].strip().upper(): row for row in existing}
        if len(by_accession) != len(existing):
            raise ValueError(f'{path} contains duplicate accessions')
        for row in rows:
            saved = by_accession.setdefault(row['gse'], row)
            if not (saved.get('geo_species') or '').strip():
                saved['geo_species'] = row['geo_species']
        rows = list(by_accession.values())

    with NamedTemporaryFile('w', encoding='utf-8-sig', newline='', dir=path.parent,
                            prefix=f'{path.stem}_staged_', suffix='.csv', delete=False) as handle:
        staged = Path(handle.name)
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    try:
        staged.replace(path)
    except PermissionError:
        print(f'Could not replace {path}. Complete results saved to {staged.resolve()}', file=sys.stderr)
        return False
    print(f'Saved {len(rows)} rows to {path.resolve()}')
    return True


AUDIT_FIELDS = ('gse', 'title', 'status', 'reason', 'gsm', 'detail')


def audit_catalog(catalog, sample_csv, config, output=None):
    """Replay post-discovery screening on saved Series and report exclusions and lookup gaps."""
    if output is not None and output.exists():
        raise FileExistsError(f'Audit output already exists: {output}. Choose a new report path.')
    fields, rows = read_catalog_rows(catalog)
    required = {'gse', 'title', 'sample_count', 'geo_species', 'geo_experiment_type', 'geo_overall_design'}
    if missing := required - set(fields):
        raise ValueError(f'{catalog} is missing audit columns: {", ".join(sorted(missing))}.')
    accessions = {row['gse'] for row in rows}
    if len(accessions) != len(rows) or any(not GSE.fullmatch(gse or '') for gse in accessions):
        raise ValueError(f'{catalog} must contain unique GSE accessions.')

    columns, saved_samples = read_sample_export(sample_csv)
    sample_columns = {
        name: keys[0] for name, keys in EXPORT_FIELDS.items() if keys[0] in SAMPLE_SEARCH_FIELDS
    }
    if missing := sample_columns.keys() - set(columns):
        raise ValueError(f'{sample_csv} is missing audit columns: {", ".join(sorted(missing))}.')
    by_study = defaultdict(dict)
    for gsm, sample in saved_samples.items():
        memberships = json.loads(sample['gse_ids'])
        if not isinstance(memberships, list) or any(not isinstance(gse, str) or not GSE.fullmatch(gse)
                                                    for gse in memberships):
            raise ValueError(f'{sample_csv} has invalid study memberships for {gsm}.')
        record = {key: sample[name].splitlines() for name, key in sample_columns.items()}
        for gse in accessions.intersection(memberships):
            by_study[gse][gsm] = record

    pace = sample_request_pacer()
    phrases = study_search_phrases(config)

    def audit_row(row):
        def samples_for_study():
            saved = by_study.get(row['gse'], {})
            expected = row['sample_count'].strip()
            if expected.isdecimal() and int(expected) == len(saved) and all(s.get('title') for s in saved.values()):
                return saved
            return fetch_study(row['gse'], pace)[0]

        status, reason, gsm, detail = screen_study(row, config, phrases, samples_for_study)
        return dict(zip(AUDIT_FIELDS, (row['gse'], row['title'], status, reason, gsm, detail)))

    findings = []
    counts = Counter()
    with ThreadPoolExecutor(max_workers=4) as pool:
        for index, result in enumerate(pool.map(audit_row, rows), 1):
            counts[result['status']] += 1
            if result['status'] != 'eligible':
                findings.append(result)
            if index % 250 == 0:
                print(f'Audited {index:,} of {len(rows):,} studies.', file=sys.stderr, flush=True)

    def write_findings(stream):
        writer = csv.DictWriter(stream, fieldnames=AUDIT_FIELDS)
        writer.writeheader()
        writer.writerows(findings)

    if output is None:
        write_findings(sys.stdout)
    else:
        with output.open('x', encoding='utf-8-sig', newline='') as stream:
            write_findings(stream)
        print(f'Audit report saved to {output.resolve()}', file=sys.stderr)
    print(f'Audited {len(rows):,} studies. {counts["eligible"]:,} eligible, {counts["excluded"]:,} excluded, '
          f'{counts["unverified"]:,} unverified.', file=sys.stderr)
    return 0


def run_search(args, parser):
    if args.audit:
        if args.overall_design or args.experiment_types or args.accession_file:
            parser.error('--audit uses --input for a study catalog and --config for the search rules')
        if args.merge or args.exclude_csv or args.limit is not None:
            parser.error('--audit screens the full input catalog and cannot be combined with --merge, --exclude-csv, or --limit')
        try:
            config = load_search_config(args.config or DEFAULT_SEARCH_CONFIG)
            return audit_catalog(args.input or STUDY_CATALOG, args.sample_metadata or SAMPLE_METADATA, config, args.output)
        except (OSError, ValueError, csv.Error) as exc:
            print(f'GEO audit failed: {exc}', file=sys.stderr)
            return 1
    if args.sample_metadata:
        parser.error('--sample-metadata is only supported with --audit')

    if args.overall_design or args.experiment_types:
        if args.merge or args.exclude_csv or args.limit is not None:
            parser.error('--merge, --exclude-csv, and --limit apply to catalog retrieval only')
        enrich = enrich_overall_design if args.overall_design else enrich_experiment_types
        try:
            return enrich(args.input or DEFAULT_ENRICHMENT_INPUT, args.output or DEFAULT_ENRICHMENT_OUTPUT)
        except (OSError, ValueError, csv.Error) as exc:
            print(f'GEO enrichment failed: {exc}', file=sys.stderr)
            return 1

    if args.input:
        parser.error('--input requires --audit, --overall-design, or --experiment-types')
    limit = 10 if args.limit is None else args.limit
    output = args.output or DEFAULT_CATALOG
    if not 1 <= limit <= 10000:
        parser.error('--limit must be between 1 and 10000')
    if args.exclude_csv and args.exclude_csv.resolve() == output.resolve() and not args.merge:
        parser.error('Use a separate --output CSV or add --merge to update the existing collection')

    if args.accession_file:
        words = args.accession_file.read_text(encoding='utf-8-sig').upper().split()
        accessions = list(dict.fromkeys(word for word in words if word != 'GSE'))
        if any(not re.fullmatch(r'GSE\d+', accession) for accession in accessions):
            parser.error('The accession file must contain only GSE accessions and an optional gse header')
    try:
        excluded = set()
        if args.exclude_csv:
            _, existing = read_catalog_rows(args.exclude_csv)
            excluded.update(row['gse'].strip().upper() for row in existing)
        if args.merge:
            _, existing = read_catalog_rows(output)
            excluded.update(row['gse'].strip().upper() for row in existing
                            if not args.accession_file or (row.get('geo_species') or '').strip())
        if args.accession_file:
            accessions = [accession for accession in accessions if accession not in excluded]
            if not accessions:
                print('No new GSE accessions to retrieve.')
                return 0
            target = len(accessions)
            rows = retrieve_studies(accessions, excluded, limit=None)
        else:
            config = load_search_config(args.config or DEFAULT_SEARCH_CONFIG)
            query = build_search_query(config)
            print(f'Query: {query}\nExcluding {len(excluded)} saved accessions.', flush=True)
            target = limit
            rows = retrieve_studies(search_accessions(query), excluded, limit=target, config=config)

        print(f'Retrieved {len(rows)} of {target} requested GEO series records.')
        if rows and not save_results(output, rows, args.merge):
            return 1
        return int(len(rows) != target)
    except (OSError, ValueError, KeyError) as exc:
        print(f'GEO retrieval failed: {exc}', file=sys.stderr)
        return 1


# Batch file downloads

GIB = 1024 ** 3
GB = 10 ** 9
READ_BLOCK_BYTES = 1024 ** 2
RANGE_BYTES = 64 * READ_BLOCK_BYTES
RAW_STATUSES = {'raw_counts_reported', 'raw_and_normalized_indicated'}
MANIFEST_FIELDS = ('gse', 'kind', 'filename', 'status', 'bytes', 'path', 'url', 'detail')


class StorageLimit(Exception):
    """A transfer would exceed the available disk space."""


class FileSizeLimit(Exception):
    """A file exceeds the requested size limit."""


def selected_studies(args):
    if args.csv:
        with args.csv.open(encoding='utf-8-sig', newline='') as source:
            reader = csv.DictReader(source)
            needed = {'gse', 'count_status'} if args.reported_raw_counts else {'gse'}
            if not needed.issubset(reader.fieldnames or []):
                raise ValueError(f'{args.csv} is missing required columns: {", ".join(sorted(needed))}')
            accessions = [row['gse'] for row in reader
                          if not args.reported_raw_counts or row['count_status'] in RAW_STATUSES]
    else:
        accessions = args.accessions
    accessions = list(dict.fromkeys(value.strip().upper() for value in accessions))
    skipped = {value.strip().upper() for value in args.skip}
    if any(not GSE.fullmatch(study) for study in set(accessions) | skipped):
        raise ValueError('Provide one or more valid GSE accessions.')
    studies = [study for study in accessions if study not in skipped]
    if not studies:
        raise ValueError('No studies selected after applying exclusions.')
    return studies


def sample_files(gse, metadata, pace):
    expected = set(re.findall(r'^!Series_sample_id[ \t]*=[ \t]*(GSM\d+)', metadata, re.M))
    if not expected:
        return []
    text = request_geo_text(gse, 'gsm', 35, pace)
    returned = set(re.findall(r'^\^SAMPLE[ \t]*=[ \t]*(GSM\d+)', text, re.M))
    if not expected.issubset(returned):
        raise ValueError(f'GEO returned {len(expected & returned)} of {len(expected)} expected samples')
    entries, _ = extract_files(text, gse)
    return [entry for entry in entries if entry['level'] == 'sample' and entry['accession'] in expected]


def archive(entry, gse):
    return entry['level'] == 'series' and entry['filename'].casefold() == f'{gse}_RAW.tar'.casefold()


def discover(gse, pace):
    metadata, supplements, matrices, issues = '', [], [], []
    try:
        metadata = geo_metadata(gse, series_only=True, timeout=35, before_request=pace)
        supplements, _ = extract_files(metadata, gse)
        if not any(archive(entry, gse) and not entry['issue'] for entry in supplements):
            supplements += sample_files(gse, metadata, pace)
    except (OSError, ValueError, HTTPException) as exc:
        issues.append(('supplementary', str(exc)))
    try:
        pace()
        matrices = series_matrices(gse, refresh=True)
    except (OSError, ValueError, HTTPException) as exc:
        issues.append(('series matrix', str(exc)))
    if not matrices:
        # GEO can serve a matrix URL even when the directory listing is empty.
        platforms = dict.fromkeys(re.findall(r'^!Series_platform_id[ \t]*=[ \t]*(GPL\d+)', metadata, re.M))
        names = [f'{gse}_series_matrix.txt.gz']
        if len(platforms) > 1:
            names.extend(f'{gse}-{platform}_series_matrix.txt.gz' for platform in platforms)
        prefix = gse[:-3] + 'nnn' if len(gse) > 6 else 'GSEnnn'
        base = f'https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{gse}/matrix/'
        matrices = [{'level': 'series matrix', 'accession': gse, 'filename': name,
                     'url': base + name, 'issue': '', 'probe': True} for name in names]
    return metadata, supplements, matrices, issues


def destination(folder, entry):
    name = entry['filename']
    is_reserved = getattr(os.path, 'isreserved', lambda value: Path(value).is_reserved())
    if (not name or name in ('.', '..') or name.endswith(('.', ' '))
            or any(char in '<>:"/\\|?*' or ord(char) < 32 for char in name)
            or is_reserved(name)):
        raise ValueError(f'Unsafe GEO filename: {name!r}')
    if entry['level'] == 'series matrix':
        return folder / 'series_matrix' / name
    if entry['level'] == 'sample':
        return folder / 'supplementary' / entry['accession'] / name
    return folder / 'supplementary' / name


def ranged_blocks(url, expected, headers, validator, pace, filename):
    for start in range(0, expected, RANGE_BYTES):
        end = min(start + RANGE_BYTES, expected) - 1
        range_headers = {**headers, 'Range': f'bytes={start}-{end}'}
        if validator:
            range_headers['If-Range'] = validator
        pace()
        with urlopen(Request(url, headers=range_headers), timeout=45) as response:
            secure_url(response.geturl())
            if response.status != 206 or response.headers.get('Content-Range') != f'bytes {start}-{end}/{expected}':
                raise HTTPException(f'GEO returned an invalid byte range for {filename}')
            remaining = end - start + 1
            while remaining:
                block = response.read(min(READ_BLOCK_BYTES, remaining))
                if not block:
                    raise HTTPException(f'GEO ended a byte range early for {filename}')
                remaining -= len(block)
                yield block
            if response.read(1):
                raise HTTPException(f'GEO returned too many bytes for {filename}')
        print(f'{filename} {end + 1:,}/{expected:,} bytes downloaded', flush=True)


def download_bulk_file(entry, target, pace, reserve, max_bytes=None):
    if entry['issue']:
        raise ValueError(entry['issue'])
    url = secure_url(entry['url'])
    target.parent.mkdir(parents=True, exist_ok=True)
    if target.is_file():
        return 'already_present', target.stat().st_size

    headers = {'User-Agent': USER_AGENT, 'Cache-Control': 'no-cache', 'Accept-Encoding': 'identity'}
    request = Request(url, headers=headers)
    for attempt in range(3):
        try:
            pace()
            with urlopen(request, timeout=45) as response:
                secure_url(response.geturl())
                size_header = response.headers.get('Content-Length', '')
                expected = int(size_header) if size_header.isdigit() else None
                if max_bytes is not None and expected is not None and expected > max_bytes:
                    raise FileSizeLimit(f'File size {expected} bytes exceeds the {max_bytes}-byte limit')
                free = shutil.disk_usage(target.parent).free
                if free - (expected or 0) < reserve:
                    raise StorageLimit(f'File size {expected or "unknown"} bytes would exceed the disk budget')
                if response.headers.get_content_type() == 'text/html' and target.suffix.lower() not in ('.htm', '.html'):
                    raise ValueError('GEO returned an HTML page instead of the file')
                accepts_ranges = response.headers.get('Accept-Ranges', '').strip().lower() == 'bytes'
                if expected is not None and expected > RANGE_BYTES and accepts_ranges:
                    etag = response.headers.get('ETag', '')
                    validator = etag if etag and not etag.startswith('W/') else response.headers.get('Last-Modified')
                    range_url = response.geturl()
                    response.close()
                    blocks = ranged_blocks(range_url, expected, headers, validator, pace, target.name)
                else:
                    blocks = iter(lambda: response.read(READ_BLOCK_BYTES), b'')
                with NamedTemporaryFile(dir=target.parent, suffix='.part', delete=False) as output:
                    partial = Path(output.name)
                    try:
                        written = 0
                        for block in blocks:
                            if max_bytes is not None and written + len(block) > max_bytes:
                                raise FileSizeLimit(f'Transfer stopped at the {max_bytes}-byte limit')
                            if shutil.disk_usage(target.parent).free - len(block) < reserve:
                                raise StorageLimit('Transfer stopped to preserve free disk space')
                            output.write(block)
                            written += len(block)
                        if not written or (expected is not None and written != expected):
                            raise IOError(f'Incomplete file: expected {expected} bytes, received {written}')
                        output.close()
                        try:
                            if os.name == 'nt':
                                partial.rename(target)
                            else:
                                os.link(partial, target)
                        except FileExistsError:
                            return 'already_present', target.stat().st_size
                    finally:
                        output.close()
                        partial.unlink(missing_ok=True)
                return 'downloaded', written
        except (URLError, TimeoutError, HTTPException) as exc:
            if attempt == 2 or (isinstance(exc, HTTPError) and exc.code not in (429, 500, 502, 503, 504)):
                raise
            time.sleep(2 ** attempt)


def download_studies(studies, output, reserve, max_bytes=None):
    output.mkdir(parents=True, exist_ok=True)
    lock = Lock()
    next_request = 0.0

    def pace():
        nonlocal next_request
        with lock:
            time.sleep(max(0, next_request - time.monotonic()))
            next_request = time.monotonic() + 0.35

    totals = Counter()
    downloads = []
    with (output / 'download_manifest.csv').open('w', encoding='utf-8-sig', newline='') as log:
        writer = csv.DictWriter(log, fieldnames=MANIFEST_FIELDS)
        writer.writeheader()

        def report(gse, kind, status, *, name='', size='', target='', url='', detail=''):
            totals[status] += 1
            writer.writerow(dict(zip(MANIFEST_FIELDS, (gse, kind, name, status, size, target, url, detail))))
            log.flush()

        def transfer(gse, entry):
            name, url, kind = entry['filename'], entry['url'], entry['level']
            target = ''
            try:
                path = destination(output / gse, entry)
                target = str(path.relative_to(output))
                status, size = download_bulk_file(entry, path, pace, reserve, max_bytes)
                report(gse, kind, status, name=name, size=size, target=target, url=url)
            except (OSError, ValueError, HTTPException, StorageLimit, FileSizeLimit) as exc:
                status = 'deferred_disk_space' if isinstance(exc, StorageLimit) else 'failed'
                if isinstance(exc, FileSizeLimit):
                    status = 'skipped_size_limit'
                elif entry.get('probe') and isinstance(exc, HTTPError) and exc.code == 404:
                    status = 'matrix_not_found'
                report(gse, kind, status, name=name, target=target, url=url, detail=str(exc))
            return status

        print(f'Downloading GEO files for {len(studies)} studies into {output.resolve()}', flush=True)
        # Collect series matrices first so a large supplement cannot consume their space.
        with ThreadPoolExecutor(max_workers=3) as pool:
            tasks = {pool.submit(discover, gse, pace): gse for gse in studies}
            for i, task in enumerate(as_completed(tasks), 1):
                gse = tasks[task]
                (output / gse).mkdir(exist_ok=True)
                metadata, supplements, matrices, issues = task.result()
                for kind, issue in issues:
                    report(gse, kind, 'listing_issue', detail=issue)
                for matrix in matrices:
                    transfer(gse, matrix)
                downloads.append((gse, metadata, supplements))
                print(f'{i}/{len(studies)} study listings checked ({gse})', flush=True)

        for i, (gse, metadata, supplements) in enumerate(downloads, 1):
            try_sample_files = False
            seen = set()
            for entry in supplements:
                if entry['url'] not in seen:
                    seen.add(entry['url'])
                    status = transfer(gse, entry)
                    try_sample_files |= archive(entry, gse) and status in ('failed', 'deferred_disk_space')
            if try_sample_files and metadata:
                # Recover an unavailable archive without bypassing an explicit size cap.
                try:
                    for entry in sample_files(gse, metadata, pace):
                        if entry['url'] not in seen:
                            seen.add(entry['url'])
                            transfer(gse, entry)
                except (OSError, ValueError, HTTPException) as exc:
                    report(gse, 'sample', 'listing_issue', detail=str(exc))
            print(f'{i}/{len(studies)} supplementary sets checked ({gse})', flush=True)

    for status, count in sorted(totals.items()):
        print(f'{status}: {count}')
    return int(any(totals[status] for status in ('failed', 'listing_issue', 'deferred_disk_space')))


def run_download(args, parser):
    if bool(args.accessions) == bool(args.csv) or (args.reported_raw_counts and not args.csv):
        parser.error('Provide GSE accessions or --csv; --reported-raw-counts requires --csv.')
    if args.reserve_gib < 1:
        parser.error('--reserve-gib must be at least 1.')
    if args.max_file_gb is not None and args.max_file_gb < 1:
        parser.error('--max-file-gb must be at least 1.')
    try:
        max_bytes = None if args.max_file_gb is None else args.max_file_gb * GB
        return download_studies(selected_studies(args), args.output, args.reserve_gib * GIB, max_bytes)
    except (OSError, ValueError) as exc:
        parser.exit(1, f'{exc}\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)
    files_parser = commands.add_parser(
        "files", help="List, screen, or download GEO supplementary and series matrix files."
    )
    files_parser.add_argument('accession', nargs='?', help='GEO series accession, for example GSE349165')
    group = files_parser.add_mutually_exclusive_group()
    group.add_argument('--download-counts', action='store_true', help='Download only filename-matched count candidates')
    group.add_argument('--download-all', action='store_true', help='Download all supported supplementary and series matrix files (can be large)')
    group.add_argument('--classify-counts', action='store_true', help='Screen one GSE using processing notes and filenames')
    group.add_argument('--classify-csv', type=Path, metavar='CSV', help='Screen GSE accessions in a CSV and add count columns')
    files_parser.add_argument('--refresh-evidence', action='store_true', help='With --classify-csv, also re-screen rows with GSM-based or missing count evidence')
    files_parser.add_argument('--refresh-all', action='store_true', help='With --classify-csv, re-screen every study regardless of saved status')
    files_parser.add_argument('--sample-cache', type=Path, help='With --classify-csv, optionally reuse complete matching sample processing notes from a CSV')
    files_parser.add_argument('--screen-limit', type=int, help='With --classify-csv, process at most this many pending studies in one run')
    files_parser.add_argument('--series-first', action='store_true', help='With --sample-cache, use current series filenames and matching cached sample notes; fetch live GSM links if no series supplements are listed')
    files_parser.add_argument('--skip-failed', action='store_true', help='With --classify-csv, leave failed lookups for a separate retry pass')
    files_parser.add_argument('--series-only', action='store_true', help='Skip sample-level supplementary files')
    files_parser.add_argument('--output', type=Path, help='Download directory or output CSV for --classify-csv')

    samples_parser = commands.add_parser("samples", help="Export GSM sample metadata to CSV.")
    samples_parser.add_argument("gse", nargs="*", metavar="GSE", help="One or more study accessions.")
    samples_parser.add_argument("--catalog", type=Path,
                                help="CSV with a gse column. With --seq-type-only, supplies study designs.")
    samples_parser.add_argument("--output", type=Path,
                        help="Sample CSV path. Defaults to geo_sample_metadata_by_gse.csv for exports and geo_sample_metadata.csv for backfills.")
    samples_parser.add_argument("--merge", action="store_true",
                                help="Merge by GSM into the existing output CSV, preserving its fields.")
    backfills = samples_parser.add_mutually_exclusive_group()
    backfills.add_argument("--biosample-only", action="store_true",
                           help="Backfill SAMN accessions and material in an existing sample CSV.")
    backfills.add_argument("--seq-type-only", action="store_true",
                           help="Backfill seq_type from saved metadata and GEO extraction protocols.")
    samples_parser.add_argument("--limit", type=int, help="Maximum number of uncached studies to fetch this run.")
    samples_parser.add_argument("--dry-run", action="store_true", help="Validate and count studies without fetching or writing.")
    samples_parser.set_defaults(handler=run_samples, command_parser=samples_parser)
    files_parser.set_defaults(handler=run_files, command_parser=files_parser)

    search_parser = commands.add_parser("search", help="Find GEO studies or audit or enrich a catalog.")
    modes = search_parser.add_mutually_exclusive_group()
    modes.add_argument('--config', type=Path, help=f'YAML discovery settings (default: {DEFAULT_SEARCH_CONFIG.name} beside the script)')
    modes.add_argument('--accession-file', type=Path, help='Fetch these whitespace-separated GSE accessions instead of searching')
    modes.add_argument('--overall-design', action='store_true', help='Add GEO overall design to an existing CSV')
    modes.add_argument('--experiment-types', action='store_true',
                       help='Add GEO experiment types for PEPHub rows with missing genome builds')
    search_parser.add_argument('--audit', action='store_true', help='Report which studies in a saved catalog would be excluded.')
    search_parser.add_argument('--input', type=Path, help='Study CSV to audit or enrich.')
    search_parser.add_argument('--sample-metadata', type=Path,
                               help='Saved GSM CSV for an audit (default: geo_sample_metadata.csv).')
    search_parser.add_argument('--limit', type=int, help='Target number of eligible new studies when searching (default: 10)')
    search_parser.add_argument('--output', type=Path,
                        help=f'CSV path (default: {DEFAULT_CATALOG}, {DEFAULT_ENRICHMENT_OUTPUT} for enrichment, or stdout for audit)')
    search_parser.add_argument('--exclude-csv', type=Path, help='Skip every GSE already listed in this CSV')
    search_parser.add_argument('--merge', action='store_true', help='Add new accessions to the existing output CSV')
    search_parser.set_defaults(handler=run_search, command_parser=search_parser)

    download_parser = commands.add_parser(
        "download", help="Download files for multiple GEO studies and write a manifest."
    )
    download_parser.add_argument('accessions', nargs='*', metavar='GSE', help='GEO series to download')
    download_parser.add_argument('--csv', type=Path, help='CSV with a gse column')
    download_parser.add_argument('--reported-raw-counts', action='store_true',
                        help='Select only CSV rows where GEO reports raw counts')
    download_parser.add_argument('--skip', action='append', default=[], metavar='GSE',
                        help='Skip a GEO series (repeat to skip multiple studies)')
    download_parser.add_argument('--output', type=Path, default=Path('geo_downloads'), help='Download directory')
    download_parser.add_argument('--reserve-gib', type=int, default=5, help='Keep this much disk space free (default: 5 GiB)')
    download_parser.add_argument('--max-file-gb', type=int, help='Skip files larger than this many GB (1 GB = 1 billion bytes)')
    download_parser.set_defaults(handler=run_download, command_parser=download_parser)

    args = parser.parse_args()
    return args.handler(args, args.command_parser)


if __name__ == "__main__":
    sys.exit(main())
