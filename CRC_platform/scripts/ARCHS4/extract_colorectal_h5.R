# Extract ARCHS4 samples from GEO series that mention colorectal cancer,
# related tumor or metastasis terms, or a known colorectal cancer cell line.
# Search the title, then the GEO summary and overall design as needed.
# All available samples from matching series are included.
#
# Usage
#   Rscript extract_colorectal_h5.R [INPUT_H5 [OUTPUT_H5]]
#   Requires the rhdf5, yaml, and httr2 packages and access to NCBI E-utilities.
#
# Inputs and outputs
#   Reads input_data/ARCHS4/human_gene_v2.5.h5 by default.
#   Reuses search_terms from scripts/api_scripts/geo_search.yaml and extends
#   them for the ARCHS4 search.
#   Retrieves titles and summaries from NCBI GEO DataSets (gds) in batches.
#   Retrieves brief GEO Series SOFT records individually when title and
#   summary do not match. GEO metadata is kept in memory.
#   Writes colorectal_by_study_metadata.h5 alongside the input by default.
#   Keeps the original gene axis, selected sample metadata, and the corresponding
#   expression entries. Provide a distinct output path when rerunning.
#
# Functions
#   read_colorectal_search_terms loads and validates the shared search phrases.
#   colorectal_study_pattern builds the disease and cell-line search pattern.
#   colorectal_text_matches applies the pattern to a GEO metadata field.
#   geo_study_request creates a request with timeouts and retries.
#   fetch_geo_study_metadata retrieves titles and summaries in batches.
#   fetch_geo_series_fields retrieves the title, summary and overall design
#   from a brief SOFT record.
#   match_geo_studies evaluates the GEO metadata in priority order.
#   colorectal_sample_indices selects samples linked to matching studies.
#   copy_colorectal_h5 copies metadata and expression in batches and checks
#   the data against the source.
#   extract_colorectal_h5 validates the paths and publishes the verified subset.

colorectal_script_dir <- local({
  source_files <- Filter(Negate(is.null), lapply(sys.frames(), function(frame) frame$ofile))
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  script <- if (length(source_files)) tail(source_files, 1L)[[1L]] else sub("^--file=", "", file_arg[1L])
  dirname(normalizePath(script, mustWork = TRUE))
})

read_colorectal_search_terms <- function(
    config = file.path(dirname(colorectal_script_dir), "api_scripts", "geo_search.yaml")) {
  if (!requireNamespace("yaml", quietly = TRUE)) {
    stop('Install yaml with install.packages("yaml").')
  }
  terms <- yaml::read_yaml(config, eval.expr = FALSE)$search_terms
  if (!is.character(terms) || !length(terms) || anyNA(terms) || any(!nzchar(trimws(terms)))) {
    stop("search_terms must be a nonempty list of phrases in ", config)
  }
  trimws(gsub("[[:space:]]+", " ", terms))
}

colorectal_study_pattern <- function(terms = read_colorectal_search_terms()) {
  terms <- gsub("[\\p{Pd}_\\s]+", " ", terms, perl = TRUE)
  plurals <- sub("\\b(cancer|carcinoma|adenocarcinoma)$", "\\1s", terms, ignore.case = TRUE)
  phrases <- unique(c(
    terms, plurals, "colorectal liver metastasis", "colorectal liver metastases",
    "colorectal tumor", "colorectal tumors", "colorectal tumour", "colorectal tumours"
  ))
  # Escape a literal \E so it cannot end the quoted part of the pattern.
  quoted <- paste0("\\Q", gsub("\\E", "\\E\\\\E\\Q", phrases, fixed = TRUE), "\\E")

  # Names from the project's Broad DepMap 24Q4 and Sanger Cell Model Passports
  # colorectal cell-line snapshots, plus aliases from Sanger and Cellosaurus.
  cell_lines <- c(
    "C125PM", "C2BBe1", "CACO2", "CCK-81", "CCLF_NEURO_0001_T", "CL-11", "CL-14", "CL-34",
    "CL-40", "COLO 201", "COLO 205", "COLO-206F", "COLO-320", "COLO-320-HSR", "COLO-678",
    "CW-2", "DIFI", "DLD-1", "ECC4", "GP2d", "GP5d", "HCC2998", "HCC-56", "HCT 116",
    "HCT-15", "HCT-8", "HRT18", "Hs-255-T", "Hs-675-T", "Hs-698-T", "HT115", "HT-29",
    "HT-55", "JVE-015", "JVE-127", "JVE-187", "JVE-207", "JVE-253", "JVE-528", "KM12",
    "KP-363T", "LIM1215", "LoVo", "LS1034", "LS123", "LS-174T", "LS 180", "LS411N",
    "LS513", "MDST8", "NCI-H508", "NCI-H630", "NCI-H684", "NCI-H716", "NCI-H747",
    "NCI-H854", "NCOL-1", "OUMS-23", "RCM-1", "RKO", "RKO-E6", "SK-CO-1", "SNU-1033",
    "SNU-1040", "SNU-1197", "SNU-1235", "SNU-1406", "SNU-1411", "SNU-1460", "SNU-1544",
    "SNU-175", "SNU-254", "SNU-283", "SNU-407", "SNU-503", "SNU-61", "SNU-81", "SNU-977",
    "SNU-C1", "SNU-C2A", "SNU-C2B", "SNU-C4", "SNU-C5", "SW1116", "SW1417", "SW1463",
    "SW403", "SW48", "SW 480", "SW527", "SW 620", "SW 626", "SW837", "SW948", "T84",
    "TT1TKB", "VACO 432", "WIDR",
    "Caco-2 BBe 1", "Co 205", "COLO 320DM", "COLO 320DMF", "COLO 320F", "COLO-HSR", "H508",
    "HCT-GEO", "NCI-747", "SKCol1", "SW480E"
  )
  # Short names such as GEO also occur in titles without referring to cells.
  contextual_lines <- c("C10", "C75", "C80", "C84", "C99", "CaR-1", "GEO")
  line_pattern <- function(names) {
    parts <- gsub("(?<=[A-Z])(?=[0-9])|(?<=[0-9])(?=[A-Z])", " ", toupper(names), perl = TRUE)
    paste(gsub("[ _-]+", " *", parts), collapse = "|")
  }
  contextual <- paste0("(?:", line_pattern(contextual_lines), ")")
  alternatives <- c(quoted, line_pattern(cell_lines),
                    paste0(contextual, " +cells?"), paste0("cell lines? +", contextual))
  paste0("\\b(?:", paste(alternatives, collapse = "|"), ")\\b")
}

colorectal_text_matches <- function(text, pattern) {
  normalized <- gsub("[\\p{Pd}_\\s]+", " ", text, perl = TRUE)
  grepl(pattern, normalized, ignore.case = TRUE, perl = TRUE)
}

geo_study_request <- function(url) {
  if (!requireNamespace("httr2", quietly = TRUE)) {
    stop('Install httr2 with install.packages("httr2").')
  }
  httr2::request(url) |>
    httr2::req_timeout(60) |>
    httr2::req_retry(max_tries = 3, retry_on_failure = TRUE, is_transient = function(response) {
      httr2::resp_status(response) %in% c(429L, 500L, 502L, 503L, 504L)
    })
}

fetch_geo_study_metadata <- function(accessions) {
  # GEO series use 200000000 plus the accession number as the Entrez UID.
  # Verify the returned accession before using its metadata.
  uids <- as.character(200000000L + as.integer(substring(accessions, 4L)))
  metadata <- data.frame(gse = accessions, title = NA_character_, summary = NA_character_)
  request <- geo_study_request("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi") |>
    httr2::req_url_query(db = "gds", retmode = "json")

  batch_size <- 200L
  for (start in seq.int(1L, length(accessions), by = batch_size)) {
    end <- min(start + batch_size - 1L, length(accessions))
    rows <- seq.int(start, end)
    if (start > 1L) Sys.sleep(0.4)
    response <- request |>
      httr2::req_url_query(id = paste(uids[rows], collapse = ",")) |>
      httr2::req_perform() |>
      httr2::resp_body_json()
    records <- response$result
    if (!is.list(records) || !all(uids[rows] %in% names(records))) {
      stop("Incomplete NCBI ESummary response for GEO accessions ", accessions[start], " through ", accessions[end], ".")
    }

    for (row in rows) {
      record <- records[[uids[row]]]
      if (identical(record$error, "cannot get document summary")) next
      if (!identical(record$accession, accessions[row]) || !is.character(record$title) ||
          length(record$title) != 1L) {
        stop("Invalid NCBI ESummary record for ", accessions[row], ".")
      }
      metadata$title[row] <- record$title
      if (is.character(record$summary) && length(record$summary) == 1L) {
        metadata$summary[row] <- record$summary
      }
    }
    if (end %% 2000L == 0L || end == length(accessions)) {
      message("Retrieved titles and summaries for ", end, " of ", length(accessions), " GEO accessions.")
    }
  }
  metadata
}

fetch_geo_series_fields <- function(accession, request) {
  response <- request |>
    httr2::req_url_query(acc = accession) |>
    httr2::req_perform()
  if (httr2::resp_status(response) == 404L) return(NULL)
  text <- httr2::resp_body_string(response, encoding = "UTF-8")
  lines <- strsplit(text, "\\r?\\n", perl = TRUE)[[1L]]
  if (!any(trimws(lines) == paste("^SERIES =", accession))) {
    notices <- c(
      paste0('Could not find a public or private accession "', accession, '"'),
      paste0('Accession "', accession, '" is currently private'),
      paste0('Accession "', accession, '" was deleted by the GEO staff')
    )
    if (any(vapply(notices, grepl, logical(1), x = text, fixed = TRUE))) return(NULL)
    stop("Expected a brief GEO Series SOFT record for ", accession, ".")
  }
  fields <- c("title", "summary", "overall_design")
  setNames(vapply(fields, function(field) {
    prefix <- paste0("^!Series_", field, "[ \\t]*=[ \\t]*")
    paste(sub(prefix, "", grep(prefix, lines, value = TRUE)), collapse = " ")
  }, character(1)), fields)
}

match_geo_studies <- function(accessions, pattern) {
  metadata <- fetch_geo_study_metadata(accessions)
  matched <- colorectal_text_matches(metadata$title, pattern)
  title_count <- sum(matched)
  matched <- matched | colorectal_text_matches(metadata$summary, pattern)
  summary_count <- sum(matched) - title_count
  remaining <- which(!matched)
  message("Matched ", title_count, " GEO titles and ", summary_count,
          " additional GEO summaries. Checking ", length(remaining), " brief Series records.")

  request <- geo_study_request("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi") |>
    httr2::req_url_query(targ = "self", view = "brief", form = "text") |>
    httr2::req_error(is_error = function(response) {
      status <- httr2::resp_status(response)
      status >= 400L && status != 404L
    })
  unavailable <- logical(length(remaining))
  for (i in seq_along(remaining)) {
    if (i > 1L) Sys.sleep(0.4)
    row <- remaining[i]
    fields <- fetch_geo_series_fields(metadata$gse[row], request)
    unavailable[i] <- is.null(fields)
    matched[row] <- any(colorectal_text_matches(fields, pattern))
    if (i %% 500L == 0L || i == length(remaining)) {
      message("Checked ", i, " of ", length(remaining), " brief GEO Series records.")
    }
  }
  if (any(unavailable)) {
    warning("No public GEO Series record for ", sum(unavailable), " accessions (e.g. ",
            paste(head(metadata$gse[remaining[unavailable]], 5L), collapse = ", "), ").",
            call. = FALSE)
  }
  message("Matched ", sum(matched) - title_count - summary_count,
          " additional GEO series using their brief records.")
  metadata$gse[matched]
}

colorectal_sample_indices <- function(input, sample_count) {
  series <- as.character(rhdf5::h5read(input, "/meta/samples/series_id"))
  if (length(series) != sample_count) stop("Unexpected sample metadata length: series_id")
  memberships <- regmatches(series, gregexpr("\\bGSE[0-9]+\\b", series, perl = TRUE))
  listed <- unlist(memberships, use.names = FALSE)
  if (!length(listed)) stop("The input contains no GEO series accessions.")

  matched <- match_geo_studies(unique(listed), colorectal_study_pattern())
  message("Matched ", length(matched), " GEO series.")
  sample_rows <- rep.int(seq_len(sample_count), lengths(memberships))
  unique(sample_rows[listed %in% matched])
}

copy_colorectal_h5 <- function(input, partial, indices, sample_count, gene_count) {
  if (!rhdf5::h5createFile(partial)) stop("Could not create ", partial)
  output <- rhdf5::H5Fopen(partial, flags = "H5F_ACC_RDWR")
  on.exit(rhdf5::H5Fclose(output), add = TRUE)

  rhdf5::H5Ocopy(input, "/meta", output, "/meta")
  rhdf5::h5createGroup(output, "/data")
  source_samples <- rhdf5::H5Gopen(input, "/meta/samples")
  entries <- tryCatch(rhdf5::h5ls(source_samples, recursive = FALSE),
                      finally = rhdf5::H5Gclose(source_samples))
  if (any(entries$otype != "H5I_DATASET") || any(entries$dim != as.character(sample_count))) {
    stop("Unexpected sample metadata structure.")
  }
  for (name in entries$name) {
    path <- paste0("/meta/samples/", name)
    values <- rhdf5::h5read(input, path)[indices]
    dataset <- rhdf5::H5Dopen(output, path)
    resized <- tryCatch(rhdf5::H5Dset_extent(dataset, length(indices)),
                        finally = rhdf5::H5Dclose(dataset))
    if (!resized) stop("Could not resize ", path)
    rhdf5::h5write(values, output, path)
    if (!identical(unname(values), unname(rhdf5::h5read(output, path)))) {
      stop("Metadata verification failed: ", path)
    }
  }

  expression <- "/data/expression"
  local({
    original <- rhdf5::H5Dopen(input, expression)
    on.exit(rhdf5::H5Dclose(original), add = TRUE, after = FALSE)
    original_space <- rhdf5::H5Dget_space(original)
    on.exit(rhdf5::H5Sclose(original_space), add = TRUE, after = FALSE)
    dimensions <- rhdf5::H5Sget_simple_extent_dims(original_space)$size
    if (!identical(as.integer(dimensions), c(sample_count, gene_count))) {
      stop("Expression dimensions do not match sample and gene metadata.")
    }
    properties <- rhdf5::H5Dget_create_plist(original)
    on.exit(rhdf5::H5Pclose(properties), add = TRUE, after = FALSE)
    space <- rhdf5::H5Screate_simple(c(length(indices), gene_count), maxdims = c(-1, gene_count))
    on.exit(rhdf5::H5Sclose(space), add = TRUE, after = FALSE)
    created <- rhdf5::H5Dcreate(output, expression, rhdf5::H5Dget_type(original), space, dcpl = properties)
    if (identical(created, FALSE)) stop("Could not create the expression dataset.")
    rhdf5::H5Dclose(created)
  })

  # Copy all genes in blocks to keep only a slice of the matrix in memory.
  batch_size <- 250L
  output_rows <- seq_along(indices)
  for (start in seq.int(1L, gene_count, by = batch_size)) {
    genes <- seq.int(start, min(start + batch_size - 1L, gene_count))
    values <- rhdf5::h5read(input, expression, index = list(indices, genes))
    if (anyNA(values) || any(values < 0L)) stop("Invalid count values at gene index ", start)
    rhdf5::h5write(values, output, expression, index = list(output_rows, genes))
    check <- rhdf5::h5read(output, expression, index = list(output_rows, genes))
    if (!identical(unname(values), unname(check))) {
      stop("Expression verification failed at gene index ", start)
    }
    message("Copied and verified ", max(genes), " of ", gene_count, " genes.")
  }
}

extract_colorectal_h5 <- function(input_h5, output_h5) {
  if (!requireNamespace("rhdf5", quietly = TRUE)) {
    stop('Install rhdf5 with BiocManager::install("rhdf5").')
  }
  input_h5 <- normalizePath(input_h5, mustWork = TRUE)
  output_h5 <- file.path(normalizePath(dirname(output_h5), mustWork = TRUE), basename(output_h5))
  if (file.exists(output_h5)) stop("Output already exists: ", output_h5)
  input <- rhdf5::H5Fopen(input_h5, flags = "H5F_ACC_RDONLY")
  on.exit(rhdf5::H5Fclose(input), add = TRUE)

  sample_count <- length(rhdf5::h5read(input, "/meta/samples/geo_accession"))
  gene_count <- length(rhdf5::h5read(input, "/meta/genes/symbol"))
  if (!sample_count || !gene_count) stop("The input has no sample or gene metadata.")
  indices <- colorectal_sample_indices(input, sample_count)
  if (!length(indices)) stop("No samples were linked to matching GEO series metadata.")
  message("Selected ", length(indices), " of ", sample_count, " samples.")

  partial <- tempfile(pattern = paste0(basename(output_h5), ".partial-"), tmpdir = dirname(output_h5))
  on.exit(unlink(partial), add = TRUE)
  copy_colorectal_h5(input, partial, indices, sample_count, gene_count)
  if (file.exists(output_h5) || !file.rename(partial, output_h5)) {
    stop("Could not save the verified output: ", output_h5)
  }
  message("Saved ", output_h5)
  invisible(length(indices))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  usage <- "Usage: Rscript extract_colorectal_h5.R [INPUT_H5 [OUTPUT_H5]]"
  if (identical(args, "--help")) {
    cat(usage, "\n")
    quit(save = "no", status = 0L)
  }
  if (length(args) > 2L || any(startsWith(args, "--"))) stop(usage)
  archs4_dir <- file.path(dirname(dirname(colorectal_script_dir)), "input_data", "ARCHS4")
  input_h5 <- if (length(args)) args[[1L]] else file.path(archs4_dir, "human_gene_v2.5.h5")
  output_h5 <- if (length(args) == 2L) args[[2L]] else file.path(dirname(input_h5), "colorectal_by_study_metadata.h5")
  extract_colorectal_h5(input_h5, output_h5)
}
