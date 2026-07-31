#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, warn = 1, timeout = 3600)

script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (!length(script_arg)) stop("Run this file with Rscript")
root <- normalizePath(
  file.path(dirname(sub("^--file=", "", script_arg[[1]])), ".."),
  winslash = "/",
  mustWork = TRUE
)

required <- c("GEOquery", "Biobase")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  stop(
    "Missing R packages: ", paste(missing, collapse = ", "),
    ". Run renv::restore() before downloading inputs."
  )
}

raw_dir <- file.path(root, "data", "raw")
geo_dir <- file.path(raw_dir, "geo")
platform_dir <- file.path(raw_dir, "platforms")
supplement_dir <- file.path(raw_dir, "supplementary")
resource_dir <- file.path(raw_dir, "resources")
extracted_dir <- file.path(raw_dir, "extracted")
for (path in c(geo_dir, platform_dir, supplement_dir, resource_dir, extracted_dir)) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
}

download_one <- function(url, destination) {
  dir.create(dirname(destination), recursive = TRUE, showWarnings = FALSE)
  if (file.exists(destination) && file.info(destination)$size > 0) {
    message("Using existing file: ", destination)
    return(invisible(destination))
  }
  temporary <- paste0(destination, ".part")
  if (file.exists(temporary)) file.remove(temporary)
  message("Downloading: ", url)
  tryCatch(
    utils::download.file(
      url,
      temporary,
      mode = "wb",
      method = "libcurl",
      quiet = FALSE
    ),
    error = function(error) {
      if (file.exists(temporary)) file.remove(temporary)
      stop("Download unavailable: ", url, "\n", conditionMessage(error))
    }
  )
  if (!file.exists(temporary) || file.info(temporary)$size == 0) {
    stop("Download produced an empty file: ", url)
  }
  if (!file.rename(temporary, destination)) {
    stop("Unable to install downloaded file: ", destination)
  }
  invisible(destination)
}

public_files <- utils::read.csv(
  file.path(root, "data_manifest", "public_files.csv"),
  check.names = FALSE
)
for (index in seq_len(nrow(public_files))) {
  row <- public_files[index, , drop = FALSE]
  destination <- file.path(supplement_dir, row$accession, row$fname)
  download_one(row$url, destination)
  if (row$archive_type == "tar") {
    target <- file.path(extracted_dir, row$accession)
    marker <- file.path(target, ".complete")
    if (!file.exists(marker)) {
      dir.create(target, recursive = TRUE, showWarnings = FALSE)
      message("Extracting: ", destination)
      utils::untar(destination, exdir = target)
      if (!length(list.files(target, all.files = FALSE))) {
        stop("Archive extraction produced no files: ", destination)
      }
      file.create(marker)
    }
  }
}

omnipath_url <- paste0(
  "https://archive.omnipathdb.org/legacy-webservice-20260624T211750Z/",
  "omnipath_webservice_interactions.tsv.xz"
)
download_one(
  omnipath_url,
  file.path(resource_dir, "omnipath_webservice_interactions_20260624.tsv.xz")
)

development <- utils::read.csv(
  file.path(root, "data_manifest", "development_geo_contrasts.csv"),
  check.names = FALSE
)
external <- utils::read.csv(
  file.path(root, "data_manifest", "external_contrasts.csv"),
  check.names = FALSE
)
expression_accessions <- unique(c(
  development$study_id,
  "GSE19182",
  intersect(unique(external$study_id), c("GSE7833", "GSE28992", "GSE46911"))
))
metadata_accessions <- intersect(
  unique(external$study_id),
  c("GSE200421", "GSE163827", "GSE84986")
)
geo_accessions <- unique(c(expression_accessions, metadata_accessions))

options(download.file.method.GEOquery = "libcurl")
platforms <- character()
for (accession in geo_accessions) {
  accession_dir <- file.path(geo_dir, accession)
  dir.create(accession_dir, recursive = TRUE, showWarnings = FALSE)
  existing <- list.files(
    accession_dir,
    pattern = paste0("^", accession, "_GPL[0-9]+_eset[.]rds$"),
    full.names = TRUE
  )
  if (!length(existing)) {
    message("Downloading GEO series matrix: ", accession)
    series <- tryCatch(
      GEOquery::getGEO(
        accession,
        GSEMatrix = TRUE,
        getGPL = FALSE,
        destdir = accession_dir
      ),
      error = function(error) {
        stop(
          "GEO series matrix unavailable for ", accession, "\n",
          conditionMessage(error)
        )
      }
    )
    if (!length(series)) stop("GEO returned no ExpressionSet for ", accession)
    for (eset in series) {
      platform <- Biobase::annotation(eset)
      if (!nzchar(platform)) stop("Missing platform annotation for ", accession)
      metadata_only <- accession %in% metadata_accessions
      if (!ncol(Biobase::exprs(eset)) ||
          (!metadata_only && !nrow(Biobase::exprs(eset)))) {
        message("Skipping empty virtual platform ", accession, " / ", platform)
        next
      }
      saveRDS(
        eset,
        file.path(
          accession_dir,
          paste0(accession, "_", platform, "_eset.rds")
        ),
        version = 3
      )
    }
    existing <- list.files(
      accession_dir,
      pattern = paste0("^", accession, "_GPL[0-9]+_eset[.]rds$"),
      full.names = TRUE
    )
  }
  usable <- existing[vapply(existing, function(path) {
    eset <- readRDS(path)
    ncol(Biobase::exprs(eset)) > 0L &&
      (accession %in% metadata_accessions || nrow(Biobase::exprs(eset)) > 0L)
  }, logical(1))]
  if (!length(usable)) {
    stop(
      "GEO has no usable public series record for ", accession,
      ". Add its public supplementary matrix or metadata source to ",
      "data_manifest/public_files.csv."
    )
  }
  if (accession %in% expression_accessions) {
    platforms <- c(
      platforms,
      sub(
        paste0("^", accession, "_(GPL[0-9]+)_eset[.]rds$"),
        "\\1",
        basename(usable)
      )
    )
  }
}

platform_table <- function(platform) {
  for (annotated in c(TRUE, FALSE)) {
    gpl <- tryCatch(
      GEOquery::getGEO(
        platform,
        AnnotGPL = annotated,
        destdir = platform_dir
      ),
      error = function(error) NULL
    )
    if (is.null(gpl)) next
    table <- GEOquery::Table(gpl)
    if (nrow(table) && ncol(table)) return(table)
  }
  stop(
    "GEO platform annotation is empty for ", platform,
    " in both curated AnnotGPL and submitter GPL sources."
  )
}

for (platform in sort(unique(platforms))) {
  destination <- file.path(platform_dir, paste0(platform, "_table.csv.gz"))
  if (file.exists(destination) && file.info(destination)$size > 0) next
  message("Downloading GEO platform annotation: ", platform)
  table <- platform_table(platform)
  connection <- gzfile(destination, "wt")
  utils::write.csv(table, connection, row.names = FALSE)
  close(connection)
}

workbooks <- list.files(
  supplement_dir,
  pattern = "[.]xlsx$",
  recursive = TRUE,
  full.names = TRUE
)
if (length(workbooks)) {
  python <- Sys.getenv("PYTHON", unset = "python")
  status <- suppressWarnings(
    system2(python, "--version", stdout = FALSE, stderr = FALSE)
  )
  if (!identical(status, 0L)) {
    stop(
      "Python is required for three public Excel workbooks. ",
      "Install requirements.txt or set the PYTHON environment variable."
    )
  }
  status <- system2(
    python,
    c(file.path(root, "scripts", "convert_workbooks.py"), "--root", root)
  )
  if (!identical(status, 0L)) stop("Excel workbook conversion failed")
}

message("Public input download completed: ", raw_dir)
