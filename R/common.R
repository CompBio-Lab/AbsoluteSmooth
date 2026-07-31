options(stringsAsFactors = FALSE, warn = 1)

initialize_runtime <- function() {
  Sys.setenv(
    TZ = "UTC",
    OMP_NUM_THREADS = "1",
    OPENBLAS_NUM_THREADS = "1",
    MKL_NUM_THREADS = "1",
    VECLIB_MAXIMUM_THREADS = "1",
    NUMEXPR_NUM_THREADS = "1"
  )
  try(Sys.setlocale("LC_NUMERIC", "C"), silent = TRUE)
  RNGkind(
    kind = "Mersenne-Twister",
    normal.kind = "Inversion",
    sample.kind = "Rejection"
  )
  invisible(TRUE)
}

project_root <- function() {
  override <- Sys.getenv("ABSOLUTE_SMOOTH_ROOT", unset = "")
  if (nzchar(override)) {
    return(normalizePath(override, winslash = "/", mustWork = TRUE))
  }
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (!length(file_arg)) {
    return(normalizePath(getwd(), winslash = "/", mustWork = TRUE))
  }
  script <- normalizePath(
    sub("^--file=", "", file_arg[[1]]),
    winslash = "/",
    mustWork = TRUE
  )
  normalizePath(file.path(dirname(script), ".."), winslash = "/", mustWork = TRUE)
}

require_packages <- function(packages) {
  missing <- packages[
    !vapply(packages, requireNamespace, logical(1), quietly = TRUE)
  ]
  if (length(missing)) {
    stop(
      "Missing R packages: ", paste(missing, collapse = ", "),
      ". Run renv::restore() from the repository root."
    )
  }
}

clean_symbol <- function(x) {
  x <- toupper(trimws(as.character(x)))
  x[is.na(x) | x == ""] <- NA_character_
  x
}

clean_rank <- function(symbol, statistic) {
  symbol <- clean_symbol(symbol)
  statistic <- as.numeric(statistic)
  keep <- !is.na(symbol) & is.finite(statistic)
  x <- data.frame(
    symbol = symbol[keep],
    statistic = statistic[keep],
    stringsAsFactors = FALSE
  )
  x <- x[order(x$symbol, -abs(x$statistic), -x$statistic), , drop = FALSE]
  x <- x[!duplicated(x$symbol), , drop = FALSE]
  out <- x$statistic
  names(out) <- x$symbol
  out
}

stable_seed <- function(base, ...) {
  chars <- utf8ToInt(paste(..., collapse = "|"))
  as.integer((base + sum(chars * seq_along(chars))) %% .Machine$integer.max)
}

auc_one_target <- function(target_score, control_scores) {
  control_scores <- control_scores[is.finite(control_scores)]
  if (!is.finite(target_score) || !length(control_scores)) return(NA_real_)
  mean(target_score > control_scores) + 0.5 * mean(target_score == control_scores)
}

pad_rows <- function(rows) {
  rows <- Filter(function(x) !is.null(x) && nrow(x), rows)
  if (!length(rows)) return(data.frame())
  columns <- unique(unlist(lapply(rows, names), use.names = FALSE))
  rows <- lapply(rows, function(x) {
    for (name in setdiff(columns, names(x))) x[[name]] <- NA
    x[, columns, drop = FALSE]
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

write_csv_atomic <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  temporary <- paste0(path, ".tmp")
  utils::write.csv(x, temporary, row.names = FALSE, na = "")
  if (file.exists(path)) file.remove(path)
  if (!file.rename(temporary, path)) stop("Unable to write ", path)
  invisible(path)
}

read_workflow_config <- function(root) {
  values <- utils::read.csv(
    file.path(root, "config", "workflow.csv"),
    check.names = FALSE
  )
  setNames(values$value, values$parameter)
}

parse_numeric_grid <- function(value) {
  as.numeric(strsplit(as.character(value), ",", fixed = TRUE)[[1]])
}

load_frozen_inputs <- function(root) {
  processed <- file.path(root, "data", "processed")
  required <- c(
    "development_inputs.rds",
    "external_inputs.rds",
    "pathway_gene_sets.rds",
    "omnipath_network.rds"
  )
  missing <- required[!file.exists(file.path(processed, required))]
  if (length(missing)) {
    stop(
      "Processed inputs are missing: ", paste(missing, collapse = ", "),
      ". Run scripts/download_inputs.R and scripts/preprocess_inputs.R."
    )
  }
  list(
    directory = processed,
    development = readRDS(file.path(processed, "development_inputs.rds")),
    development_manifest = utils::read.csv(
      file.path(root, "data_manifest", "development_benchmark.csv"),
      check.names = FALSE
    ),
    external = readRDS(file.path(processed, "external_inputs.rds")),
    external_definitions = utils::read.csv(
      file.path(root, "data_manifest", "external_contrasts.csv"),
      check.names = FALSE
    ),
    pathways = readRDS(file.path(processed, "pathway_gene_sets.rds")),
    network = readRDS(file.path(processed, "omnipath_network.rds")),
    matched = utils::read.csv(
      file.path(root, "data_manifest", "matched_negative_pathways.csv"),
      check.names = FALSE
    )
  )
}
