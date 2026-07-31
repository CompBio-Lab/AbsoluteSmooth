#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, warn = 1)
arguments <- commandArgs(trailingOnly = TRUE)
value_after <- function(name, default = NULL) {
  hit <- which(arguments == name)
  if (!length(hit)) return(default)
  if (hit[[1]] == length(arguments)) stop("Missing value after ", name)
  arguments[[hit[[1]] + 1L]]
}

script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (!length(script_arg)) stop("Run this file with Rscript")
root <- normalizePath(
  file.path(dirname(sub("^--file=", "", script_arg[[1]])), ".."),
  winslash = "/",
  mustWork = TRUE
)

development_manifest <- utils::read.csv(
  file.path(root, "data_manifest", "development_benchmark.csv"),
  check.names = FALSE
)
development_manifest <- development_manifest[
  as.logical(development_manifest$primary_label_eligible),
  ,
  drop = FALSE
]
external_manifest <- utils::read.csv(
  file.path(root, "data_manifest", "external_contrasts.csv"),
  check.names = FALSE
)
matched <- utils::read.csv(
  file.path(root, "data_manifest", "matched_negative_pathways.csv"),
  check.names = FALSE
)
membership <- utils::read.csv(
  file.path(root, "data_manifest", "pathway_membership.csv"),
  check.names = FALSE
)

manifest_checks <- c(
  nrow(development_manifest) == 93L,
  length(unique(development_manifest$study_id)) == 82L,
  nrow(external_manifest) == 56L,
  length(unique(external_manifest$study_id)) == 20L,
  length(unique(external_manifest$target_class)) == 9L,
  all(table(matched$target_class) == 3L),
  setequal(unique(membership$pathway_class), unique(matched$target_class))
)
if (!all(manifest_checks)) stop("Frozen benchmark manifest verification failed")

processed <- file.path(root, "data", "processed")
if (file.exists(file.path(processed, "omnipath_network.rds"))) {
  network <- readRDS(file.path(processed, "omnipath_network.rds"))
  if (length(network$network_genes) != 7087L || nrow(network$edges) != 70274L) {
    stop("Archived OmniPath reconstruction does not match 7,087 genes / 70,274 edges")
  }
}

run_dir <- value_after("--run-dir")
if (is.null(run_dir)) {
  cat(
    "Smoke test passed: 93 development contrasts / 82 study groups; ",
    "56 external contrasts / 20 studies / 9 pathway classes.\n",
    sep = ""
  )
  quit(status = 0L)
}
run_dir <- normalizePath(run_dir, winslash = "/", mustWork = TRUE)

summary_paths <- c(
  file.path(run_dir, "development", "development_summary.csv"),
  file.path(run_dir, "external", "external_summary.csv")
)
missing <- summary_paths[!file.exists(summary_paths)]
if (length(missing)) stop("Missing result summary: ", paste(missing, collapse = ", "))
observed <- do.call(
  rbind,
  lapply(summary_paths, utils::read.csv, check.names = FALSE)
)
observed <- setNames(as.numeric(observed$value), observed$metric)

expected <- c(
  development_studies = 82,
  development_contrasts = 93,
  development_standard_study_macro_auc = 0.643495934959350,
  development_absolute_nested_study_macro_auc = 0.725609756097561,
  external_studies = 20,
  external_contrasts = 56,
  external_target_classes = 9,
  external_standard_study_macro_auc = 0.764242424242424,
  external_absolute_study_macro_auc = 0.826969696969697,
  external_standard_top3 = 0.732196969696970,
  external_absolute_top3 = 0.737727272727273,
  external_standard_target_q05_rows = 28,
  external_absolute_target_q05_rows = 50,
  external_standard_matched_negative_q05_rows = 26,
  external_absolute_matched_negative_q05_rows = 118,
  external_standard_all_q05_rows = 126,
  external_absolute_all_q05_rows = 389,
  external_wins = 9,
  external_ties = 6,
  external_losses = 5,
  external_signflip_one_sided_p = 0.275390625,
  external_limma_exact_reconstructions = 56
)
missing_metrics <- setdiff(names(expected), names(observed))
if (length(missing_metrics)) {
  stop("Missing result metrics: ", paste(missing_metrics, collapse = ", "))
}
comparison <- data.frame(
  metric = names(expected),
  expected = unname(expected),
  observed = unname(observed[names(expected)]),
  stringsAsFactors = FALSE
)
comparison$absolute_difference <- abs(comparison$observed - comparison$expected)
comparison$passed <- comparison$absolute_difference <= 1e-12
utils::write.csv(
  comparison,
  file.path(run_dir, "verification.csv"),
  row.names = FALSE
)
if (!all(comparison$passed)) {
  print(comparison[!comparison$passed, , drop = FALSE])
  stop("One or more key results differ from the frozen reference")
}

frozen <- utils::read.csv(
  file.path(run_dir, "development", "frozen_method.csv"),
  check.names = FALSE
)
if (nrow(frozen) != 1L ||
    frozen$method != "Absolute_Smooth" ||
    abs(frozen$alpha - 0.2) > 1e-15) {
  stop("The frozen external method is not Absolute Smooth alpha=0.2")
}
cat("Verification passed:", run_dir, "\n")
