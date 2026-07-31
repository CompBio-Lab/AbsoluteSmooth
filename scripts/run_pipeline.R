#!/usr/bin/env Rscript

arguments <- commandArgs(trailingOnly = TRUE)
argument_value <- function(name, default = NULL) {
  hit <- which(arguments == name)
  if (!length(hit)) return(default)
  if (hit[[1]] == length(arguments)) stop("Missing value after ", name)
  arguments[[hit[[1]] + 1L]]
}
has_flag <- function(name) name %in% arguments

script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (!length(script_arg)) stop("Run this file with Rscript")
root <- normalizePath(
  file.path(dirname(sub("^--file=", "", script_arg[[1]])), ".."),
  winslash = "/",
  mustWork = TRUE
)
Sys.setenv(ABSOLUTE_SMOOTH_ROOT = root)
source(file.path(root, "R", "common.R"))
initialize_runtime()

rscript <- file.path(R.home("bin"), "Rscript")
processed_required <- file.path(
  root,
  "data",
  "processed",
  c(
    "development_inputs.rds",
    "external_inputs.rds",
    "pathway_gene_sets.rds",
    "omnipath_network.rds"
  )
)
if (!all(file.exists(processed_required))) {
  if (!has_flag("--skip-download")) {
    status <- system2(rscript, file.path(root, "scripts", "download_inputs.R"))
    if (!identical(status, 0L)) stop("Public input download failed")
  }
  status <- system2(rscript, file.path(root, "scripts", "preprocess_inputs.R"))
  if (!identical(status, 0L)) stop("Public input preprocessing failed")
}

require_packages(c("Matrix", "fgsea", "BiocParallel", "limma", "edgeR"))
source(file.path(root, "R", "methods.R"))
source(file.path(root, "R", "development.R"))
source(file.path(root, "R", "external_validation.R"))
source(file.path(root, "R", "phenotype_permutations.R"))

run_id <- argument_value(
  "--run-id",
  format(Sys.time(), "%Y%m%dT%H%M%S", tz = "UTC")
)
if (!grepl("^[A-Za-z0-9_.-]+$", run_id)) {
  stop("run-id may contain only letters, numbers, dot, underscore, and hyphen")
}
run_dir <- file.path(root, "results", run_id)
dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)

write_figures <- function(run_dir) {
  figure_dir <- file.path(run_dir, "figures")
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

  development <- utils::read.csv(
    file.path(run_dir, "development", "development_summary.csv"),
    check.names = FALSE
  )
  external <- utils::read.csv(
    file.path(run_dir, "external", "external_method_summary.csv"),
    check.names = FALSE
  )
  paired <- utils::read.csv(
    file.path(run_dir, "external", "external_paired_study_results.csv"),
    check.names = FALSE
  )

  metric <- function(name) development$value[development$metric == name]
  auc <- matrix(
    c(
      metric("development_standard_study_macro_auc"),
      metric("development_absolute_nested_study_macro_auc"),
      external$study_macro_auc[external$method == "Standard_fgsea"],
      external$study_macro_auc[external$method == "Absolute_Smooth"]
    ),
    nrow = 2,
    byrow = FALSE,
    dimnames = list(c("Standard fgsea", "Absolute Smooth"), c("Development", "External"))
  )
  grDevices::png(
    file.path(figure_dir, "development_external_auc.png"),
    width = 1800,
    height = 1300,
    res = 300
  )
  graphics::par(mar = c(5, 5, 1, 1), las = 1)
  graphics::barplot(
    auc,
    beside = TRUE,
    col = c("#6B7280", "#0891B2"),
    ylim = c(0, 1),
    ylab = "Study-macro AUC",
    border = NA
  )
  graphics::legend(
    "topleft",
    legend = rownames(auc),
    fill = c("#6B7280", "#0891B2"),
    bty = "n"
  )
  grDevices::dev.off()

  paired <- paired[order(paired$delta_auc), , drop = FALSE]
  grDevices::png(
    file.path(figure_dir, "external_paired_delta_auc.png"),
    width = 1900,
    height = 1500,
    res = 300
  )
  graphics::par(mar = c(10, 5, 1, 1), las = 2)
  graphics::plot(
    seq_len(nrow(paired)),
    paired$delta_auc,
    pch = 19,
    col = ifelse(paired$delta_auc > 0, "#0891B2", "#6B7280"),
    xaxt = "n",
    xlab = "",
    ylab = "Absolute Smooth - Standard AUC"
  )
  graphics::axis(1, at = seq_len(nrow(paired)), labels = paired$study_id, cex.axis = 0.7)
  graphics::abline(h = 0, lty = 2, col = "#B91C1C")
  grDevices::dev.off()

  counts <- rbind(
    external[external$method == "Standard_fgsea", c(
      "target_q05_rows", "matched_negative_q05_rows", "all_q05_rows"
    )],
    external[external$method == "Absolute_Smooth", c(
      "target_q05_rows", "matched_negative_q05_rows", "all_q05_rows"
    )]
  )
  rownames(counts) <- c("Standard fgsea", "Absolute Smooth")
  grDevices::png(
    file.path(figure_dir, "external_significant_pathways.png"),
    width = 1800,
    height = 1300,
    res = 300
  )
  graphics::par(mar = c(5, 5, 1, 1), las = 1)
  graphics::barplot(
    as.matrix(counts),
    beside = TRUE,
    col = c("#6B7280", "#0891B2"),
    names.arg = c("Target", "Matched negative", "All"),
    ylab = "Significant pathway rows (BH q < 0.05)",
    border = NA
  )
  graphics::legend(
    "topleft",
    legend = rownames(counts),
    fill = c("#6B7280", "#0891B2"),
    bty = "n"
  )
  grDevices::dev.off()
}

cat("Running development selection\n")
run_development(root, run_dir)
cat("Running frozen external validation\n")
run_external_validation(root, run_dir)
if (!has_flag("--skip-permutations")) {
  cat("Running phenotype-label permutations\n")
  run_phenotype_permutations(root, run_dir)
}
write_figures(run_dir)

verification_arguments <- c(
  file.path(root, "scripts", "verify_results.R"),
  "--run-dir",
  run_dir
)
status <- system2(rscript, verification_arguments)
if (!identical(status, 0L)) stop("Result verification failed")
cat("Absolute Smooth pipeline completed:", run_dir, "\n")
