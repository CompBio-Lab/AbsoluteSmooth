run_external_validation <- function(root, run_dir) {
  inputs <- load_frozen_inputs(root)
  config <- read_workflow_config(root)
  output_dir <- file.path(run_dir, "external")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  frozen_path <- file.path(run_dir, "development", "frozen_method.csv")
  if (!file.exists(frozen_path)) stop("Run development selection before external validation")
  frozen <- utils::read.csv(frozen_path, check.names = FALSE)
  if (nrow(frozen) != 1L ||
      frozen$method != "Absolute_Smooth" ||
      abs(frozen$alpha - 0.2) > 1e-15 ||
      !isTRUE(as.logical(frozen$frozen_before_external_scoring))) {
    stop("External validation requires frozen Absolute Smooth alpha=0.2")
  }

  definitions <- inputs$external_definitions
  external <- inputs$external
  if (length(external) != 56L ||
      length(unique(definitions$study_id)) != 20L ||
      length(unique(definitions$target_class)) != 9L) {
    stop("Expected 56 external contrasts, 20 studies, and 9 target classes")
  }
  if (!setequal(names(external), definitions$contrast_id)) {
    stop("External input names do not match the frozen definitions")
  }

  pathways <- inputs$pathways
  network <- inputs$network
  matched <- inputs$matched
  allowed_genes <- unique(c(unlist(pathways, use.names = FALSE), network$network_genes))
  allowed_genes <- allowed_genes[!is.na(allowed_genes)]
  seed_base <- as.integer(config[["seed_base"]])

  reconstruction <- vector("list", length(external))
  recomputed <- vector("list", length(external))
  names(recomputed) <- names(external)
  for (index in seq_along(external)) {
    item <- external[[index]]
    statistic <- fit_limma_statistic(item)
    old <- item$statistic
    common <- intersect(names(statistic), names(old))
    exact <- (
      length(common) == length(statistic) &&
        length(common) == length(old) &&
        identical(unname(statistic[common]), unname(old[common]))
    )
    maximum <- if (length(common)) {
      max(abs(statistic[common] - old[common]))
    } else {
      Inf
    }
    reconstruction[[index]] <- data.frame(
      study_id = item$study_id,
      contrast_id = item$contrast_id,
      genes_recomputed = length(statistic),
      genes_reference = length(old),
      common_genes = length(common),
      maximum_absolute_difference = maximum,
      exact = exact,
      stringsAsFactors = FALSE
    )
    if (!exact) {
      stop("limma reconstruction differs from the frozen statistic for ", item$contrast_id)
    }
    keep <- names(statistic) %in% allowed_genes
    recomputed[[item$contrast_id]] <- clean_rank(
      names(statistic)[keep], statistic[keep]
    )
  }
  reconstruction <- pad_rows(reconstruction)
  write_csv_atomic(
    reconstruction,
    file.path(output_dir, "limma_reconstruction_audit.csv")
  )

  rows <- list()
  for (index in seq_len(nrow(definitions))) {
    meta <- definitions[index, , drop = FALSE]
    statistic <- recomputed[[meta$contrast_id]]
    standard <- score_standard(
      statistic, pathways, meta$contrast_id, seed_base
    )
    absolute <- score_absolute(
      statistic, pathways, network, frozen$alpha,
      meta$contrast_id, seed_base
    )$pathway
    standard$method <- "Standard_fgsea"
    absolute$method <- "Absolute_Smooth"
    for (pathway_table in list(standard, absolute)) {
      pathway_table$study_id <- meta$study_id
      pathway_table$contrast_id <- meta$contrast_id
      pathway_table$target_class <- meta$target_class
      rows[[length(rows) + 1L]] <- pathway_table
    }
    if (index %% 10L == 0L || index == nrow(definitions)) {
      cat("External scoring:", index, "of", nrow(definitions), "contrasts\n")
    }
  }
  pathway_level <- pad_rows(rows)
  write_csv_atomic(
    pathway_level,
    file.path(output_dir, "external_pathway_level.csv")
  )

  evaluate_one <- function(x) {
    target <- x$target_class[[1]]
    controls <- matched$negative_class[matched$target_class == target]
    metric <- evaluate_pathways(x, target, controls)
    metric$study_id <- x$study_id[[1]]
    metric$contrast_id <- x$contrast_id[[1]]
    metric$target_class <- target
    metric$method <- x$method[[1]]
    metric
  }
  split_key <- interaction(
    pathway_level$method, pathway_level$contrast_id, drop = TRUE
  )
  contrast_level <- pad_rows(lapply(split(pathway_level, split_key), evaluate_one))
  write_csv_atomic(
    contrast_level,
    file.path(output_dir, "external_contrast_level.csv")
  )

  study_level <- aggregate(
    cbind(auc, target_top3, negative_top3, tradeoff) ~
      study_id + target_class + method,
    data = contrast_level, FUN = mean
  )
  write_csv_atomic(
    study_level,
    file.path(output_dir, "external_study_level.csv")
  )

  standard_study <- study_level[study_level$method == "Standard_fgsea", ]
  absolute_study <- study_level[study_level$method == "Absolute_Smooth", ]
  paired <- merge(
    standard_study, absolute_study,
    by = c("study_id", "target_class"),
    suffixes = c("_standard", "_absolute")
  )
  paired$delta_auc <- paired$auc_absolute - paired$auc_standard
  paired$delta_top3 <- paired$target_top3_absolute - paired$target_top3_standard
  paired$delta_tradeoff <- paired$tradeoff_absolute - paired$tradeoff_standard
  write_csv_atomic(
    paired,
    file.path(output_dir, "external_paired_study_results.csv")
  )

  set.seed(as.integer(config[["bootstrap_seed"]]))
  bootstrap_replicates <- as.integer(config[["bootstrap_replicates"]])
  bootstrap_delta <- replicate(
    bootstrap_replicates,
    mean(sample(paired$delta_auc, nrow(paired), replace = TRUE))
  )
  bootstrap_ci <- unname(stats::quantile(
    bootstrap_delta, c(0.025, 0.975), names = FALSE
  ))
  write_csv_atomic(
    data.frame(
      replicate = seq_len(bootstrap_replicates),
      mean_delta_auc = bootstrap_delta
    ),
    file.path(output_dir, "external_bootstrap_distribution.csv")
  )

  exact_signflip <- function(delta) {
    n <- length(delta)
    total <- 2^n
    observed <- mean(delta)
    extreme_one <- 0
    extreme_two <- 0
    null_sum <- 0
    null_sumsq <- 0
    chunk <- 50000L
    for (start in seq.int(0, total - 1, by = chunk)) {
      identifiers <- start:min(total - 1, start + chunk - 1L)
      signs <- vapply(seq_len(n), function(bit) {
        ifelse(
          bitwAnd(identifiers, bitwShiftL(1L, bit - 1L)) == 0L,
          -1, 1
        )
      }, numeric(length(identifiers)))
      values <- as.numeric(signs %*% delta) / n
      extreme_one <- extreme_one + sum(values >= observed - 1e-15)
      extreme_two <- extreme_two + sum(abs(values) >= abs(observed) - 1e-15)
      null_sum <- null_sum + sum(values)
      null_sumsq <- null_sumsq + sum(values^2)
    }
    data.frame(
      permutations = total,
      observed_mean_delta = observed,
      one_sided_p = extreme_one / total,
      two_sided_p = extreme_two / total,
      null_mean = null_sum / total,
      null_sd = sqrt(
        (null_sumsq - null_sum^2 / total) / (total - 1)
      ),
      stringsAsFactors = FALSE
    )
  }
  signflip <- exact_signflip(paired$delta_auc)
  write_csv_atomic(
    signflip,
    file.path(output_dir, "external_signflip_test.csv")
  )

  class_summary <- aggregate(
    cbind(
      auc_standard, auc_absolute, delta_auc,
      delta_top3, delta_tradeoff
    ) ~ target_class,
    data = paired, FUN = mean
  )
  class_summary$n_studies <- as.integer(
    table(paired$target_class)[class_summary$target_class]
  )
  class_summary <- class_summary[, c(
    "target_class", "n_studies", "auc_standard", "auc_absolute",
    "delta_auc", "delta_top3", "delta_tradeoff"
  )]
  write_csv_atomic(
    class_summary,
    file.path(output_dir, "external_target_class_robustness.csv")
  )

  leave_class <- pad_rows(lapply(sort(unique(paired$target_class)), function(target) {
    remaining <- paired[paired$target_class != target, , drop = FALSE]
    data.frame(
      removed_target_class = target,
      remaining_studies = nrow(remaining),
      mean_delta_auc = mean(remaining$delta_auc),
      mean_delta_top3 = mean(remaining$delta_top3),
      mean_delta_tradeoff = mean(remaining$delta_tradeoff),
      stringsAsFactors = FALSE
    )
  }))
  write_csv_atomic(
    leave_class,
    file.path(output_dir, "external_leave_one_class_out.csv")
  )

  method_summary <- pad_rows(lapply(
    split(contrast_level, contrast_level$method),
    function(metrics) {
      method <- metrics$method[[1]]
      method_pathways <- pathway_level[pathway_level$method == method, ]
      target_rows <- method_pathways$pathway_class == method_pathways$target_class
      matched_rows <- vapply(seq_len(nrow(method_pathways)), function(index) {
        target <- method_pathways$target_class[[index]]
        method_pathways$pathway_class[[index]] %in%
          matched$negative_class[matched$target_class == target]
      }, logical(1))
      study <- study_level[study_level$method == method, ]
      data.frame(
        method = method,
        studies = length(unique(metrics$study_id)),
        contrasts = nrow(metrics),
        study_macro_auc = mean(study$auc),
        study_macro_target_top3 = mean(study$target_top3),
        study_macro_negative_top3 = mean(study$negative_top3),
        study_macro_tradeoff = mean(study$tradeoff),
        target_q05_rows = sum(
          target_rows & method_pathways$adjusted_p_value < 0.05
        ),
        matched_negative_q05_rows = sum(
          matched_rows & method_pathways$adjusted_p_value < 0.05
        ),
        all_q05_rows = sum(method_pathways$adjusted_p_value < 0.05),
        stringsAsFactors = FALSE
      )
    }
  ))
  write_csv_atomic(
    method_summary,
    file.path(output_dir, "external_method_summary.csv")
  )

  tolerance <- 1e-12
  standard_summary <- method_summary[
    method_summary$method == "Standard_fgsea", , drop = FALSE
  ]
  absolute_summary <- method_summary[
    method_summary$method == "Absolute_Smooth", , drop = FALSE
  ]
  external_summary <- data.frame(
    metric = c(
      "external_studies",
      "external_contrasts",
      "external_target_classes",
      "external_standard_study_macro_auc",
      "external_absolute_study_macro_auc",
      "external_standard_top3",
      "external_absolute_top3",
      "external_standard_target_q05_rows",
      "external_absolute_target_q05_rows",
      "external_standard_matched_negative_q05_rows",
      "external_absolute_matched_negative_q05_rows",
      "external_standard_all_q05_rows",
      "external_absolute_all_q05_rows",
      "external_wins",
      "external_ties",
      "external_losses",
      "external_signflip_one_sided_p",
      "external_limma_exact_reconstructions"
    ),
    value = c(
      nrow(paired),
      nrow(definitions),
      length(unique(definitions$target_class)),
      standard_summary$study_macro_auc,
      absolute_summary$study_macro_auc,
      standard_summary$study_macro_target_top3,
      absolute_summary$study_macro_target_top3,
      standard_summary$target_q05_rows,
      absolute_summary$target_q05_rows,
      standard_summary$matched_negative_q05_rows,
      absolute_summary$matched_negative_q05_rows,
      standard_summary$all_q05_rows,
      absolute_summary$all_q05_rows,
      sum(paired$delta_auc > tolerance),
      sum(abs(paired$delta_auc) <= tolerance),
      sum(paired$delta_auc < -tolerance),
      signflip$one_sided_p,
      sum(reconstruction$exact)
    ),
    stringsAsFactors = FALSE
  )
  write_csv_atomic(
    external_summary,
    file.path(output_dir, "external_summary.csv")
  )
  invisible(list(summary = external_summary, methods = method_summary))
}

