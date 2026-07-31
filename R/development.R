run_development <- function(root, run_dir) {
  inputs <- load_frozen_inputs(root)
  config <- read_workflow_config(root)
  output_dir <- file.path(run_dir, "development")
  checkpoint_dir <- file.path(output_dir, "checkpoints")
  dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)

  manifest <- inputs$development_manifest
  manifest <- manifest[as.logical(manifest$primary_label_eligible), , drop = FALSE]
  if (nrow(manifest) != 93L || length(unique(manifest$study_id)) != 82L) {
    stop("Expected 93 eligible development contrasts in 82 study groups")
  }
  if (!all(table(inputs$matched$target_class) == 3L)) {
    stop("Every target class must have exactly three matched negatives")
  }

  pathways <- inputs$pathways
  network <- inputs$network
  allowed_genes <- unique(c(unlist(pathways, use.names = FALSE), network$network_genes))
  allowed_genes <- allowed_genes[!is.na(allowed_genes)]
  coarse_alphas <- parse_numeric_grid(config[["coarse_alpha_grid"]])
  fine_alphas <- parse_numeric_grid(config[["fine_alpha_grid"]])
  absolute_alphas <- sort(unique(c(coarse_alphas, fine_alphas)))
  seed_base <- as.integer(config[["seed_base"]])

  development_by_id <- setNames(
    inputs$development,
    vapply(inputs$development, function(item) item$contrast_id, character(1))
  )
  if (!all(manifest$contrast_id %in% names(development_by_id))) {
    stop("The development input bundle is missing eligible contrasts")
  }

  score_one <- function(meta) {
    checkpoint <- file.path(checkpoint_dir, paste0(meta$contrast_id, ".rds"))
    if (file.exists(checkpoint)) return(readRDS(checkpoint))
    item <- development_by_id[[meta$contrast_id]]
    raw <- item$statistic
    keep <- names(raw) %in% allowed_genes
    statistic <- clean_rank(names(raw)[keep], raw[keep])
    rows <- list()

    standard <- score_standard(statistic, pathways, meta$contrast_id, seed_base)
    standard$method <- "Standard_fgsea"
    standard$alpha <- 0
    rows[[1]] <- standard

    for (alpha in absolute_alphas) {
      absolute <- score_absolute(
        statistic, pathways, network, alpha, meta$contrast_id, seed_base
      )$pathway
      absolute$method <- "Absolute_Smooth"
      absolute$alpha <- alpha
      rows[[length(rows) + 1L]] <- absolute
    }

    result <- pad_rows(lapply(rows, function(x) {
      x$contrast_id <- meta$contrast_id
      x$study_id <- meta$study_id
      x$target_class <- meta$target_class
      x
    }))
    saveRDS(result, checkpoint, compress = "xz")
    result
  }

  pathway_rows <- vector("list", nrow(manifest))
  for (index in seq_len(nrow(manifest))) {
    pathway_rows[[index]] <- score_one(manifest[index, , drop = FALSE])
    if (index %% 10L == 0L || index == nrow(manifest)) {
      cat("Development scoring:", index, "of", nrow(manifest), "contrasts\n")
    }
  }
  pathway_level <- pad_rows(pathway_rows)
  write_csv_atomic(
    pathway_level,
    file.path(output_dir, "development_pathway_level.csv")
  )

  evaluate_one <- function(x) {
    target <- x$target_class[[1]]
    controls <- inputs$matched$negative_class[
      inputs$matched$target_class == target
    ]
    metric <- evaluate_pathways(x, target, controls)
    metric$method <- x$method[[1]]
    metric$alpha <- x$alpha[[1]]
    metric$contrast_id <- x$contrast_id[[1]]
    metric$study_id <- x$study_id[[1]]
    metric$target_class <- target
    metric
  }

  split_key <- interaction(
    pathway_level$method, pathway_level$alpha, pathway_level$contrast_id,
    drop = TRUE
  )
  contrast_metrics <- pad_rows(lapply(split(pathway_level, split_key), evaluate_one))
  write_csv_atomic(
    contrast_metrics,
    file.path(output_dir, "development_contrast_metrics.csv")
  )

  summarize_configurations <- function(metrics) {
    study <- aggregate(
      cbind(auc, target_top3, negative_top3, tradeoff) ~ method + alpha + study_id,
      data = metrics, FUN = mean
    )
    overall <- aggregate(
      cbind(auc, target_top3, negative_top3, tradeoff) ~ method + alpha,
      data = study, FUN = mean
    )
    names(overall)[names(overall) == "auc"] <- "mean_study_auc"
    names(overall)[names(overall) == "target_top3"] <- "mean_study_top3"
    names(overall)[names(overall) == "negative_top3"] <- "mean_study_negative_top3"
    names(overall)[names(overall) == "tradeoff"] <- "mean_study_tradeoff"

    class_study <- aggregate(
      auc ~ method + alpha + target_class + study_id,
      data = metrics, FUN = mean
    )
    class_summary <- aggregate(
      auc ~ method + alpha + target_class,
      data = class_study, FUN = mean
    )
    worst_class <- aggregate(
      auc ~ method + alpha,
      data = class_summary, FUN = min
    )
    names(worst_class)[names(worst_class) == "auc"] <- "minimum_class_auc"
    summary <- merge(overall, worst_class, by = c("method", "alpha"), all.x = TRUE)
    summary$complexity_order <- ifelse(summary$method == "Standard_fgsea", 1L, 2L)
    summary
  }

  select_coarse <- function(summary) {
    stage <- summary[
      summary$mean_study_auc >= max(summary$mean_study_auc) - 0.01,
      , drop = FALSE
    ]
    stage <- stage[
      stage$minimum_class_auc >= max(stage$minimum_class_auc) - 0.01,
      , drop = FALSE
    ]
    stage <- stage[order(
      -stage$mean_study_tradeoff,
      stage$complexity_order,
      stage$alpha,
      stage$method
    ), , drop = FALSE]
    stage[1, , drop = FALSE]
  }

  coarse_metrics <- contrast_metrics[
    contrast_metrics$method == "Standard_fgsea" |
      (contrast_metrics$method == "Absolute_Smooth" &
         contrast_metrics$alpha %in% coarse_alphas),
    , drop = FALSE
  ]
  coarse_summary <- summarize_configurations(coarse_metrics)
  coarse_selected <- select_coarse(coarse_summary)
  coarse_summary$selected_final <- (
    coarse_summary$method == coarse_selected$method &
      coarse_summary$alpha == coarse_selected$alpha
  )
  write_csv_atomic(
    coarse_summary[order(-coarse_summary$mean_study_auc), ],
    file.path(output_dir, "coarse_configuration_summary.csv")
  )
  if (coarse_selected$method != "Absolute_Smooth" ||
      abs(coarse_selected$alpha - 0.2) > 1e-15) {
    stop("The frozen full-development selection no longer chooses Absolute Smooth alpha=0.2")
  }

  absolute_fine <- contrast_metrics[
    contrast_metrics$method == "Absolute_Smooth" &
      contrast_metrics$alpha %in% fine_alphas,
    , drop = FALSE
  ]
  fine_by_study <- aggregate(
    cbind(auc, target_top3, negative_top3) ~ study_id + alpha,
    data = absolute_fine, FUN = mean
  )
  fine_by_study$tradeoff <- (
    fine_by_study$target_top3 - fine_by_study$negative_top3
  )

  select_fine <- function(x) {
    summary <- pad_rows(lapply(split(x, x$alpha), function(z) {
      data.frame(
        alpha = z$alpha[[1]],
        mean_auc = mean(z$auc),
        mean_tradeoff = mean(z$tradeoff),
        q10_auc = unname(stats::quantile(z$auc, 0.10)),
        sd_auc = stats::sd(z$auc),
        stringsAsFactors = FALSE
      )
    }))
    summary <- summary[order(
      -summary$mean_auc,
      -summary$mean_tradeoff,
      -summary$q10_auc,
      summary$sd_auc,
      abs(summary$alpha - 0.1)
    ), ]
    list(alpha = summary$alpha[[1]], summary = summary)
  }

  fine_nested <- pad_rows(lapply(sort(unique(fine_by_study$study_id)), function(heldout) {
    selected_alpha <- select_fine(
      fine_by_study[fine_by_study$study_id != heldout, , drop = FALSE]
    )$alpha
    row <- fine_by_study[
      fine_by_study$study_id == heldout &
        fine_by_study$alpha == selected_alpha,
      , drop = FALSE
    ]
    data.frame(
      heldout_study = heldout,
      selected_alpha = selected_alpha,
      heldout_auc = row$auc,
      heldout_top3 = row$target_top3,
      heldout_negative_top3 = row$negative_top3,
      heldout_tradeoff = row$tradeoff,
      stringsAsFactors = FALSE
    )
  }))
  write_csv_atomic(
    fine_nested,
    file.path(output_dir, "fine_alpha_nested_loso.csv")
  )

  fine_selection <- select_fine(fine_by_study)
  fine_summary <- fine_selection$summary
  fine_summary$selected_final <- fine_summary$alpha == fine_selection$alpha
  write_csv_atomic(
    fine_summary,
    file.path(output_dir, "fine_alpha_summary.csv")
  )

  standard_metrics <- contrast_metrics[
    contrast_metrics$method == "Standard_fgsea", , drop = FALSE
  ]
  standard_study <- aggregate(auc ~ study_id, standard_metrics, mean)
  development_summary <- data.frame(
    metric = c(
      "development_studies",
      "development_contrasts",
      "development_standard_study_macro_auc",
      "development_absolute_nested_study_macro_auc",
      "fine_grid_full_development_selected_alpha",
      "frozen_external_alpha"
    ),
    value = c(
      length(unique(manifest$study_id)),
      nrow(manifest),
      mean(standard_study$auc),
      mean(fine_nested$heldout_auc),
      fine_selection$alpha,
      coarse_selected$alpha
    ),
    stringsAsFactors = FALSE
  )
  write_csv_atomic(
    development_summary,
    file.path(output_dir, "development_summary.csv")
  )

  frozen <- data.frame(
    method = coarse_selected$method,
    alpha = coarse_selected$alpha,
    mean_development_study_auc = coarse_selected$mean_study_auc,
    minimum_development_class_auc = coarse_selected$minimum_class_auc,
    mean_development_tradeoff = coarse_selected$mean_study_tradeoff,
    frozen_before_external_scoring = TRUE,
    stringsAsFactors = FALSE
  )
  write_csv_atomic(frozen, file.path(output_dir, "frozen_method.csv"))
  invisible(list(summary = development_summary, frozen = frozen))
}

