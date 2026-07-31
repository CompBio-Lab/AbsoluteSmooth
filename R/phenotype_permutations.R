enumerate_assignments <- function(group, block = NULL) {
  observed <- as.integer(group == "Treatment")
  n <- length(observed)
  if (is.null(block)) {
    choices <- combn(seq_len(n), sum(observed), simplify = FALSE)
    assignments <- t(vapply(
      choices,
      function(index) replace(integer(n), index, 1L),
      integer(n)
    ))
  } else {
    split_indices <- split(seq_len(n), block)
    options <- lapply(split_indices, function(index) {
      combn(index, sum(observed[index]), simplify = FALSE)
    })
    option_grid <- expand.grid(
      lapply(options, seq_along),
      KEEP.OUT.ATTRS = FALSE
    )
    assignments <- t(apply(option_grid, 1, function(selection) {
      treated <- unlist(mapply(
        function(choice, set) options[[set]][[choice]],
        selection,
        seq_along(options),
        SIMPLIFY = FALSE
      ), use.names = FALSE)
      replace(integer(n), treated, 1L)
    }))
  }
  assignments <- unique(assignments)
  observed_index <- which(apply(assignments, 1, function(x) {
    identical(as.integer(x), observed)
  }))
  if (length(observed_index) != 1L) {
    stop("Observed assignment was not found exactly once")
  }
  list(assignments = assignments, observed_index = observed_index)
}

run_phenotype_permutations <- function(root, run_dir) {
  inputs <- load_frozen_inputs(root)
  config <- read_workflow_config(root)
  output_dir <- file.path(run_dir, "phenotype_permutations")
  checkpoint_dir <- file.path(output_dir, "checkpoints")
  dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)

  frozen_path <- file.path(run_dir, "development", "frozen_method.csv")
  if (!file.exists(frozen_path)) stop("Run development selection first")
  frozen <- utils::read.csv(frozen_path, check.names = FALSE)
  if (frozen$method != "Absolute_Smooth" ||
      abs(frozen$alpha - 0.2) > 1e-15) {
    stop("Phenotype permutations require Absolute Smooth alpha=0.2")
  }

  pathways <- inputs$pathways
  network <- inputs$network
  matched <- inputs$matched
  allowed_genes <- unique(c(unlist(pathways, use.names = FALSE), network$network_genes))
  allowed_genes <- allowed_genes[!is.na(allowed_genes)]
  seed_base <- as.integer(config[["seed_base"]])

  score_assignment <- function(item, assignment) {
    statistic <- fit_limma_statistic(item, assignment, allowed_genes)
    standard <- score_standard(
      statistic, pathways, item$contrast_id, seed_base
    )
    absolute <- score_absolute(
      statistic, pathways, network, frozen$alpha,
      item$contrast_id, seed_base
    )$pathway
    standard$method <- "Standard_fgsea"
    absolute$method <- "Absolute_Smooth"
    rbind(standard, absolute)
  }

  score_contrast <- function(item) {
    checkpoint <- file.path(checkpoint_dir, paste0(item$contrast_id, ".rds"))
    if (file.exists(checkpoint)) return(readRDS(checkpoint))
    assignment_design <- enumerate_assignments(item$group, item$block)
    rows <- vector("list", nrow(assignment_design$assignments))
    for (index in seq_len(nrow(assignment_design$assignments))) {
      scored <- score_assignment(
        item, assignment_design$assignments[index, ]
      )
      scored$study_id <- item$study_id
      scored$contrast_id <- item$contrast_id
      scored$target_class <- item$target_class
      scored$assignment_id <- index
      scored$observed_assignment <- (
        index == assignment_design$observed_index
      )
      rows[[index]] <- scored
    }
    result <- pad_rows(rows)
    saveRDS(result, checkpoint, compress = "xz")
    result
  }

  all_rows <- vector("list", length(inputs$external))
  for (index in seq_along(inputs$external)) {
    all_rows[[index]] <- score_contrast(inputs$external[[index]])
    cat(
      "Phenotype permutations:", index, "of", length(inputs$external),
      inputs$external[[index]]$contrast_id, "\n"
    )
  }
  permutations <- pad_rows(all_rows)

  split_key <- interaction(
    permutations$method,
    permutations$contrast_id,
    permutations$pathway_class,
    drop = TRUE
  )
  calibrated <- pad_rows(lapply(split(permutations, split_key), function(z) {
    observed <- z$score[z$observed_assignment]
    if (length(observed) != 1L) stop("Expected one observed pathway score")
    data.frame(
      study_id = z$study_id[[1]],
      contrast_id = z$contrast_id[[1]],
      target_class = z$target_class[[1]],
      method = z$method[[1]],
      pathway_class = z$pathway_class[[1]],
      observed_score = observed,
      exact_assignments = length(unique(z$assignment_id)),
      phenotype_p_value = mean(z$score >= observed - 1e-15),
      stringsAsFactors = FALSE
    )
  }))
  calibrated$phenotype_q_value <- ave(
    calibrated$phenotype_p_value,
    interaction(calibrated$method, calibrated$contrast_id, drop = TRUE),
    FUN = function(p) stats::p.adjust(p, method = "BH")
  )
  calibrated$phenotype_q05 <- calibrated$phenotype_q_value < 0.05
  write_csv_atomic(
    calibrated,
    file.path(output_dir, "phenotype_calibrated_pathway_level.csv")
  )

  contrast_key <- interaction(
    calibrated$method, calibrated$contrast_id, drop = TRUE
  )
  contrast_summary <- pad_rows(lapply(split(calibrated, contrast_key), function(z) {
    target <- z$target_class[[1]]
    controls <- matched$negative_class[matched$target_class == target]
    data.frame(
      study_id = z$study_id[[1]],
      contrast_id = z$contrast_id[[1]],
      target_class = target,
      method = z$method[[1]],
      exact_assignments = unique(z$exact_assignments),
      target_phenotype_p = z$phenotype_p_value[z$pathway_class == target],
      target_phenotype_q = z$phenotype_q_value[z$pathway_class == target],
      target_phenotype_q05 = z$phenotype_q05[z$pathway_class == target],
      negative_phenotype_q05 = sum(
        z$phenotype_q05[z$pathway_class %in% controls]
      ),
      all_pathway_q05 = sum(z$phenotype_q05),
      stringsAsFactors = FALSE
    )
  }))
  write_csv_atomic(
    contrast_summary,
    file.path(output_dir, "phenotype_calibrated_contrast_summary.csv")
  )

  method_summary <- pad_rows(lapply(
    split(contrast_summary, contrast_summary$method),
    function(z) {
      study_target <- aggregate(
        target_phenotype_q05 ~ study_id, z, max
      )
      data.frame(
        method = z$method[[1]],
        contrasts = nrow(z),
        studies = length(unique(z$study_id)),
        target_significant_contrasts = sum(z$target_phenotype_q05),
        target_significant_studies = sum(study_target$target_phenotype_q05),
        matched_negative_significant_rows = sum(z$negative_phenotype_q05),
        all_significant_pathway_rows = sum(z$all_pathway_q05),
        median_exact_assignments = stats::median(z$exact_assignments),
        contrasts_capable_of_q_below_0_05 = sum(
          1 / z$exact_assignments * length(pathways) < 0.05
        ),
        stringsAsFactors = FALSE
      )
    }
  ))
  write_csv_atomic(
    method_summary,
    file.path(output_dir, "phenotype_calibration_summary.csv")
  )

  standard <- method_summary[method_summary$method == "Standard_fgsea", ]
  absolute <- method_summary[method_summary$method == "Absolute_Smooth", ]
  summary <- data.frame(
    metric = c(
      "phenotype_standard_target_q05_rows",
      "phenotype_absolute_target_q05_rows"
    ),
    value = c(
      standard$target_significant_contrasts,
      absolute$target_significant_contrasts
    ),
    stringsAsFactors = FALSE
  )
  write_csv_atomic(
    summary,
    file.path(output_dir, "phenotype_summary.csv")
  )
  invisible(method_summary)
}

