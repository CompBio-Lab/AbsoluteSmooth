smooth_all_genes <- function(statistic, W, node_names, alpha,
                             max_iter = 100L, tolerance = 1e-6) {
  statistic <- statistic[is.finite(statistic)]
  overlap <- intersect(names(statistic), node_names)
  initial <- numeric(length(node_names))
  names(initial) <- node_names
  initial[overlap] <- statistic[overlap]
  current <- initial
  for (iteration in seq_len(max_iter)) {
    next_value <- alpha * as.numeric(W %*% current) + (1 - alpha) * initial
    if (sum(abs(next_value - current)) < tolerance) {
      current <- next_value
      break
    }
    current <- next_value
  }
  names(current) <- node_names
  result <- statistic
  result[overlap] <- current[overlap]
  result
}

run_class_fgsea <- function(statistic, pathways, score_type, seed,
                            min_size = 10L, max_size = 500L) {
  statistic <- statistic[
    is.finite(statistic) & !is.na(names(statistic)) & nzchar(names(statistic))
  ]
  statistic <- statistic[!duplicated(names(statistic))]
  statistic <- sort(statistic, decreasing = TRUE)
  set.seed(seed)
  result <- suppressWarnings(as.data.frame(fgsea::fgsea(
    pathways = pathways,
    stats = statistic,
    minSize = min_size,
    maxSize = max_size,
    scoreType = score_type,
    BPPARAM = BiocParallel::SerialParam(progressbar = FALSE)
  )))
  result <- result[, c("pathway", "pval", "padj", "NES", "size"), drop = FALSE]
  missing <- setdiff(names(pathways), result$pathway)
  if (length(missing)) {
    result <- rbind(
      result,
      data.frame(
        pathway = missing, pval = 1, padj = 1, NES = 0,
        size = lengths(pathways[missing]), stringsAsFactors = FALSE
      )
    )
  }
  result <- result[match(names(pathways), result$pathway), ]
  nonfinite <- !is.finite(result$pval) | !is.finite(result$padj) | !is.finite(result$NES)
  result$pval[nonfinite] <- 1
  result$padj[nonfinite] <- 1
  result$NES[nonfinite] <- 0
  result$ranking_score <- -log10(pmax(result$pval, 1e-300)) + 1e-9 * abs(result$NES)
  result
}

as_pathway_table <- function(result) {
  data.frame(
    pathway_class = result$pathway,
    score = result$ranking_score,
    p_value = result$pval,
    adjusted_p_value = result$padj,
    statistic = result$NES,
    overlap = result$size,
    stringsAsFactors = FALSE
  )
}

score_standard <- function(statistic, pathways, contrast_id, seed_base = 20260719L) {
  as_pathway_table(run_class_fgsea(
    statistic, pathways, "std",
    stable_seed(seed_base, contrast_id, "Standard")
  ))
}

score_absolute <- function(statistic, pathways, network, alpha, contrast_id,
                           seed_base = 20260719L) {
  smoothed <- smooth_all_genes(
    abs(statistic), network$W_unsigned, network$network_genes, alpha
  )
  if (alpha == 0 &&
      !identical(unname(smoothed[names(statistic)]), unname(abs(statistic)))) {
    stop("Absolute alpha=0 identity failed for ", contrast_id)
  }
  list(
    pathway = as_pathway_table(run_class_fgsea(
      smoothed, pathways, "pos",
      stable_seed(seed_base, contrast_id, "Absolute", alpha)
    )),
    gene_statistic = smoothed
  )
}

fit_limma_statistic <- function(item, assignment = NULL, allowed_genes = NULL) {
  if (is.null(assignment)) {
    design <- item$design
  } else {
    group <- factor(
      ifelse(assignment == 1L, "Treatment", "Control"),
      levels = c("Control", "Treatment")
    )
    design <- if (is.null(item$block)) {
      stats::model.matrix(~ group)
    } else {
      stats::model.matrix(~ factor(item$block) + group)
    }
  }
  matrix <- item$permutation_matrix
  if (item$input_type == "counts") {
    dge <- edgeR::DGEList(counts = matrix)
    dge <- edgeR::calcNormFactors(dge)
    transformed <- limma::voom(dge, design = design, plot = FALSE)
    fit <- limma::eBayes(limma::lmFit(transformed, design), trend = FALSE)
  } else {
    fit <- limma::eBayes(limma::lmFit(matrix, design), trend = TRUE)
  }
  table <- limma::topTable(
    fit, coef = "groupTreatment", number = Inf, sort.by = "none"
  )
  statistic <- table$t
  names(statistic) <- rownames(table)
  if (!is.null(allowed_genes)) {
    keep <- is.finite(statistic) & names(statistic) %in% allowed_genes
    statistic <- statistic[keep]
  }
  clean_rank(names(statistic), statistic)
}

evaluate_pathways <- function(pathway_table, target, controls) {
  scores <- setNames(pathway_table$score, pathway_table$pathway_class)
  ranks <- setNames(
    rank(-pathway_table$score, ties.method = "average"),
    pathway_table$pathway_class
  )
  qvalues <- setNames(
    pathway_table$adjusted_p_value,
    pathway_table$pathway_class
  )
  data.frame(
    auc = auc_one_target(scores[target], scores[controls]),
    target_rank = unname(ranks[target]),
    target_top3 = as.numeric(ranks[target] <= 3),
    negative_top3 = sum(ranks[controls] <= 3),
    tradeoff = as.numeric(ranks[target] <= 3) - sum(ranks[controls] <= 3),
    target_q05 = as.numeric(qvalues[target] < 0.05),
    negative_q05 = sum(qvalues[controls] < 0.05),
    all_q05 = sum(qvalues < 0.05),
    stringsAsFactors = FALSE
  )
}

