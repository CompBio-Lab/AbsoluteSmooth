#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, warn = 1)

script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (!length(script_arg)) stop("Run this file with Rscript")
root <- normalizePath(
  file.path(dirname(sub("^--file=", "", script_arg[[1]])), ".."),
  winslash = "/", mustWork = TRUE
)

required <- c(
  "Matrix", "limma", "edgeR", "Biobase", "AnnotationDbi", "org.Hs.eg.db"
)
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  stop("Missing R packages: ", paste(missing, collapse = ", "))
}

raw_dir <- file.path(root, "data", "raw")
geo_dir <- file.path(raw_dir, "geo")
platform_dir <- file.path(raw_dir, "platforms")
supplement_dir <- file.path(raw_dir, "supplementary")
extracted_dir <- file.path(raw_dir, "extracted")
workbook_dir <- file.path(root, "data", "processed", "workbook_csv")
output_dir <- file.path(root, "data", "processed")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

clean_symbol <- function(x) {
  x <- toupper(trimws(as.character(x)))
  x[is.na(x) | !nzchar(x) | x %in% c("NA", "---", "NULL")] <- NA_character_
  x
}

clean_rank <- function(symbol, statistic) {
  symbol <- clean_symbol(symbol)
  statistic <- as.numeric(statistic)
  keep <- !is.na(symbol) & is.finite(statistic)
  table <- data.frame(
    symbol = symbol[keep], statistic = statistic[keep],
    stringsAsFactors = FALSE
  )
  table <- table[order(table$symbol, -abs(table$statistic), -table$statistic), ]
  table <- table[!duplicated(table$symbol), ]
  result <- table$statistic
  names(result) <- table$symbol
  result
}

map_ids <- function(ids, keytype) {
  ids <- sub("[.][0-9]+$", "", as.character(ids))
  keys <- unique(ids[!is.na(ids) & nzchar(ids)])
  mapped <- AnnotationDbi::mapIds(
    org.Hs.eg.db::org.Hs.eg.db,
    keys = keys, keytype = keytype, column = "SYMBOL", multiVals = "first"
  )
  clean_symbol(unname(mapped[ids]))
}

collapse_matrix <- function(matrix, symbols, mode = c("sum", "mean")) {
  mode <- match.arg(mode)
  matrix <- as.matrix(matrix)
  storage.mode(matrix) <- "double"
  symbols <- clean_symbol(symbols)
  keep <- !is.na(symbols) & apply(matrix, 1, function(z) any(is.finite(z)))
  matrix <- matrix[keep, , drop = FALSE]
  symbols <- symbols[keep]
  matrix[!is.finite(matrix)] <- 0
  collapsed <- rowsum(matrix, symbols, reorder = FALSE)
  if (mode == "mean") {
    counts <- as.numeric(table(factor(symbols, levels = rownames(collapsed))))
    collapsed <- collapsed / counts
  }
  collapsed
}

read_platform_table <- function(platform) {
  path <- file.path(platform_dir, paste0(platform, "_table.csv.gz"))
  if (!file.exists(path)) stop("Missing platform annotation: ", path)
  utils::read.csv(gzfile(path), check.names = FALSE)
}

platform_symbols <- function(platform, first_symbol = FALSE) {
  table <- read_platform_table(platform)
  candidates <- c(
    "Gene symbol", "Gene Symbol", "GENE_SYMBOL", "gene_assignment",
    "Symbol", "SYMBOL"
  )
  symbol_column <- candidates[candidates %in% names(table)][1]
  if (!is.na(symbol_column)) {
    raw <- as.character(table[[symbol_column]])
    if (platform == "GPL5188" && symbol_column == "gene_assignment") {
      ambiguous <- is.na(raw) | raw == "" | grepl("///", raw, fixed = TRUE)
      raw <- vapply(
        strsplit(raw, "//", fixed = TRUE),
        function(parts) if (length(parts)) trimws(tail(parts, 1)) else NA_character_,
        character(1)
      )
      raw <- clean_symbol(raw)
      valid <- grepl("^[A-Z0-9][A-Z0-9._-]*$", raw) &
        !grepl("^(ENS|NM_|NR_|XM_|XR_|AK[0-9]|BC[0-9]|---$)", raw)
      raw[ambiguous | !valid] <- NA_character_
    } else if (first_symbol) {
      raw <- sub("(///|//|;|,).*$", "", raw)
    } else {
      raw[grepl("///", raw, fixed = TRUE)] <- NA_character_
    }
    symbols <- clean_symbol(raw)
  } else if ("Entrez ID" %in% names(table)) {
    symbols <- map_ids(table[["Entrez ID"]], "ENTREZID")
  } else if ("GB_ACC" %in% names(table)) {
    symbols <- map_ids(table[["GB_ACC"]], "ACCNUM")
  } else {
    stop("No supported gene identifier column in platform ", platform)
  }
  setNames(symbols, as.character(table$ID))
}

find_eset <- function(accession, required_samples = NULL, platform = NULL) {
  paths <- list.files(
    file.path(geo_dir, accession),
    pattern = paste0("^", accession, "_GPL[0-9]+_eset[.]rds$"),
    full.names = TRUE
  )
  if (!is.null(platform)) {
    paths <- paths[grepl(paste0("_", platform, "_eset[.]rds$"), paths)]
  }
  if (!length(paths)) stop("No downloaded GEO ExpressionSet for ", accession)
  objects <- lapply(paths, readRDS)
  if (!is.null(required_samples)) {
    hit <- vapply(
      objects,
      function(eset) all(required_samples %in% Biobase::sampleNames(eset)),
      logical(1)
    )
    if (sum(hit) != 1L) {
      stop(accession, " expected one ExpressionSet containing all selected samples")
    }
    return(objects[[which(hit)]])
  }
  if (length(objects) != 1L) {
    stop(accession, " has multiple platforms; specify one")
  }
  objects[[1]]
}

fit_probe_limma <- function(expression, symbols, controls, treated, block = NULL) {
  selected <- c(controls, treated)
  expression <- expression[, selected, drop = FALSE]
  storage.mode(expression) <- "double"
  q99 <- unname(stats::quantile(expression[is.finite(expression)], 0.99))
  if (is.finite(q99) && q99 > 100) expression <- log2(pmax(expression, 0) + 1)
  keep <- !is.na(symbols) & apply(expression, 1, function(x) all(is.finite(x)))
  expression <- expression[keep, , drop = FALSE]
  symbols <- symbols[keep]
  condition <- factor(
    c(rep("Control", length(controls)), rep("Treatment", length(treated))),
    levels = c("Control", "Treatment")
  )
  design <- if (is.null(block)) {
    stats::model.matrix(~ condition)
  } else {
    stats::model.matrix(~ factor(block) + condition)
  }
  fit <- limma::eBayes(limma::lmFit(expression, design))
  table <- limma::topTable(
    fit, coef = "conditionTreatment", number = Inf, sort.by = "none"
  )
  clean_rank(symbols, table$t)
}

prepare_geo_development <- function() {
  designs <- utils::read.csv(
    file.path(root, "data_manifest", "development_geo_contrasts.csv"),
    check.names = FALSE
  )
  output <- vector("list", nrow(designs))
  for (index in seq_len(nrow(designs))) {
    row <- designs[index, , drop = FALSE]
    controls <- strsplit(row$control_samples, ";", fixed = TRUE)[[1]]
    treated <- strsplit(row$perturbed_samples, ";", fixed = TRUE)[[1]]
    required <- c(controls, treated)
    eset <- find_eset(row$study_id, required)
    platform <- Biobase::annotation(eset)
    expression <- Biobase::exprs(eset)
    symbols <- unname(platform_symbols(platform)[rownames(expression)])
    statistic <- fit_probe_limma(expression, symbols, controls, treated)
    output[[index]] <- list(
      contrast_id = row$contrast_id,
      study_id = row$study_id,
      source_id = row$source_id,
      target_class = row$target_class,
      expected_direction = row$expected_direction,
      treatment = row$treatment,
      statistic = statistic
    )
    message("Prepared development contrast ", index, "/", nrow(designs))
  }
  output
}

prepare_gse19182 <- function() {
  contrasts <- utils::read.csv(
    file.path(root, "data_manifest", "gse19182_contrasts.csv"),
    check.names = FALSE
  )
  benchmark <- utils::read.csv(
    file.path(root, "data_manifest", "development_benchmark.csv"),
    check.names = FALSE
  )
  ids <- benchmark$contrast_id[
    as.logical(benchmark$primary_label_eligible) &
      benchmark$source_id == "ASTHMA_ALL"
  ]
  contrasts <- contrasts[contrasts$contrast_id %in% ids, , drop = FALSE]
  samples <- utils::read.csv(
    file.path(root, "data_manifest", "gse19182_samples.csv"),
    check.names = FALSE
  )
  eset <- find_eset("GSE19182", platform = "GPL6244")
  probe_map <- platform_symbols("GPL6244", first_symbol = TRUE)
  output <- vector("list", nrow(contrasts))
  for (index in seq_len(nrow(contrasts))) {
    row <- contrasts[index, , drop = FALSE]
    assignment <- samples[
      samples$contrast_id == row$contrast_id &
        as.logical(samples$include_in_benchmark),
      , drop = FALSE
    ]
    expression <- Biobase::exprs(eset)[, assignment$sample_id, drop = FALSE]
    assignment <- assignment[match(colnames(expression), assignment$sample_id), ]
    condition <- factor(
      assignment$condition,
      levels = c("Control", row$case_condition_name)
    )
    design <- stats::model.matrix(~ factor(assignment$paired_id) + condition)
    fit <- limma::eBayes(limma::lmFit(expression, design))
    table <- limma::topTable(
      fit,
      coef = paste0("condition", row$case_condition_name),
      number = Inf, sort.by = "none"
    )
    statistic <- clean_rank(
      unname(probe_map[rownames(table)]),
      table$t
    )
    output[[index]] <- list(
      contrast_id = row$contrast_id,
      study_id = "GSE19182",
      source_id = "ASTHMA_ALL",
      target_class = "JAK-STAT",
      expected_direction = "unknown",
      treatment = row$treatment,
      statistic = statistic
    )
  }
  output
}

prepare_gse97979 <- function() {
  path <- file.path(
    supplement_dir, "GSE97979", "GSE97979_norm_counts_hek293.tsv.gz"
  )
  table <- utils::read.delim(gzfile(path), check.names = FALSE)
  expression <- as.matrix(table[, -(1:3), drop = FALSE])
  storage.mode(expression) <- "double"
  rownames(expression) <- clean_symbol(table$gene_name)
  keep <- !is.na(rownames(expression)) &
    apply(expression, 1, function(value) all(is.finite(value)))
  expression <- expression[keep, , drop = FALSE]
  if (anyDuplicated(rownames(expression))) {
    variance <- apply(expression, 1, stats::var)
    order_index <- order(rownames(expression), -variance)
    expression <- expression[order_index, , drop = FALSE]
    expression <- expression[!duplicated(rownames(expression)), , drop = FALSE]
  }
  prefixes <- c(
    MAPK_4OHT = "4OHT", JAK_STAT_IFNg = "IFN",
    PI3K_Ly294002 = "Ly", TGFB_TGF1b = "TGF",
    TNFA_NFKB_TNFa = "TNF"
  )
  classes <- c(
    MAPK_4OHT = "MAPK", JAK_STAT_IFNg = "JAK-STAT",
    PI3K_Ly294002 = "PI3K", TGFB_TGF1b = "TGFb",
    TNFA_NFKB_TNFa = "NFkB"
  )
  directions <- c(
    MAPK_4OHT = "up", JAK_STAT_IFNg = "up",
    PI3K_Ly294002 = "down", TGFB_TGF1b = "up",
    TNFA_NFKB_TNFa = "up"
  )
  output <- list()
  for (time in c("1h", "4h")) {
    for (label in names(prefixes)) {
      treated <- grep(
        paste0("^", prefixes[[label]], "_", time, "_"),
        colnames(expression), value = TRUE
      )
      controls <- grep(
        paste0("^BSA_", time, "_"),
        colnames(expression), value = TRUE
      )
      condition <- factor(
        c(rep("Control", length(controls)), rep("Treatment", length(treated))),
        levels = c("Control", "Treatment")
      )
      fit <- limma::eBayes(limma::lmFit(
        expression[, c(controls, treated), drop = FALSE],
        stats::model.matrix(~ condition)
      ))
      table <- limma::topTable(
        fit, coef = "conditionTreatment", number = Inf, sort.by = "none"
      )
      id <- paste("GSE97979", label, time, sep = "_")
      output[[id]] <- list(
        contrast_id = id, study_id = "GSE97979",
        source_id = "GSE97979_ALL", target_class = classes[[label]],
        expected_direction = directions[[label]], treatment = label,
        statistic = clean_rank(rownames(table), table$t)
      )
    }
  }
  unname(output)
}

prepare_holland <- function() {
  fit_one <- function(expression, genes, condition, block, id, target, direction) {
    expression <- as.matrix(expression)
    storage.mode(expression) <- "double"
    genes <- clean_symbol(genes)
    keep <- !is.na(genes) & apply(expression, 1, function(x) all(is.finite(x)))
    expression <- expression[keep, , drop = FALSE]
    genes <- genes[keep]
    if (anyDuplicated(genes)) {
      variance <- apply(expression, 1, stats::var)
      order_index <- order(genes, -variance)
      expression <- expression[order_index, , drop = FALSE]
      genes <- genes[order_index]
      keep_unique <- !duplicated(genes)
      expression <- expression[keep_unique, , drop = FALSE]
      genes <- genes[keep_unique]
    }
    rownames(expression) <- genes
    condition <- factor(condition, levels = c("Control", "Treatment"))
    design <- stats::model.matrix(~ factor(block) + condition)
    fit <- limma::eBayes(limma::lmFit(expression, design))
    table <- limma::topTable(
      fit, coef = "conditionTreatment", number = Inf, sort.by = "none"
    )
    list(
      contrast_id = id,
      study_id = sub("_.*$", "", id),
      source_id = "HOLLAND2020",
      target_class = target,
      expected_direction = direction,
      treatment = target,
      statistic = clean_rank(rownames(table), table$t)
    )
  }
  read_csv <- function(accession, file) {
    utils::read.csv(
      gzfile(file.path(supplement_dir, accession, file)),
      check.names = FALSE
    )
  }
  read_tsv <- function(accession, file) {
    utils::read.delim(
      gzfile(file.path(supplement_dir, accession, file)),
      check.names = FALSE
    )
  }

  output <- list()
  table <- read_csv("GSE109460", "GSE109460_FPKM.csv.gz")
  columns <- c("DMSO_0h_1", "DMSO_0h_2", "DMSO_6h_1", "DMSO_6h_2")
  output[[1]] <- fit_one(
    log2(as.matrix(table[, columns]) + 0.5), table$Gene,
    c("Control", "Control", "Treatment", "Treatment"), c(1, 2, 1, 2),
    "GSE109460_NFkB", "NFkB", "up"
  )

  table <- read_csv("GSE102796", "GSE102796_GeneExpression.csv.gz")
  columns <- grep("Lauberth-.*RNA-TNF", names(table), value = TRUE)
  output[[2]] <- fit_one(
    log2(as.matrix(table[, columns]) + 0.5), table$name,
    ifelse(grepl("16-HR", columns), "Treatment", "Control"),
    interaction(
      ifelse(grepl("shp53", columns), "shp53", "shLacZ"),
      ifelse(grepl("-A-", columns), "A", "B")
    ),
    "GSE102796_NFkB", "NFkB", "up"
  )

  table <- read_tsv("GSE64233", "GSE64233_RNA.KD.counts.txt.gz")
  columns <- c("Scr_V1", "Scr_V2", "Scr_V3", "Scr_T1", "Scr_T2", "Scr_T3")
  output[[3]] <- fit_one(
    as.matrix(table[, columns]), table$Symbol,
    c(rep("Control", 3), rep("Treatment", 3)), rep(1:3, 2),
    "GSE64233_NFkB", "NFkB", "up"
  )

  table <- read_tsv("GSE99867", "GSE99867_Aggregated_Tables_FPKM.txt.gz")
  columns <- c("D04", "MM415", "D04-6H", "MM415-6H")
  output[[4]] <- fit_one(
    log2(as.matrix(table[, columns]) + 0.5), table$Transcript,
    c("Control", "Control", "Treatment", "Treatment"),
    c("D04", "MM415", "D04", "MM415"),
    "GSE99867_MAPK", "MAPK", "down"
  )

  table <- read_csv("GSE104602", "GSE104602_RNAdecay_normDEseq2.csv.gz")
  columns <- c("1-0.txt", "2-0.txt", "1-2.txt", "2-2.txt")
  output[[5]] <- fit_one(
    log2(as.matrix(table[, columns]) + 0.5), table[[1]],
    c("Control", "Control", "Treatment", "Treatment"), c(1, 2, 1, 2),
    "GSE104602_TRAIL", "Trail", "up"
  )
  output
}

build_network <- function() {
  path <- file.path(
    raw_dir, "resources", "omnipath_webservice_interactions_20260624.tsv.xz"
  )
  connection <- xzfile(path, "rt")
  interactions <- utils::read.delim(
    connection, check.names = FALSE, stringsAsFactors = FALSE
  )
  close(connection)
  keep <- (
    interactions$ncbi_tax_id_source == 9606 &
      interactions$ncbi_tax_id_target == 9606 &
      as.logical(interactions$omnipath) &
      xor(
        as.logical(interactions$is_stimulation),
        as.logical(interactions$is_inhibition)
      ) &
      !is.na(interactions$source_genesymbol) &
      !is.na(interactions$target_genesymbol) &
      interactions$source_genesymbol != interactions$target_genesymbol
  )
  edges <- data.frame(
    source_gene = trimws(as.character(interactions$source_genesymbol[keep])),
    target_gene = trimws(as.character(interactions$target_genesymbol[keep])),
    weight = ifelse(as.logical(interactions$is_stimulation[keep]), 1, -1),
    stringsAsFactors = FALSE
  )
  edges <- unique(edges)
  edges <- edges[order(edges$source_gene, edges$target_gene, edges$weight), ]
  rownames(edges) <- NULL
  if (nrow(edges) != 70274L) {
    stop("Archived OmniPath edge count differs; expected 70,274, got ", nrow(edges))
  }
  genes <- unique(c(edges$source_gene, edges$target_gene))
  if (length(genes) != 7087L) {
    stop("Archived OmniPath gene count differs; expected 7,087, got ", length(genes))
  }
  unsigned <- Matrix::sparseMatrix(
    i = match(edges$target_gene, genes),
    j = match(edges$source_gene, genes),
    x = 1,
    dims = c(length(genes), length(genes))
  )
  unsigned@x[] <- 1
  column_sums <- Matrix::colSums(abs(unsigned))
  unsigned <- unsigned %*% Matrix::Diagonal(
    x = ifelse(column_sums > 0, 1 / column_sums, 0)
  )
  list(network_genes = genes, edges = edges, W_unsigned = unsigned)
}

read_two_column_matrix <- function(files, value_column = 2L) {
  ids <- NULL
  values <- vector("list", length(files))
  for (index in seq_along(files)) {
    connection <- if (endsWith(files[[index]], ".gz")) {
      gzfile(files[[index]], "rt")
    } else {
      file(files[[index]], "rt")
    }
    table <- utils::read.delim(
      connection, header = FALSE, check.names = FALSE,
      quote = "", comment.char = ""
    )
    close(connection)
    if (is.null(ids)) ids <- as.character(table[[1]])
    if (!identical(ids, as.character(table[[1]]))) {
      stop("Gene row order mismatch in ", basename(files[[index]]))
    }
    values[[index]] <- as.numeric(table[[value_column]])
  }
  matrix <- do.call(cbind, values)
  rownames(matrix) <- ids
  colnames(matrix) <- basename(files)
  matrix
}

rename_gsm_files <- function(matrix, accession, platform) {
  eset <- find_eset(accession, platform = platform)
  metadata <- Biobase::pData(eset)
  gsm <- sub("^(GSM[0-9]+).*$", "\\1", colnames(matrix))
  title_map <- setNames(as.character(metadata$title), rownames(metadata))
  titles <- unname(title_map[gsm])
  if (anyNA(titles)) stop("Unable to map GSM filenames to titles for ", accession)
  colnames(matrix) <- titles
  matrix
}

read_eset_matrix <- function(accession, platform) {
  eset <- find_eset(accession, platform = platform)
  matrix <- Biobase::exprs(eset)
  metadata <- Biobase::pData(eset)
  colnames(matrix) <- as.character(
    metadata$title[match(colnames(matrix), rownames(metadata))]
  )
  symbols <- unname(platform_symbols(platform, first_symbol = TRUE)[rownames(matrix)])
  collapse_matrix(matrix, symbols, "mean")
}

prepare_normalized <- function(matrix) {
  matrix <- as.matrix(matrix)
  storage.mode(matrix) <- "double"
  finite <- matrix[is.finite(matrix)]
  if (!length(finite)) stop("Expression matrix has no finite values")
  if (min(finite) >= 0 && unname(stats::quantile(finite, 0.99)) > 50) {
    matrix <- log2(matrix + 0.5)
  }
  keep <- apply(
    matrix, 1,
    function(values) all(is.finite(values)) && stats::sd(values) > 0
  )
  matrix[keep, , drop = FALSE]
}

fit_external <- function(
    matrix, treated, control, block = NULL,
    input_type = c("counts", "normalized")) {
  input_type <- match.arg(input_type)
  selected <- c(control, treated)
  matrix <- matrix[, selected, drop = FALSE]
  group <- factor(
    c(rep("Control", length(control)), rep("Treatment", length(treated))),
    levels = c("Control", "Treatment")
  )
  design <- if (is.null(block)) {
    stats::model.matrix(~ group)
  } else {
    stats::model.matrix(~ factor(block) + group)
  }
  if (input_type == "counts") {
    matrix[matrix < 0 | !is.finite(matrix)] <- 0
    keep <- rowSums(matrix >= 5) >= 2
    matrix <- matrix[keep, , drop = FALSE]
    dge <- edgeR::DGEList(counts = matrix)
    dge <- edgeR::calcNormFactors(dge)
    transformed <- limma::voom(dge, design = design, plot = FALSE)
    fit <- limma::eBayes(limma::lmFit(transformed, design), trend = FALSE)
    expression <- transformed$E
    permutation_matrix <- matrix
  } else {
    matrix <- prepare_normalized(matrix)
    fit <- limma::eBayes(limma::lmFit(matrix, design), trend = TRUE)
    expression <- matrix
    permutation_matrix <- matrix
  }
  table <- limma::topTable(
    fit, coef = "groupTreatment", number = Inf, sort.by = "none"
  )
  statistic <- table$t
  names(statistic) <- rownames(table)
  statistic <- statistic[is.finite(statistic)]
  list(
    statistic = statistic,
    expression = expression[names(statistic), , drop = FALSE],
    permutation_matrix = permutation_matrix[names(statistic), , drop = FALSE],
    group = group,
    block = if (is.null(block)) NULL else factor(block),
    design = design
  )
}

prepare_external <- function() {
  definitions <- utils::read.csv(
    file.path(root, "data_manifest", "external_contrasts.csv"),
    check.names = FALSE
  )
  results <- list()
  add <- function(
      study_id, contrast_id, target_class, matrix, treated, control,
      input_type, block = NULL, note = "") {
    if (!all(c(treated, control) %in% colnames(matrix))) {
      stop("Missing selected samples for ", contrast_id)
    }
    if (length(treated) < 2L || length(control) < 2L) {
      stop("Insufficient replication for ", contrast_id)
    }
    fit <- fit_external(matrix, treated, control, block, input_type)
    if (length(fit$statistic) < 3000L) {
      stop("Fewer than 3,000 mapped genes for ", contrast_id)
    }
    results[[contrast_id]] <<- c(
      list(
        study_id = study_id, contrast_id = contrast_id,
        target_class = target_class, treated_samples = treated,
        control_samples = control, input_type = input_type, note = note
      ),
      fit
    )
  }
  pick <- function(names, pattern) {
    names[grepl(pattern, names, ignore.case = TRUE, perl = TRUE)]
  }
  supplement <- function(accession, file) {
    file.path(supplement_dir, accession, file)
  }

  files <- list.files(file.path(extracted_dir, "GSE200421"), full.names = TRUE)
  matrix <- rename_gsm_files(
    read_two_column_matrix(files), "GSE200421", "GPL20301"
  )
  matrix <- collapse_matrix(matrix, map_ids(rownames(matrix), "ENSEMBL"), "sum")
  for (cell in c("Kyse", "Fadu")) for (time in c("6h", "72h")) {
    add(
      "GSE200421", paste("GSE200421", cell, "EGF9", time, sep = "_"),
      "EGFR", matrix,
      pick(colnames(matrix), paste0("^", cell, "_EGF 9nM ", time, "_")),
      pick(colnames(matrix), paste0("^", cell, "_control ", time, "_")),
      "counts"
    )
  }

  table <- utils::read.delim(
    gzfile(supplement("GSE84135", "GSE84135_all.counts.tsv.gz")),
    check.names = FALSE
  )
  matrix <- collapse_matrix(as.matrix(table[-1]), map_ids(table[[1]], "ENSEMBL"), "sum")
  add("GSE84135", "GSE84135_WT_TGFB_1d", "TGFb", matrix,
      pick(colnames(matrix), "^WT1d_"), pick(colnames(matrix), "^WT0d_"), "counts")
  add("GSE84135", "GSE84135_WT_TGFB_3d", "TGFb", matrix,
      pick(colnames(matrix), "^WT3d_"), pick(colnames(matrix), "^WT0d_"), "counts")

  path <- list.files(workbook_dir, pattern = "^GSE201506_.*[.]csv$", full.names = TRUE)
  table <- utils::read.csv(path, check.names = FALSE)
  matrix <- collapse_matrix(as.matrix(table[-1]), map_ids(table[[1]], "ENSEMBL"), "mean")
  treated <- pick(colnames(matrix), "TGF")
  control <- pick(colnames(matrix), "Control")
  add("GSE201506", "GSE201506_TGFB1", "TGFb", matrix, treated, control,
      "normalized", sub("-.*$", "", c(control, treated)))

  table <- utils::read.csv(
    gzfile(supplement("GSE179885", "GSE179885_Raw_counts_TPM_Normlized.csv.gz")),
    check.names = FALSE
  )
  matrix <- collapse_matrix(as.matrix(table[-1]), map_ids(table[[1]], "ENSEMBL"), "mean")
  treated <- pick(colnames(matrix), "^Hyp_")
  control <- pick(colnames(matrix), "^Norm_")
  add("GSE179885", "GSE179885_Hypoxia", "Hypoxia", matrix, treated, control,
      "normalized", sub(".*_(T[0-9]+)_.*", "\\1", c(control, treated)))

  files <- list.files(file.path(extracted_dir, "GSE163827"), full.names = TRUE)
  matrix <- rename_gsm_files(
    read_two_column_matrix(files), "GSE163827", "GPL18573"
  )
  matrix <- collapse_matrix(matrix, rownames(matrix), "sum")
  add("GSE163827", "GSE163827_HPAEC_Hypoxia", "Hypoxia", matrix,
      pick(colnames(matrix), "^HPAEC hypoxia [0-9]"),
      pick(colnames(matrix), "^HPAEC normoxia"), "counts")
  add("GSE163827", "GSE163827_HBMVEC_Hypoxia", "Hypoxia", matrix,
      pick(colnames(matrix), "^HBMVECs? hypoxia [0-9]"),
      pick(colnames(matrix), "^HBMVECs? normoxia"), "counts")

  table <- utils::read.csv2(
    gzfile(supplement("GSE234701", "GSE234701_cpm.csv.gz")),
    check.names = FALSE
  )
  matrix <- collapse_matrix(as.matrix(table[-1]), table[[1]], "mean")
  add("GSE234701", "GSE234701_Sustained_Hypoxia", "Hypoxia", matrix,
      pick(colnames(matrix), "^MonHypCTR"), pick(colnames(matrix), "^MonNormCTR"),
      "normalized")
  add("GSE234701", "GSE234701_Intermittent_Hypoxia", "Hypoxia", matrix,
      pick(colnames(matrix), "^MonIHCTR"), pick(colnames(matrix), "^MonNormCTR"),
      "normalized")

  table <- utils::read.delim(
    gzfile(supplement("GSE272860", "GSE272860_salmon.merged.gene_counts.csv.gz")),
    check.names = FALSE
  )
  matrix <- collapse_matrix(as.matrix(table[-c(1, 2)]), table$gene_name, "sum")
  treated <- pick(colnames(matrix), "^NT[12]_H_")
  control <- pick(colnames(matrix), "^NT[12]_N_")
  add("GSE272860", "GSE272860_Hypoxia_NTC", "Hypoxia", matrix, treated, control,
      "counts", sub(".*_([0-9]+)$", "\\1", c(control, treated)))

  matrix <- read_eset_matrix("GSE7833", "GPL2507")
  treated <- pick(colnames(matrix), "hypoxia")
  control <- pick(colnames(matrix), "normoxia")
  add("GSE7833", "GSE7833_Hypoxia", "Hypoxia", matrix, treated, control,
      "normalized", sub("repeat ([0-9]+).*", "\\1", c(control, treated)))

  files <- list.files(file.path(extracted_dir, "GSE84986"), full.names = TRUE)
  matrix <- rename_gsm_files(
    read_two_column_matrix(files), "GSE84986", "GPL20301"
  )
  matrix <- collapse_matrix(matrix, map_ids(rownames(matrix), "ENSEMBL"), "sum")
  treated <- pick(colnames(matrix), "^Wild-type Nutlin-3")
  control <- pick(colnames(matrix), "^Wild-type untreated")
  add("GSE84986", "GSE84986_WT_Nutlin", "p53", matrix, treated, control,
      "counts", sub(".*replicate ([0-9]+)$", "\\1", c(control, treated)))

  table <- utils::read.delim(
    gzfile(supplement("GSE139003", "GSE139003_IMR90_Nutlin3aTimecourse_normCounts.txt.gz")),
    check.names = FALSE
  )
  matrix <- collapse_matrix(as.matrix(table[-1]), table[[1]], "mean")
  for (time in c("6h", "9h", "12h")) {
    add("GSE139003", paste0("GSE139003_Nutlin_", time), "p53", matrix,
        pick(colnames(matrix), paste0("^", time, "_rep")),
        pick(colnames(matrix), "^DMSO_rep"), "normalized")
  }

  table <- utils::read.csv(
    gzfile(supplement("GSE80716", "GSE80716_NUT_VSD.csv.gz")),
    check.names = FALSE
  )
  matrix <- collapse_matrix(as.matrix(table[-1]), table[[1]], "mean")
  add("GSE80716", "GSE80716_Nutlin", "p53", matrix,
      pick(colnames(matrix), "^NUT_"), pick(colnames(matrix), "^DMSO_"),
      "normalized")

  files <- list.files(
    file.path(extracted_dir, "GSE87419"),
    pattern = "GSM24599.*normalized_results[.]csv[.]gz$", full.names = TRUE
  )
  values <- list()
  identifiers <- NULL
  for (file in files) {
    table <- utils::read.csv(gzfile(file), check.names = FALSE)
    if (is.null(identifiers)) identifiers <- table$gene_id
    if (!identical(identifiers, table$gene_id)) stop("GSE87419 row mismatch")
    values[[basename(file)]] <- table$Norm
  }
  matrix <- do.call(cbind, values)
  rownames(matrix) <- identifiers
  matrix <- collapse_matrix(
    matrix, map_ids(sub("^.*[|]", "", rownames(matrix)), "ENTREZID"), "mean"
  )
  for (cell in c("HCC1806", "SUM149pos", "MDAMB468", "HS578T", "WHIM12")) {
    add("GSE87419", paste0("GSE87419_", cell, "_Trametinib"), "MAPK", matrix,
        pick(colnames(matrix), paste0("_", cell, "_500nMtrametinib")),
        pick(colnames(matrix), paste0("_", cell, "_DMSO")), "normalized")
  }

  table <- utils::read.delim(
    gzfile(supplement("GSE228090", "GSE228090_log_normalized_counts.txt.gz")),
    check.names = FALSE, row.names = 1
  )
  matrix <- collapse_matrix(as.matrix(table), map_ids(rownames(table), "ENSEMBL"), "mean")
  for (cell in c("PDX4", "UM004")) for (drug in c("binimetinib", "trametinib")) {
    add("GSE228090", paste0("GSE228090_", cell, "_", tools::toTitleCase(drug)),
        "MAPK", matrix,
        pick(colnames(matrix), paste0("_", cell, ".*_", drug)),
        pick(colnames(matrix), paste0("_", cell, ".*_DMSO")), "normalized")
  }

  matrix <- read_eset_matrix("GSE28992", "GPL10558")
  for (cell in c("OV2008", "MCAS")) for (time in c("6hr", "24hr")) {
    add("GSE28992", paste("GSE28992", cell, "BEZ235", sub("hr", "h", time), sep = "_"),
        "PI3K", matrix,
        pick(colnames(matrix), paste0("^", cell, " bez235 ", time)),
        pick(colnames(matrix), paste0("^", cell, " dmso ", time)), "normalized")
  }

  table <- utils::read.delim(
    gzfile(supplement("GSE60462", "GSE60462_RNA_Exon_counts.txt.gz")),
    check.names = FALSE
  )
  matrix <- collapse_matrix(
    as.matrix(table[grep("^logCPM_", names(table))]), table$Symbol, "mean"
  )
  add("GSE60462", "GSE60462_TNF", "NFkB", matrix,
      pick(colnames(matrix), "^logCPM_T"), pick(colnames(matrix), "^logCPM_V"),
      "normalized")

  path <- list.files(workbook_dir, pattern = "^GSE147310_.*[.]csv$", full.names = TRUE)
  table <- utils::read.csv(path, check.names = FALSE)
  matrix <- collapse_matrix(as.matrix(table[-1]), table[[1]], "mean")
  cell_specs <- list(mono = "mono", MDM = "MDMs", MDDC = "MDDCs")
  stim_specs <- list(TLR2 = "TLR2$", TLR4 = "TLR4$", TLR7 = "TLR7$", TLR78 = "TLR7-8$")
  for (cell in names(cell_specs)) for (stim in names(stim_specs)) {
    if (cell == "MDDC" && stim == "TLR7") next
    treated <- pick(
      colnames(matrix), paste0("_", cell_specs[[cell]], "_", stim_specs[[stim]])
    )
    control <- pick(
      colnames(matrix), paste0("_", cell_specs[[cell]], "_unstimulated$")
    )
    add("GSE147310", paste("GSE147310", cell, stim, sep = "_"), "NFkB", matrix,
        treated, control, "normalized",
        sub("^(D[0-9]+)_.*", "\\1", c(control, treated)))
  }

  table <- utils::read.delim(
    gzfile(supplement("GSE115198", "GSE115198_count_matrix.txt.gz")),
    check.names = FALSE
  )
  matrix <- collapse_matrix(as.matrix(table[-1]), map_ids(table[[1]], "ENSEMBL"), "sum")
  specifications <- list(
    GSE115198_WT_IFNB_12h = c("Beta_CTRL_12hr", "mock_CTRL_12hr"),
    GSE115198_WT_IFNL_12h = c("Lambda_CTRL_12hr", "mock_CTRL_12hr"),
    GSE115198_IRF1KO_IFNB_12h = c("Beta_KO_12hr", "mock_KO_12hr")
  )
  for (id in names(specifications)) {
    add("GSE115198", id, "JAK-STAT", matrix,
        pick(colnames(matrix), specifications[[id]][[1]]),
        pick(colnames(matrix), specifications[[id]][[2]]), "counts")
  }

  table <- utils::read.delim(
    gzfile(supplement("GSE233003", "GSE233003_readcount_genename.txt.gz")),
    check.names = FALSE
  )
  count_columns <- grep("^R[123]_(Mock|6hr|24hr)$", names(table), value = TRUE)
  matrix <- collapse_matrix(as.matrix(table[count_columns]), table$gene_name, "sum")
  for (time in c("6hr", "24hr")) {
    treated <- pick(colnames(matrix), paste0("_", time, "$"))
    control <- pick(colnames(matrix), "_Mock$")
    add("GSE233003", paste0("GSE233003_IFNB_", sub("hr", "h", time)),
        "JAK-STAT", matrix, treated, control, "counts",
        sub("^(R[123])_.*", "\\1", c(control, treated)))
  }

  matrix <- read_eset_matrix("GSE46911", "GPL96")
  time_specs <- c("1h" = "1Hr", "6h" = "6Hrs", "24h" = "24Hrs",
                  "2d" = "2days", "3d" = "3days")
  for (time_id in names(time_specs)) {
    time <- time_specs[[time_id]]
    treated <- pick(colnames(matrix), paste0("AS[+]IFNa2b_", time))
    control <- pick(colnames(matrix), paste0("AS_", time))
    block <- ifelse(grepl("ND140", c(control, treated)), "ND140", "A")
    add("GSE46911", paste0("GSE46911_IFNA_", time_id), "JAK-STAT", matrix,
        treated, control, "normalized", block)
  }

  path <- list.files(workbook_dir, pattern = "^GSE142322_.*[.]csv$", full.names = TRUE)
  table <- utils::read.csv(path, skip = 1, check.names = FALSE)
  matrix <- collapse_matrix(as.matrix(table[-1]), table[[1]], "mean")
  for (time in c("8h", "48h")) {
    add("GSE142322", paste0("GSE142322_VEGFA_", time), "VEGF", matrix,
        pick(colnames(matrix), paste0("DMSO[+]VEGFA ", time, "$")),
        pick(colnames(matrix), paste0("DMSO ", time, "$")), "normalized")
  }

  missing <- setdiff(definitions$contrast_id, names(results))
  unexpected <- setdiff(names(results), definitions$contrast_id)
  if (length(missing) || length(unexpected)) {
    stop(
      "External contrast mismatch. Missing: ", paste(missing, collapse = ", "),
      "; unexpected: ", paste(unexpected, collapse = ", ")
    )
  }
  results[definitions$contrast_id]
}

message("Building archived OmniPath network")
network <- build_network()
saveRDS(network, file.path(output_dir, "omnipath_network.rds"), version = 3)

memberships <- utils::read.csv(
  file.path(root, "data_manifest", "pathway_membership.csv"),
  check.names = FALSE
)
pathways <- lapply(split(clean_symbol(memberships$gene), memberships$pathway_class), unique)
pathways <- lapply(pathways, function(genes) genes[!is.na(genes)])
saveRDS(pathways, file.path(output_dir, "pathway_gene_sets.rds"), version = 3)

message("Preparing 93 development contrasts")
development <- c(
  prepare_geo_development(),
  prepare_gse19182(),
  prepare_gse97979(),
  prepare_holland()
)
benchmark <- utils::read.csv(
  file.path(root, "data_manifest", "development_benchmark.csv"),
  check.names = FALSE
)
eligible <- benchmark$contrast_id[as.logical(benchmark$primary_label_eligible)]
development <- setNames(
  development,
  vapply(development, function(item) item$contrast_id, character(1))
)
if (!setequal(names(development), eligible)) {
  stop("Prepared development contrasts do not match the frozen benchmark manifest")
}
development <- development[eligible]
saveRDS(development, file.path(output_dir, "development_inputs.rds"), version = 3)

message("Preparing 56 external contrasts")
external <- prepare_external()
saveRDS(external, file.path(output_dir, "external_inputs.rds"), version = 3)

summary <- data.frame(
  item = c(
    "development_contrasts", "development_studies",
    "external_contrasts", "external_studies",
    "pathway_classes", "network_genes", "network_edges"
  ),
  value = c(
    length(development),
    length(unique(vapply(development, function(item) item$study_id, character(1)))),
    length(external),
    length(unique(vapply(external, function(item) item$study_id, character(1)))),
    length(pathways), length(network$network_genes), nrow(network$edges)
  )
)
utils::write.csv(
  summary, file.path(output_dir, "preprocessing_summary.csv"), row.names = FALSE
)
message("Preprocessing completed: ", output_dir)
