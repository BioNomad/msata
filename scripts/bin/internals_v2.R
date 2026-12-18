# Comparison Helpers -------

#' Pairwise Fisher's Exact Test from a Named Gene Set List
#'
#' Computes pairwise Fisher's exact tests for all unique combinations of gene
#' sets in a named list. Returns odds ratios, confidence intervals, and p-values.
#'
#' @param gene_set_list Named list of character vectors, where each element is a
#'   gene set (e.g. \code{list(SetA = c("GENE1","GENE2"), SetB = c("GENE2","GENE3"))}).
#' @param universe Character vector of all background genes (the full gene universe).
#' @param alternative Direction of the alternative hypothesis passed to
#'   \code{\link[stats]{fisher.test}}. Default \code{"greater"}.
#'
#' @return A tibble with one row per unique pair of gene sets and columns:
#'   \code{set1}, \code{set2}, \code{odds_ratio}, \code{ci_low}, \code{ci_high},
#'   \code{p_value}.
#'
#' @examples
#' \dontrun{
#' gene_sets <- list(
#'   ASD_genes   = c("SHANK3", "NRXN1", "SCN1A"),
#'   GWAS_hits   = c("SHANK3", "CHD8", "DYRK1A"),
#'   DEG_up      = c("NRXN1", "CHD8", "FOXP1")
#' )
#' universe <- unique(unlist(gene_sets))  # or a full background gene list
#'
#' fisher_from_list(gene_sets, universe)
#' }
fisher_from_list <- function(gene_set_list, universe, alternative = "greater") {
  
  calculate_fisher <- function(set1, set2, universe) {
    a <- length(intersect(set1, set2))
    b <- length(set1) - a
    c <- length(set2) - a
    d <- length(universe) - length(union(set1, set2))
    
    contingency_table <- matrix(c(a, b, c, d), nrow = 2)
    
    fisher_result <- fisher.test(contingency_table, alternative = alternative)
    
    list(
      odds_ratio = fisher_result$estimate,
      ci_low     = fisher_result$conf.int[1],
      ci_high    = fisher_result$conf.int[2],
      p_value    = fisher_result$p.value
    )
  }
  
  gene_set_tibble <- tibble(
    set_name = names(gene_set_list),
    genes = gene_set_list
  )
  
  results_df <- gene_set_tibble |>
    expand_grid(set1 = set_name, set2 = set_name) |>
    filter(set1 < set2) |>
    rowwise() |>
    mutate(
      fisher_result = list(calculate_fisher(
        gene_set_list[[set1]], gene_set_list[[set2]], universe
      )),
      odds_ratio = fisher_result$odds_ratio,
      p_value    = fisher_result$p_value,
      ci_low     = fisher_result$ci_low,
      ci_high    = fisher_result$ci_high
    ) |>
    dplyr::select(set1, set2, odds_ratio, ci_low, ci_high, p_value) |>
    unnest(c(odds_ratio, ci_low, ci_high, p_value)) |>
    distinct()
  
  return(results_df)
}


#' Pairwise Set Overlaps (Overlap Coefficient and Jaccard Index)
#'
#' For every unique pair of named character vectors in \code{sets}, computes the
#' number of shared elements, the overlap coefficient
#' (\code{|A ∩ B| / min(|A|, |B|)}), the Jaccard index
#' (\code{|A ∩ B| / |A ∪ B|}), and a comma-separated string of the shared
#' elements themselves.
#'
#' @param sets Named list of unique character vectors to compare pairwise.
#'   All elements must be atomic (not lists) and contain no duplicates.
#'
#' @return A data frame with one row per unique pair and columns:
#'   \code{source}, \code{target}, \code{num_shared}, \code{overlap},
#'   \code{jaccard}, \code{shared_terms}.
#'
#' @examples
#' \dontrun{
#' sets <- list(
#'   cortex = c("SHANK3", "NRXN1", "SCN1A"),
#'   cerebellum = c("SHANK3", "CHD8", "NRXN1")
#' )
#' get_pairwise_overlaps(sets)
#' }
get_pairwise_overlaps <- function(sets) {
  sets_are_vectors <- vapply(sets, is.vector, logical(1))
  if (any(!sets_are_vectors)) stop("Sets must be vectors")
  sets_are_atomic <- vapply(sets, is.atomic, logical(1))
  if (any(!sets_are_atomic)) stop("Sets must be atomic vectors, i.e. not lists")
  sets <- lapply(sets, as.character)
  is_unique <- function(x) length(unique(x)) == length(x)
  sets_are_unique <- vapply(sets, is_unique, logical(1))
  if (any(!sets_are_unique)) stop("Sets must be unique, i.e. no duplicated elements")
  
  n_sets      <- length(sets)
  set_names   <- names(sets)
  n_overlaps  <- choose(n = n_sets, k = 2)
  
  vec_name1        <- character(length = n_overlaps)
  vec_name2        <- character(length = n_overlaps)
  vec_num_shared   <- integer(length = n_overlaps)
  vec_overlap      <- numeric(length = n_overlaps)
  vec_jaccard      <- numeric(length = n_overlaps)
  vec_shared_terms <- character(length = n_overlaps)
  overlaps_index   <- 1
  
  for (i in seq_len(n_sets - 1)) {
    name1 <- set_names[i]
    set1  <- sets[[i]]
    for (j in seq(i + 1, n_sets)) {
      name2 <- set_names[j]
      set2  <- sets[[j]]
      
      shared_terms  <- paste(Reduce(intersect, list(set1, set2)), collapse = ",")
      set_intersect <- set1[match(set2, set1, 0L)]
      set_union     <- .Internal(unique(c(set1, set2), incomparables = FALSE,
                                        fromLast = FALSE, nmax = NA))
      num_shared    <- length(set_intersect)
      overlap       <- num_shared / min(length(set1), length(set2))
      jaccard       <- num_shared / length(set_union)
      
      vec_name1[overlaps_index]        <- name1
      vec_name2[overlaps_index]        <- name2
      vec_num_shared[overlaps_index]   <- num_shared
      vec_overlap[overlaps_index]      <- overlap
      vec_jaccard[overlaps_index]      <- jaccard
      vec_shared_terms[overlaps_index] <- shared_terms
      
      overlaps_index <- overlaps_index + 1
    }
  }
  
  data.frame(
    source       = vec_name1,
    target       = vec_name2,
    num_shared   = vec_num_shared,
    overlap      = vec_overlap,
    jaccard      = vec_jaccard,
    shared_terms = vec_shared_terms,
    stringsAsFactors = FALSE
  )
}


# Deconvolution Helpers ----------

#' Batch-Correct a SummarizedExperiment with ComBat
#'
#' Applies \code{sva::ComBat} to the \code{"exp"} assay of a
#' \code{SummarizedExperiment} and writes the corrected (non-negative shifted)
#' values back into the same assay slot.
#'
#' @param se A \code{SummarizedExperiment} with an assay named \code{"exp"}.
#' @param batch_var Column name in \code{colData(se)} that identifies the batch
#'   (e.g. \code{"study"}). Default \code{"study"}.
#'
#' @return The input \code{se} with the \code{"exp"} assay replaced by
#'   ComBat-corrected values, shifted so the minimum is ≥ 0.
#'
#' @examples
#' \dontrun{
#' se_corrected <- combat_correct_se(se, batch_var = "study")
#' }
combat_correct_se <- function(se, batch_var = "study") {
  corrected <- sva::ComBat(
    dat   = as.matrix(SummarizedExperiment::assay(se, "exp")),
    batch = SummarizedExperiment::colData(se)[[batch_var]]
  )
  
  SummarizedExperiment::assay(se, "exp") <- abs(min(corrected)) + corrected
  se
}


#' Median Log2 Expression of Cell-Type Marker Genes per Sample
#'
#' For each cell type in \code{gene_to_celltype}, computes the per-sample
#' median log2 expression across that cell type's marker genes. Adds a
#' \code{"log"} assay if absent. Useful as a lightweight deconvolution proxy.
#'
#' @param se A \code{SummarizedExperiment}. Row names must be gene symbols or
#'   match \code{gene_to_celltype$gene_name}.
#' @param assay Name of the raw counts assay used to derive log values.
#'   Default \code{"counts"}.
#' @param gene_to_celltype A data frame with columns \code{gene_name} and
#'   \code{cell}, mapping each marker gene to its cell type.
#' @param cell_types Character vector of cell types to score. If \code{NULL}
#'   (default) all unique values of \code{gene_to_celltype$cell} are used.
#' @param overlap_fn Reserved for future use; currently unused. Default \code{NULL}.
#'
#' @return A tibble with one row per sample (\code{.sample}) and one numeric
#'   column per cell type (lowercased) containing the median log2 expression
#'   of that cell type's marker genes.
#'
#' @examples
#' \dontrun{
#' scores <- median_marker_genes(
#'   se             = my_se,
#'   gene_to_celltype = marker_tbl,   # cols: gene_name, cell
#'   cell_types     = c("Neuron", "Astrocyte", "Microglia")
#' )
#' }
median_marker_genes <- function(se,
                                assay = "counts",
                                gene_to_celltype,
                                cell_types = NULL,
                                overlap_fn = NULL) {
  
  if (!"log" %in% SummarizedExperiment::assayNames(se)) {
    SummarizedExperiment::assay(se, "log") <-
      log2(SummarizedExperiment::assay(se, assay) + 1)
  }
  
  if (is.null(cell_types)) {
    cell_types <- unique(gene_to_celltype$cell)
  }
  
  available_genes <- rownames(se)
  
  marker_genes <- gene_to_celltype |>
    dplyr::filter(cell %in% cell_types) |>
    dplyr::filter(gene_name %in% available_genes) |>
    (\(df) split(df$gene_name, df$cell))()
  
  cell_type_cols <- purrr::map(
    stats::setNames(cell_types, cell_types),
    \(ct) if (!is.null(marker_genes[[ct]])) marker_genes[[ct]] else character(0)
  )
  
  se[unlist(cell_type_cols) |> unique(), ] |>
    pivot_se() |>
    dplyr::group_by(.sample) |>
    dplyr::reframe(
      dplyr::across(dplyr::everything(), .names = "{.col}"),
      !!!purrr::imap(cell_type_cols, \(genes, ct) {
        rlang::expr(median(log[.feature %in% !!genes], na.rm = TRUE))
      })
    ) |>
    dplyr::distinct(.sample, !!!rlang::syms(names(cell_type_cols))) |>
    dplyr::rename_with(tolower, dplyr::all_of(names(cell_type_cols)))
}


# DEG Helpers ---------------

#' Run Differential Expression with limma (trend or voom)
#'
#' Fits a limma linear model on a \code{SummarizedExperiment}, optionally
#' filtering to a single study/tissue, applying subset filters, and either using
#' pre-specified contrasts or extracting all non-intercept coefficients.
#'
#' @param se A \code{SummarizedExperiment}.
#' @param formula A model formula (e.g. \code{~ diagnosis + age + sex}).
#' @param levels Named character vector setting factor levels for the primary
#'   variable (first term on the RHS).
#' @param abundance_col Assay slot containing expression values. Default
#'   \code{"counts"}.
#' @param study Optional string; if provided, only samples whose \code{study}
#'   column matches via \code{grepl} are retained.
#' @param subset_filters Optional list of filter specs, each a list with \code{col}
#'   (colData column) and \code{pattern} (regex) used to subset samples.
#' @param method One of \code{"trend"} (limma-trend) or \code{"voom"}
#'   (limma-voom). Default \code{"trend"}.
#' @param contrasts Optional character vector of contrast strings passed to
#'   \code{limma::makeContrasts}. If \code{NULL}, all non-intercept coefficients
#'   are returned.
#' @param robust Logical; whether to use robust eBayes. Default \code{TRUE}.
#' @param log_trans Logical; log2-transform the matrix before fitting. Default
#'   \code{FALSE}.
#' @param minimum_counts Minimum count threshold for \code{identify_abundant}.
#'   Pass \code{NULL} to skip filtering.
#' @param minimum_proportion Minimum proportion threshold for
#'   \code{identify_abundant}. Pass \code{NULL} to skip filtering.
#'
#' @return A tibble of limma \code{topTable} results joined with row metadata,
#'   filtered to rows whose \code{contrast} column contains the primary variable
#'   name. Columns include \code{feature}, \code{logFC}, \code{AveExpr},
#'   \code{t}, \code{P.Value}, \code{adj.P.Val}, \code{B}, \code{contrast},
#'   \code{method}, plus any columns from \code{pivot_transcript()}.
#'
#' @examples
#' \dontrun{
#' res <- run_limma(
#'   se              = my_se,
#'   formula         = ~ diagnosis + age + sex,
#'   levels          = c("TD", "ASD"),
#'   study           = "GSE12345",
#'   method          = "voom",
#'   minimum_counts  = 10,
#'   minimum_proportion = 0.2
#' )
#' }
run_limma <- function(
    se,
    formula,
    levels,
    abundance_col = "counts",
    study = NULL,
    subset_filters = list(),
    method = c("trend", "voom"),
    contrasts = NULL,
    robust = TRUE,
    log_trans = FALSE,
    minimum_counts = NULL,
    minimum_proportion = NULL
) {
  message("Study: ", study)
  method <- match.arg(method)
  
  if (!is.null(study)) {
    se <- se[, grepl(study, se$study)]
  }
  
  for (flt in subset_filters) {
    se <- se[, grepl(flt$pattern, colData(se)[[flt$col]])]
  }
  
  if (!is.null(levels)) {
    se[[(all.vars(formula)[1])]] <- factor(
      se[[(all.vars(formula)[1])]],
      levels = levels
    )
  }
  message("Tissue: ", unique(se$tissue))
  
  if (!is.null(minimum_counts) & !is.null(minimum_proportion)) {
    se <- se |>
      identify_abundant(
        minimum_counts     = minimum_counts,
        minimum_proportion = minimum_proportion
      ) |>
      keep_abundant()
  }
  
  mat <- SummarizedExperiment::assay(se, abundance_col)
  if (!is.matrix(mat)) mat <- as.matrix(mat)
  if (any(is.na(mat))) mat <- na.omit(mat)
  
  message(paste(dim(mat), collapse = ","))
  
  if (min(mat) < 0) {
    mat <- mat + abs(min(mat, na.rm = TRUE))
  }
  
  if (log_trans) {
    mat <- log2(mat + 1)
  }
  
  df     <- as.data.frame(SummarizedExperiment::colData(se))
  message(unique(df$diagnosis))
  design <- stats::model.matrix(formula, data = df)
  message(unique(df$diagnosis))
  
  if (method == "voom") {
    message("Running limma-voom...")
    v   <- limma::voom(mat, design, plot = FALSE)
    fit <- limma::lmFit(v, design)
  } else {
    message("Running limma-trend...")
    fit <- limma::lmFit(mat, design)
  }
  
  fit <- limma::eBayes(fit, trend = (method == "trend"), robust = robust)
  
  results <- list()
  if (!is.null(contrasts)) {
    cm   <- limma::makeContrasts(contrasts = contrasts, levels = design)
    fit2 <- limma::contrasts.fit(fit, cm)
    fit2 <- limma::eBayes(fit2, trend = (method == "trend"), robust = robust)
    for (i in seq_len(ncol(cm))) {
      tb           <- limma::topTable(fit2, coef = i, number = Inf, sort.by = "none")
      tb$contrast  <- colnames(cm)[i]
      results[[i]] <- tb
    }
  } else {
    coef_idx <- setdiff(seq_len(ncol(design)), which(colnames(design) == "(Intercept)"))
    for (k in coef_idx) {
      tb                          <- limma::topTable(fit, coef = k, number = Inf, sort.by = "none")
      tb$contrast                 <- colnames(design)[k]
      results[[length(results) + 1]] <- tb
    }
  }
  
  out <- dplyr::bind_rows(results) |>
    tibble::rownames_to_column("feature") |>
    dplyr::mutate(
      feature = gsub("\\.\\.\\..*", "", feature),
      method  = paste0("limma_", method)
    ) |>
    dplyr::left_join(
      se |> tidybulk::pivot_transcript(),
      by = c("feature" = ".feature")
    ) |>
    dplyr::filter(grepl(all.vars(formula)[1], contrast)) |>
    tibble::as_tibble()
  
  return(out)
}


#' Run Differential Expression with tidybulk
#'
#' A convenience wrapper around tidybulk's \code{test_differential_abundance}
#' that handles study subsetting, sample filtering, factor-level setting, and
#' result annotation in one call.
#'
#' @param se A \code{SummarizedExperiment}.
#' @param study String matching the \code{study} column via \code{grepl} to
#'   subset samples.
#' @param subset_filters Optional list of filter specs (each with \code{col}
#'   and \code{pattern}) for additional \code{colData} subsetting.
#' @param design Model formula passed to \code{test_differential_abundance}.
#'   Default \code{~ diagnosis}.
#' @param diagnosis_levels Character vector of factor levels for the
#'   \code{diagnosis} column. Default \code{c("TD", "ASD")}.
#' @param method DE method string accepted by tidybulk. Default
#'   \code{"limma_voom"}.
#' @param fdr_cutoff Numeric FDR cutoff (retained for downstream use; not
#'   applied inside the function). Default \code{0.1}.
#' @param row_id Name of the column created from \code{rownames_to_column}.
#'   Default \code{"tx"}.
#' @param minimum_counts Passed to \code{identify_abundant}. Default \code{10}.
#' @param minimum_proportion Passed to \code{identify_abundant}. Default
#'   \code{0.2}.
#'
#' @return A data frame of DE results joined with \code{rowData(se)}, with an
#'   added \code{direction} column (\code{"Up"} / \code{"Down"}).
#'
#' @examples
#' \dontrun{
#' deg <- run_differential_expression(
#'   se    = my_se,
#'   study = "GSE12345",
#'   design = ~ diagnosis + age + sex,
#'   diagnosis_levels = c("TD", "ASD")
#' )
#' }
run_differential_expression <- function(se,
                                        study,
                                        subset_filters = list(),
                                        design = ~ diagnosis,
                                        diagnosis_levels = c("TD", "ASD"),
                                        method = "limma_voom",
                                        fdr_cutoff = 0.1,
                                        row_id = "tx",
                                        minimum_counts = 10,
                                        minimum_proportion = 0.2) {
  se_sub <- se[, grepl(study, se$study)]
  
  for (flt in subset_filters) {
    se_sub <- se_sub[, grepl(flt$pattern, colData(se_sub)[[flt$col]])]
  }
  
  if ("diagnosis" %in% colnames(colData(se_sub))) {
    se_sub$diagnosis <- factor(se_sub$diagnosis, levels = diagnosis_levels)
  }
  
  deg <- se_sub |>
    identify_abundant(
      minimum_counts     = minimum_counts,
      minimum_proportion = minimum_proportion
    ) |>
    keep_abundant() |>
    test_differential_abundance(design, method = method, action = "get") |>
    as.data.frame() |>
    rownames_to_column(row_id) |>
    inner_join(
      rowData(se) |> as.data.frame(),
      by = row_id
    ) |>
    mutate(direction = ifelse(logFC > 0, "Up", "Down"))
  
  return(deg)
}


#' Isoform Switching Analysis with satuRn
#'
#' Tests differential transcript usage (DTU) using satuRn. Handles
#' transcript-to-gene mapping, low-expression filtering, single-isoform gene
#' removal, model fitting, and contrast testing in a single call.
#'
#' @param se A \code{SummarizedExperiment} at the transcript level.
#' @param counts_assay Name of the counts assay in \code{se}. Default
#'   \code{"counts"}.
#' @param tx2gene_gtf Path to a GTF file for building the transcript-to-gene
#'   map. Provide either this or \code{tx2gene_df}.
#' @param tx2gene_df A data frame with columns \code{isoform_id} and
#'   \code{gene_id}. Alternative to \code{tx2gene_gtf}.
#' @param formula A model formula (e.g. \code{~ diagnosis + age + sex}).
#' @param contrast_var Name of the colData column being tested (e.g.
#'   \code{"diagnosis"}).
#' @param contrast_level The non-reference level of \code{contrast_var} (e.g.
#'   \code{"ASD"}).
#' @param ref Reference level of \code{contrast_var}. Default \code{"TD"}.
#' @param min_count Minimum count per feature for \code{edgeR::filterByExpr}.
#'   Default \code{0}.
#' @param min_total_count Minimum total count for \code{edgeR::filterByExpr}.
#'   Default \code{0}.
#' @param parallel Logical; run satuRn in parallel. Default \code{FALSE}.
#' @param verbose Logical; print progress messages. Default \code{TRUE}.
#'
#' @return A list with elements:
#'   \describe{
#'     \item{\code{sumExp}}{The fitted satuRn \code{SummarizedExperiment}.}
#'     \item{\code{results}}{Data frame of DTU results joined with \code{rowData(se)}.}
#'     \item{\code{tx2gene}}{Filtered transcript-to-gene mapping.}
#'     \item{\code{contrast}}{The coefficient name tested.}
#'   }
#'
#' @examples
#' \dontrun{
#' dtu <- run_isoform_switching_satuRn(
#'   se             = isoform_se,
#'   tx2gene_df     = tx2gene,
#'   formula        = ~ diagnosis + age + sex,
#'   contrast_var   = "diagnosis",
#'   contrast_level = "ASD"
#' )
#' dtu$results |> filter(empirical_FDR < 0.05)
#' }
run_isoform_switching_satuRn <- function(
    se,
    counts_assay   = "counts",
    tx2gene_gtf    = NULL,
    tx2gene_df     = NULL,
    formula        = NULL,
    contrast_var   = NULL,
    contrast_level = NULL,
    ref            = "TD",
    min_count      = 0,
    min_total_count = 0,
    parallel       = FALSE,
    verbose        = TRUE
) {
  stopifnot("SummarizedExperiment" %in% class(se))
  if (is.null(formula))        stop("You must provide a model formula (e.g. ~ diagnosis + age + sex).")
  if (is.null(contrast_var))   stop("You must provide contrast_var (e.g. 'diagnosis').")
  if (is.null(contrast_level)) stop("You must provide contrast_level (e.g. 'ASD').")
  if (is.null(tx2gene_df) & is.null(tx2gene_gtf))
    stop("Provide either tx2gene_df or tx2gene_gtf to map transcripts to genes.")
  
  counts <- SummarizedExperiment::assay(se, counts_assay)
  meta   <- as.data.frame(SummarizedExperiment::colData(se))
  
  if (!contrast_var %in% names(meta))
    stop("contrast_var '", contrast_var, "' not found in colData(se).")
  
  meta[[contrast_var]] <- factor(meta[[contrast_var]])
  
  if (ref %in% levels(meta[[contrast_var]])) {
    meta[[contrast_var]] <- relevel(meta[[contrast_var]], ref = ref)
  } else {
    stop("Expected reference level 'TD' not found in ", contrast_var, " levels.")
  }
  
  if (!is.null(tx2gene_gtf)) {
    if (verbose) message("Extracting tx→gene mapping from GTF...")
    suppressPackageStartupMessages(library(GenomicFeatures))
    txdb    <- txdbmaker::makeTxDbFromGFF(tx2gene_gtf)
    gtf_tx  <- GenomicFeatures::transcripts(txdb, columns = c("transcript_id", "gene_id"))
    tx2gene <- as.data.frame(gtf_tx)[, c("transcript_id", "gene_id")]
    colnames(tx2gene) <- c("isoform_id", "gene_id")
  } else {
    tx2gene <- tx2gene_df
    colnames(tx2gene) <- c("isoform_id", "gene_id")
  }
  
  rownames(tx2gene) <- tx2gene$isoform_id
  tx2gene <- tx2gene[tx2gene$isoform_id %in% rownames(counts), , drop = FALSE]
  tx2gene <- tx2gene[match(rownames(counts), tx2gene$isoform_id), , drop = FALSE]
  
  suppressPackageStartupMessages(library(dplyr))
  tx2gene <- tx2gene |> group_by(gene_id) |> filter(n() > 1) |> ungroup()
  counts  <- counts[rownames(counts) %in% tx2gene$isoform_id, , drop = FALSE]
  tx2gene <- tx2gene[match(rownames(counts), tx2gene$isoform_id), , drop = FALSE]
  
  if (verbose) message("Remaining transcripts: ", nrow(tx2gene),
                       " across ", dplyr::n_distinct(tx2gene$gene_id), " genes.")
  
  suppressPackageStartupMessages(library(edgeR))
  filt    <- edgeR::filterByExpr(counts, min.count = min_count, min.total.count = min_total_count)
  counts  <- counts[filt, , drop = FALSE]
  tx2gene <- tx2gene[filt, , drop = FALSE]
  
  tx2gene <- tx2gene |> group_by(gene_id) |> filter(n() > 1) |> ungroup()
  counts  <- counts[rownames(counts) %in% tx2gene$isoform_id, , drop = FALSE]
  tx2gene <- tx2gene[match(rownames(counts), tx2gene$isoform_id), , drop = FALSE]
  
  if (verbose) message("After filtering: ", nrow(tx2gene), " transcripts remain.")
  
  suppressPackageStartupMessages(library(SummarizedExperiment))
  sumExp <- SummarizedExperiment(
    assays  = list(counts = counts),
    colData = meta,
    rowData = tx2gene
  )
  metadata(sumExp)$formula <- formula
  
  suppressPackageStartupMessages(library(satuRn))
  if (verbose) message("Fitting satuRn DTU models...")
  sumExp <- satuRn::fitDTU(object = sumExp, formula = formula, parallel = parallel, verbose = verbose)
  
  design     <- model.matrix(formula, data = meta)
  coef_names <- colnames(design)
  
  coef_to_test <- make.names(paste0(contrast_var, contrast_level))
  
  if (!(coef_to_test %in% coef_names)) {
    stop(
      "Requested contrast not found.\n",
      "Wanted coefficient: ", coef_to_test, "\n",
      "Available coefficients include: ",
      paste(head(coef_names, 30), collapse = ", "),
      if (length(coef_names) > 30) " ..."
    )
  }
  
  L <- matrix(0, nrow = length(coef_names), ncol = 1,
              dimnames = list(coef_names, coef_to_test))
  L[coef_to_test, 1] <- 1
  
  if (verbose) message("Testing DTU contrast: ", coef_to_test)
  sumExp <- satuRn::testDTU(
    object    = sumExp,
    contrasts = L,
    diagplot1 = TRUE,
    diagplot2 = TRUE,
    sort      = TRUE
  )
  
  result_name <- paste0("fitDTUResult_", coef_to_test)
  rd          <- SummarizedExperiment::rowData(sumExp)
  
  if (!result_name %in% names(rd)) {
    stop("Expected result column '", result_name, "' not present in rowData(sumExp).")
  }
  
  res          <- as.data.frame(rd[[result_name]])
  res$isoform_id <- rownames(res)
  
  se_rd  <- rowData(se) |> as.data.frame()
  tx_col <- intersect(c("transcript_id", "tx", "isoform_id"), colnames(se_rd))
  if (length(tx_col) == 0) {
    warning("Could not find transcript id column in rowData(se); skipping annotation join.")
  } else {
    res <- dplyr::left_join(res, se_rd, by = setNames(tx_col[1], "isoform_id"))
  }
  
  if (verbose) message("DTU completed successfully.")
  
  return(list(
    sumExp  = sumExp,
    results = res,
    tx2gene = tx2gene,
    contrast = coef_to_test
  ))
}


#' Isoform Switching Analysis with IsoformSwitchAnalyzeR
#'
#' Wraps \code{IsoformSwitchAnalyzeR::isoformSwitchAnalysisPart1} to import
#' transcript-level count data and run Part 1 of the isoform switch pipeline,
#' including statistical testing and sequence extraction.
#'
#' @param se A \code{SummarizedExperiment} at the transcript level.
#' @param assay Name of the counts assay. Default \code{"counts"}.
#' @param condition_col Name of the \code{colData} column used as the condition
#'   variable (e.g. \code{"diagnosis"}).
#' @param covariates Optional character vector of additional \code{colData}
#'   columns to include in the design matrix. Default \code{NULL}.
#' @param condition_levels Optional character vector of factor levels for
#'   \code{condition_col}. Default \code{NULL} (uses default factor ordering).
#' @param gtf_path Path to a GTF annotation file.
#' @param genome A \code{BSgenome} object. Default
#'   \code{BSgenome.Hsapiens.UCSC.hg38}.
#' @param verbose Logical; print progress messages. Default \code{TRUE}.
#' @param ignoreAfterPeriod Logical; strip version suffixes from transcript IDs
#'   (e.g. \code{ENST00000123.4} → \code{ENST00000123}). Default \code{TRUE}.
#'
#' @return A \code{switchAnalyzeRlist} object from Part 1 analysis.
#'
#' @examples
#' \dontrun{
#' switch_res <- run_isoform_switching(
#'   se            = isoform_se,
#'   condition_col = "diagnosis",
#'   condition_levels = c("TD", "ASD"),
#'   gtf_path      = "path/to/gencode.v38.gtf"
#' )
#' }
run_isoform_switching <- function(
    se,
    assay = "counts",
    condition_col,
    covariates = NULL,
    condition_levels = NULL,
    gtf_path,
    genome = BSgenome.Hsapiens.UCSC.hg38::BSgenome.Hsapiens.UCSC.hg38,
    verbose = TRUE,
    ignoreAfterPeriod = TRUE
) {
  suppressPackageStartupMessages({
    library(IsoformSwitchAnalyzeR)
    library(rtracklayer)
    library(GenomicFeatures)
    library(tidyverse)
    library(edgeR)
    library(limma)
  })
  
  counts <- assay(se, assay)
  meta   <- colData(se) |> as.data.frame()
  
  meta <- meta |> filter(!is.na(.data[[condition_col]]))
  
  if (!is.null(condition_levels)) {
    meta[[condition_col]] <- factor(meta[[condition_col]], levels = condition_levels)
  }
  
  meta$condition <- meta[[condition_col]]
  meta$sampleID  <- rownames(meta)
  
  if (is.null(covariates)) {
    meta <- meta |> dplyr::select(sampleID, condition)
  } else {
    meta <- meta |> dplyr::select(all_of(c("sampleID", "condition", covariates)))
  }
  
  counts <- counts[, rownames(meta)]
  
  if (verbose) message("Creating IsoformSwitchAnalyzeR SwitchList...")
  
  switch_list <- importRdata(
    isoformCountMatrix   = counts,
    designMatrix         = meta,
    isoformExonAnnoation = gtf_path,
    ignoreAfterPeriod    = ignoreAfterPeriod,
    showProgress         = verbose
  )
  
  if (verbose) message("Running isoform switch analysis (Part 1)...")
  
  isoformSwitchAnalysisPart1(
    switchAnalyzeRlist   = switch_list,
    genomeObject         = genome,
    outputSequences      = FALSE,
    prepareForWebServers = FALSE
  )
}


#' LogFC Correlation Between Study × Tissue Combinations
#'
#' Computes Pearson correlations of log-fold changes across all study × tissue
#' pairs, restricted to genes detected in every group. Joins study-level
#' metadata for downstream visualisation (e.g. annotating tissue groups).
#'
#' @param deg_df Data frame of DE results with columns \code{study},
#'   \code{tissue}, \code{gene_name}, and \code{logFC}.
#' @param meta Metadata data frame with columns \code{study}, \code{tissue},
#'   and \code{tissue_group}, used to annotate the correlation matrix.
#'
#' @return A long-format tibble of pairwise correlations with columns
#'   \code{study_1}, \code{tissue_1}, \code{study_2}, \code{tissue_2},
#'   \code{cor}, \code{tissue_group_1}, \code{tissue_group_2},
#'   \code{combo_1}, \code{combo_2}.
#'
#' @examples
#' \dontrun{
#' cor_df <- logfc_cor(deg_df = all_degs, meta = study_meta)
#' }
logfc_cor <- function(deg_df, meta) {
  gene_lst <- deg_df |>
    mutate(combo = paste(study, tissue, sep = ":")) |>
    (\(df) split(df, df$combo))() |>
    map(\(.x) .x |> pull(gene_name) |> unique())
  
  common_genes <- Reduce(intersect, gene_lst)
  print(length(common_genes))
  
  cor <- deg_df |>
    mutate(combo = paste(study, tissue, sep = ":")) |>
    filter(gene_name %in% common_genes) |>
    dplyr::select(gene_name, combo, logFC) |>
    group_by(gene_name, combo) |>
    reframe(logFC = median(logFC)) |>
    distinct() |>
    pivot_wider(names_from = "combo", values_from = "logFC") |>
    column_to_rownames("gene_name") |>
    cor()
  
  cor |>
    as.data.frame() |>
    rownames_to_column("study_1") |>
    pivot_longer(-study_1, names_to = "study_2", values_to = "cor") |>
    separate("study_1", sep = ":", into = c("study_1", "tissue_1"), remove = FALSE) |>
    separate("study_2", sep = ":", into = c("study_2", "tissue_2"), remove = FALSE) |>
    left_join(
      meta |> dplyr::rename(tissue_group_1 = tissue_group),
      by = c("study_1" = "study", "tissue_1" = "tissue")
    ) |>
    left_join(
      meta |> dplyr::rename(tissue_group_2 = tissue_group),
      by = c("study_2" = "study", "tissue_2" = "tissue")
    ) |>
    mutate(
      combo_1 = paste(study_1, tissue_1, sep = "-"),
      combo_2 = paste(study_2, tissue_2, sep = "-")
    )
}


#' Gene-Level vs Isoform-Level DEG Rank Concordance
#'
#' For a given study × tissue combination, computes per-gene DE strength
#' (default: median \code{-log10(P.Value)}) at both the gene and isoform level,
#' converts to percentile ranks, and optionally plots them against each other.
#'
#' @param gene_deg_df Data frame of gene-level DE results with columns
#'   \code{combo}, \code{gene_name}, and \code{P.Value}.
#' @param isoform_deg_df Data frame of isoform-level DE results with the same
#'   column structure.
#' @param combo String identifying the study × tissue combination to analyse
#'   (must match values in the \code{combo} column of both data frames).
#' @param strength_fun Function that maps a vector of p-values to a scalar
#'   strength score per gene. Default: \code{median(-log10(p + 1e-10))}.
#' @param plot Logical; produce a scatter plot of gene vs isoform ranks.
#'   Default \code{TRUE}.
#'
#' @return A tibble with columns \code{gene_name}, \code{rank_gene}, and
#'   \code{rank_iso} (all in [0, 1]).
#'
#' @examples
#' \dontrun{
#' conc <- gene_isoform_concord(
#'   gene_deg_df    = gene_degs,
#'   isoform_deg_df = iso_degs,
#'   combo          = "GSE12345:cortex"
#' )
#' }
gene_isoform_concord <- function(
    gene_deg_df,
    isoform_deg_df,
    combo,
    strength_fun = function(p) median(-log10(p + 1e-10), na.rm = TRUE),
    plot = TRUE
) {
  library(dplyr)
  library(ggplot2)
  
  x <- gene_deg_df |>
    filter(combo == !!combo) |>
    group_by(gene_name) |>
    summarise(strength = strength_fun(P.Value), .groups = "drop") |>
    mutate(type = "Gene", rank_gene = percent_rank(strength))
  
  y <- isoform_deg_df |>
    filter(combo == !!combo) |>
    group_by(gene_name) |>
    summarise(strength = strength_fun(P.Value), .groups = "drop") |>
    mutate(type = "Isoform", rank_iso = percent_rank(strength))
  
  z <- inner_join(
    x |> dplyr::select(gene_name, rank_gene),
    y |> dplyr::select(gene_name, rank_iso),
    by = "gene_name"
  )
  
  if (plot) {
    p <- ggplot(z, aes(x = rank_gene, y = rank_iso)) +
      geom_point(alpha = 0.7, color = "#4A90E2") +
      geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey50") +
      geom_vline(xintercept = 0.5, linetype = "dashed", color = "grey50") +
      labs(
        x     = "Gene-level DEG rank (percentile)",
        y     = "Isoform-level DEG rank (percentile)",
        title = paste0("Gene vs Isoform DEG Concordance: ", combo)
      ) +
      theme_minimal(base_size = 14)
    print(p)
  }
  
  return(z)
}


#' Transcription Factor Activity with Viper + DoRothEA
#'
#' Converts a DE result data frame into a gene-level signed statistic and runs
#' \code{viper::msviper} using DoRothEA regulons. Returns a tidy table of TF
#' activity scores.
#'
#' @param deg_df Data frame of DE results. Must contain \code{gene_name} and
#'   either \code{P.Value} + \code{logFC} (single-study) or \code{pooled_p} +
#'   \code{pooled_logFC} (meta-analysis).
#' @param lvls Character vector of DoRothEA confidence levels to include.
#'   Default \code{c("A","B","C","D")}.
#' @param meta_analysis Logical; if \code{TRUE} use \code{pooled_p} and
#'   \code{pooled_logFC} columns instead of \code{P.Value} and \code{logFC}.
#'   Default \code{FALSE}.
#'
#' @return A tibble with one row per transcription factor and columns including
#'   \code{tf}, \code{size}, \code{nes}, \code{p_value}, \code{fdr},
#'   and \code{ledge_genes_full}.
#'
#' @examples
#' \dontrun{
#' tf_activity <- get_viper(deg_df = cortex_deg, lvls = c("A", "B"))
#' tf_activity |> filter(fdr < 0.05) |> arrange(desc(abs(nes)))
#' }
get_viper <- function(
    deg_df,
    lvls = c("A", "B", "C", "D"),
    meta_analysis = FALSE
) {
  library(dorothea)
  library(viper)
  
  dorothea_hs <- dorothea::dorothea_hs |> filter(confidence %in% lvls)
  viper_regulons <- df2regulon(dorothea_hs)
  
  if (meta_analysis) {
    signature       <- with(deg_df, qnorm(pooled_p / 2, lower.tail = FALSE) * sign(pooled_logFC))
    names(signature) <- deg_df$gene_name
  } else {
    signature       <- with(deg_df, qnorm(P.Value / 2, lower.tail = FALSE) * sign(logFC))
    names(signature) <- deg_df$gene_name
  }
  
  mrs <- msviper(signature, viper_regulons)
  mrs <- ledge(mrs)
  
  ledge_tbl <- mrs$ledge |>
    map(\(l) paste(l, collapse = ",")) |>
    tibble::enframe(name = "tf", value = "ledge_genes_full")
  
  summary(mrs, length(mrs$es$nes)) |>
    tibble::rownames_to_column("tf") |>
    tibble::as_tibble() |>
    janitor::clean_names() |>
    dplyr::select(-ledge, -regulon) |>
    left_join(ledge_tbl, by = "tf")
}


#' Retrieve ChIP-Atlas target genes for specified antigens
#'
#' Queries the ChIP-Atlas database to fetch transcription factor target genes
#' for one or more antigens. Results are filtered by MACS2 score and
#' experiment count before returning a tidy antigen–gene table.
#'
#' @param antigens Character vector of antigen names (e.g. transcription
#'   factors) to query. Names not present in the ChIP-Atlas index for the
#'   specified genome are silently dropped.
#' @param genome Character scalar. UCSC genome assembly identifier passed to
#'   the ChIP-Atlas API. Defaults to `"hg38"`.
#' @param distance Integer scalar. Promoter distance (kb) used to define
#'   target gene associations. Defaults to `5`.
#' @param min_macs2 Numeric scalar. Minimum average MACS2 score required to
#'   retain a target gene. Defaults to `100`.
#'
#' @return A [tibble][tibble::tibble] with two columns:
#' \describe{
#'   \item{antigen}{Character. Antigen name.}
#'   \item{gene_name}{Character. Target gene name.}
#' }
#' Antigens absent from ChIP-Atlas or returning download errors are omitted.
#' Within each antigen, only genes with an experiment count at or above the
#' median are retained.
#'
#' @examples
#' \dontrun{
#' get_chipatlas_targets(c("CTCF", "MYC"), genome = "hg38", distance = 5)
#' }
#'
#' @importFrom glue glue
#' @importFrom httr GET content
#' @importFrom jsonlite fromJSON
#' @importFrom purrr pluck keep map list_rbind
#' @importFrom readr read_tsv
#' @importFrom dplyr mutate filter group_by ungroup select
#'
#' @export
get_chipatlas_targets <- function(
    antigens,
    genome      = "hg38",
    distance    = 5,
    min_macs2   = 100
) {
  
  available <- glue::glue("https://chip-atlas.org/data/target_genes_analysis.json") |>
    httr::GET() |>
    httr::content("text") |>
    jsonlite::fromJSON() |>
    purrr::pluck(genome)
  
  antigens |>
    purrr::keep(\(a) a %in% available) |>
    purrr::map(
      \(a) tryCatch(
        glue::glue(
          "https://chip-atlas.dbcls.jp/data/{genome}/target/{a}.{distance}.tsv"
        ) |>
          readr::read_tsv(
            col_names      = c("gene_name", "experiments_n", "avg_macs2", "string_score"),
            skip           = 1,
            show_col_types = FALSE
          ) |>
          dplyr::mutate(antigen = a),
        error = \(e) NULL
      ),
      .progress = TRUE
    ) |>
    purrr::list_rbind() |>
    dplyr::filter(avg_macs2 >= min_macs2) |>
    dplyr::group_by(antigen) |>
    dplyr::filter(experiments_n >= median(experiments_n)) |>
    dplyr::ungroup() |>
    dplyr::select(antigen, gene_name)
}
#' Temporal Gene Expression Pattern Clustering with DEGreport
#'
#' Wraps \code{DEGreport::degPatterns} to cluster genes by expression profile
#' over time and returns a clean ggplot facetted by cluster.
#'
#' @param genes Character vector of gene names to cluster.
#' @param se A \code{SummarizedExperiment} containing the samples of interest.
#' @param run_se_to_gene Logical; collapse transcript-level SE to gene level
#'   before clustering. Default \code{TRUE}.
#' @param assay_slot Assay to use for clustering. Default \code{"counts"}.
#' @param time Name of the \code{colData} column representing the time axis
#'   (e.g. \code{"age_group"} or \code{"dev_stage"}).
#' @param col Name of the \code{colData} column used for grouping / colouring
#'   (e.g. \code{"diagnosis"}).
#' @param minc Minimum number of genes per cluster to retain. Default \code{30}.
#' @param plot_cols Character vector of two colours for the two groups. Default
#'   uses \code{ggpubr::get_palette("lancet", k = 2)}.
#'
#' @return A named list with elements:
#'   \describe{
#'     \item{\code{res}}{The full \code{degPatterns} output object.}
#'     \item{\code{plot}}{A \code{ggplot} facetted by gene cluster.}
#'   }
#'
#' @examples
#' \dontrun{
#' out <- run_degpatterns(
#'   genes  = sig_genes,
#'   se     = my_se,
#'   time   = "dev_stage",
#'   col    = "diagnosis"
#' )
#' out$plot
#' }
run_degpatterns <- function(
    genes,
    se,
    run_se_to_gene = TRUE,
    assay_slot = "counts",
    time,
    col = NULL,
    minc = 30,
    plot_cols = ggpubr::get_palette("lancet", k = 2)[c(2, 1)]
) {
  require(DEGreport)
  require(tidyverse)
  require(ggpubr)
  
  if (run_se_to_gene) {
    se_gene <- collapse_se_to_gene(
      se       = se[rowData(se)$gene_name %in% genes, ],
      assay_slot = assay_slot,
      gene_col = "gene_name",
      ens_col  = "gene_id"
    )
  }
  
  message("Running degPatterns")
  
  mat <- assay(se, assay_slot)
  
  if (!all(genes %in% rownames(mat))) {
    warning("Some genes not found in assay and will be dropped")
  }
  
  mat  <- mat[intersect(genes, rownames(mat)), , drop = FALSE]
  meta <- as.data.frame(colData(se))
  
  stopifnot(identical(colnames(mat), rownames(meta)))
  
  if ("title" %in% colnames(meta)) {
    meta <- meta |> dplyr::select(-title)
  }
  
  res <- degPatterns(ma = mat, metadata = meta, time = time, col = col, minc = minc, plot = FALSE)
  
  plot <- res$plot$data |>
    ggplot(aes(
      x     = .data[[time]],
      y     = value,
      color = .data[[col]]
    )) +
    geom_jitter(alpha = 0.1) +
    geom_boxplot(alpha = 0.7, outlier.shape = NA) +
    geom_line(aes(group = line_group), alpha = 0.05) +
    theme_pubr(legend = "right") +
    theme(strip.text = element_text(face = "bold.italic")) +
    scale_color_manual(values = plot_cols) +
    scale_fill_manual(values = plot_cols) +
    rotate_x_text(angle = 45) +
    facet_wrap(~ title) +
    labs(
      x     = NULL,
      y     = "Z-score of Gene Expression",
      color = col
    )
  
  return(list(res = res, plot = plot))
}


#' Random-Effects Meta-Analysis of Differential Expression Results
#'
#' Applies \code{metafor::rma} (REML by default) to pool log-fold changes across
#' studies for each gene × tissue (or other grouping) combination. Genes present
#' in fewer than \code{min_studies} studies are excluded.
#'
#' @param deg_df Data frame with columns \code{gene_name}, \code{study},
#'   \code{logFC}, and optionally \code{SE} (approximated as
#'   \code{|logFC / t|} if absent), plus any columns named in \code{group_vars}.
#'   @param feature_var Character represeneting the name of the feature
#'   column to be used in the meta-analysis
#' @param group_vars Character vector of grouping columns (beyond \code{gene_name})
#'   over which to nest. Default \code{"tissue"}.
#' @param method REML method string passed to \code{metafor::rma}. Default
#'   \code{"REML"}.
#' @param min_studies Minimum number of studies required to include a gene.
#'   Default \code{2L}.
#'
#' @return A tibble with one row per gene × group combination and columns
#'   \code{pooled_logFC}, \code{pooled_SE}, \code{pooled_z}, \code{pooled_p},
#'   \code{tau2}, \code{I2}, \code{Q}, \code{Q_p}, \code{n_studies},
#'   \code{pooled_fdr}, \code{direction}, and \code{replicated}.
#'
#' @examples
#' \dontrun{
#' meta_res <- run_meta_analysis(
#'   deg_df     = all_degs,
#'   group_vars = c("tissue"),
#'   min_studies = 3
#' )
#' meta_res |> filter(replicated) |> arrange(pooled_fdr)
#' }
run_meta_analysis <- function(
    deg_df,
    feature_var = "gene_name",
    group_vars  = "tissue",
    method      = "REML",
    min_studies = 2L
) {
  stopifnot(requireNamespace("metafor", quietly = TRUE))
  
  if (!"SE" %in% colnames(deg_df)) {
    message("SE column absent — approximating SE = logFC / t")
    deg_df <- deg_df |> dplyr::mutate(SE = abs(logFC / t))
  }
  
  deg_df |>
    dplyr::group_by(dplyr::across(dplyr::all_of(c(group_vars, feature_var)))) |>
    dplyr::filter(dplyr::n_distinct(study) >= min_studies) |>
    tidyr::nest() |>
    dplyr::mutate(
      meta = purrr::map(data, \(d) {
        tryCatch({
          fit <- metafor::rma(yi = d$logFC, sei = d$SE, method = method)
          tibble::tibble(
            pooled_logFC = fit$beta[[1]],
            pooled_SE    = fit$se,
            pooled_z     = fit$zval,
            pooled_p     = fit$pval,
            tau2         = fit$tau2,
            I2           = fit$I2,
            Q            = fit$QE,
            Q_p          = fit$QEp,
            n_studies    = n_distinct(d$study)
          )
        }, error = \(e) tibble::tibble())
      })
    ) |>
    dplyr::select(-data) |>
    tidyr::unnest(meta) |>
    dplyr::ungroup() |>
    dplyr::mutate(
      pooled_fdr = p.adjust(pooled_p, method = "BH"),
      direction  = dplyr::if_else(pooled_logFC > 0, "Up", "Down"),
      replicated = pooled_fdr < 0.05
    )
}


#' Random-Effects Meta-Analysis for Tidy Model Outputs
#'
#' A generalised version of \code{run_meta_analysis} for use with
#' \code{broom::tidy} output (e.g. from linear models on GSVA scores or cell
#' type proportions). Pools effect estimates across studies per feature × group.
#'
#' @param tidy_df A tidy data frame (e.g. from \code{broom::tidy}) with columns
#'   for the effect estimate, SE, study, and the feature being tested.
#' @param group_vars Grouping columns (e.g. \code{"cell_type"}). Default
#'   \code{"cell_type"}.
#' @param feature_var Column identifying the feature being tested (e.g.
#'   \code{"process"}). Default \code{"process"}.
#' @param study_var Column identifying the study. Default \code{"study"}.
#' @param estimate_var Column of effect estimates. Default \code{"estimate"}.
#' @param se_var Column of standard errors. Default \code{"std.error"}.
#' @param stat_var Column of test statistics, used to approximate SE if
#'   \code{se_var} is missing. Default \code{"statistic"}.
#' @param term_filter Optional string; if provided, only rows where \code{term}
#'   equals this value are used (e.g. \code{"diagnosisASD"}).
#' @param method REML method string. Default \code{"REML"}.
#' @param min_studies Minimum studies required. Default \code{2L}.
#'
#' @return A tibble analogous to \code{run_meta_analysis} output with
#'   \code{pooled_estimate}, \code{pooled_SE}, \code{pooled_z}, \code{pooled_p},
#'   heterogeneity statistics, \code{pooled_fdr}, \code{direction}, and
#'   \code{replicated}.
#'
#' @examples
#' \dontrun{
#' meta_gsva <- run_tidymodel_meta_analysis(
#'   tidy_df     = gsva_tidy,
#'   group_vars  = "cell_type",
#'   feature_var = "process",
#'   term_filter = "diagnosisASD"
#' )
#' }
run_tidymodel_meta_analysis <- function(
    tidy_df,
    group_vars   = "cell_type",
    feature_var  = "process",
    study_var    = "study",
    estimate_var = "estimate",
    se_var       = "std.error",
    stat_var     = "statistic",
    term_filter  = NULL,
    method       = "REML",
    min_studies  = 2L
) {
  stopifnot(requireNamespace("metafor", quietly = TRUE))
  
  if (!is.null(term_filter)) {
    tidy_df <- dplyr::filter(tidy_df, term == term_filter)
  }
  
  tidy_df <- tidy_df |>
    dplyr::rename(
      .feature  = dplyr::all_of(feature_var),
      .estimate = dplyr::all_of(estimate_var),
      .se       = dplyr::all_of(se_var)
    )
  
  if (!se_var %in% colnames(tidy_df) || all(is.na(tidy_df$.se))) {
    message("SE absent — approximating SE = estimate / statistic")
    tidy_df <- dplyr::mutate(tidy_df, .se = abs(.estimate / !!rlang::sym(stat_var)))
  }
  
  tidy_df |>
    dplyr::group_by(dplyr::across(dplyr::all_of(c(group_vars, ".feature")))) |>
    dplyr::filter(dplyr::n_distinct(.data[[study_var]]) >= min_studies) |>
    tidyr::nest() |>
    dplyr::mutate(
      meta = purrr::map(data, \(d) {
        tryCatch({
          fit <- metafor::rma(yi = d$.estimate, sei = d$.se, method = method)
          tibble::tibble(
            pooled_estimate = fit$beta[[1]],
            pooled_SE       = fit$se,
            pooled_z        = fit$zval,
            pooled_p        = fit$pval,
            tau2            = fit$tau2,
            I2              = fit$I2,
            Q               = fit$QE,
            Q_p             = fit$QEp,
            n_studies       = dplyr::n_distinct(d[[study_var]])
          )
        }, error = \(e) tibble::tibble())
      })
    ) |>
    dplyr::select(-data) |>
    tidyr::unnest(meta) |>
    dplyr::ungroup() |>
    dplyr::rename(!!feature_var := .feature) |>
    dplyr::mutate(
      pooled_fdr = p.adjust(pooled_p, method = "BH"),
      direction  = dplyr::if_else(pooled_estimate > 0, "Up", "Down"),
      replicated = pooled_fdr < 0.05
    )
}


# Enrichment Helpers -----------
#' Fix for Fenr, keeps pulling from a dead link
assignInNamespace(
  "fetch_go_species",
  function(on_error = c("stop", "warn", "ignore")) {
    tibble::tibble(
      species     = "Homo sapiens",
      designation = "goa_human"
    )
  },
  ns = "fenr"
)

#' Functional Enrichment with fenr (Single Gene Set)
#'
#' Fetches term annotations for a given database, prepares the universe, and
#' runs \code{fenr::functional_enrichment} for a single set of selected genes.
#'
#' @param selected_genes Character vector of selected gene identifiers.
#' @param universe_genes Character vector of all background gene identifiers.
#' @param db Database to query. One of \code{"GO"}, \code{"KEGG"},
#'   \code{"Reactome"}, \code{"BioPlanet"}, \code{"WikiPathways"}.
#' @param species Species string required when \code{db = "GO"} (e.g.
#'   \code{"goa_human"}). Use \code{fenr::fetch_go_species()} to see options.
#' @param feature_col Column name in the mapping table that contains gene
#'   symbols. Default \code{"gene_symbol"}.
#' @param go_url Base URL for GO annotation downloads. Default points to the
#'   current Gene Ontology release.
#'
#' @return A data frame of enrichment results from \code{fenr::functional_enrichment}.
#'
#' @examples
#' \dontrun{
#' enr <- run_fenr(
#'   selected_genes = deg_genes,
#'   universe_genes = background_genes,
#'   db             = "GO",
#'   species        = "goa_human"
#' )
#' enr |> filter(p_adjust < 0.05)
#' }
run_fenr <- function(
    selected_genes,
    universe_genes,
    term_data=NULL,
    db = c("GO", "KEGG", "Reactome", "BioPlanet", "WikiPathways"),
    species = NULL,
    feature_col = "gene_symbol",
    go_url      = "http://current.geneontology.org/annotations"
) {
  options(GO_ANNOTATION_URL = go_url)
  stopifnot(requireNamespace("fenr", quietly = TRUE))
  
  db <- match.arg(db)
  
  fetch_fun <- switch(
    db,
    GO           = fenr::fetch_go,
    KEGG         = fenr::fetch_kegg,
    Reactome     = fenr::fetch_reactome,
    BioPlanet    = fenr::fetch_bioplanet,
    WikiPathways = fenr::fetch_wikipathways
  )
  
  if (db == "GO" && is.null(species)) {
    stop("Please specify a species designation for GO. Use `fetch_go_species()` to see options.")
  }
  
  if(is.null(term_data)){
    term_data <- if (db == "GO") fetch_fun(species = species) else fetch_fun()
  } else {
    term_data
  }
  
  terms_obj <- fenr::prepare_for_enrichment(
    terms        = term_data$terms,
    mapping      = term_data$mapping,
    all_features = universe_genes,
    feature_name = feature_col
  )
  
  fenr::functional_enrichment(
    feat_all  = universe_genes,
    feat_sel  = selected_genes,
    term_data = terms_obj
  )
}


#' Parallel Functional Enrichment Across Multiple Gene Sets
#'
#' Runs \code{run_fenr} in parallel over a named list of gene sets using
#' \code{furrr}, then combines and filters results.
#'
#' @param deg_lst Named list of character vectors, one per contrast / group
#'   (e.g. output of \code{split(deg$gene_name, deg$direction)}).
#' @param bg_genes Character vector of background genes.
#' @param db Database string passed to \code{run_fenr}. Default \code{"GO"}.
#' @param species Species string. Default \code{"goa_human"}.
#' @param feature_col Gene symbol column name. Default \code{"gene_symbol"}.
#' @param min_sel Minimum number of selected genes per term. Default \code{5L}.
#' @param max_bg Maximum background genes per term. Default \code{1000L}.
#' @param p_thresh Adjusted p-value threshold for filtering results. Default
#'   \code{0.05}.
#' @param go_url GO annotation URL. Default current release.
#'
#' @return A combined data frame with a \code{group} column (from list names),
#'   filtered to \code{n_with_sel > min_sel}, \code{N_with < max_bg}, and
#'   \code{p_adjust < p_thresh}.
#'
#' @examples
#' \dontrun{
#' deg_lst <- split(sig_degs$gene_name, sig_degs$direction)
#' enr_all <- run_fenr_parallel(deg_lst, bg_genes = universe_genes)
#' }
run_fenr_parallel <- function(
    deg_lst,
    bg_genes,
    db          = "GO",
    species     = "goa_human",
    feature_col = "gene_symbol",
    min_sel     = 5L,
    max_bg      = 1000L,
    p_thresh    = 0.05,
    go_url      = "http://current.geneontology.org/annotations"
) {
  future::plan(future::multisession)
  on.exit(future::plan(future::sequential), add = TRUE)
  
  furrr::future_map(
    deg_lst,
    \(genes) {
      options(GO_ANNOTATION_URL = go_url)
      run_fenr(
        selected_genes = genes,
        universe_genes = bg_genes,
        db             = db,
        species        = species,
        feature_col    = feature_col
      )
    },
    .progress = TRUE
  ) |>
    dplyr::bind_rows(.id = "group") |>
    dplyr::filter(
      n_with_sel > min_sel,
      N_with     < max_bg,
      p_adjust   < p_thresh
    )
}


#' Reduce GO Terms to Parent Representatives with rrvgo
#'
#' Uses semantic similarity to cluster enriched GO terms and assigns each a
#' representative parent term. Runs separately for BP, CC, and MF ontologies
#' and combines results.
#'
#' @param fenr_res Data frame of enrichment results with columns \code{term_id}
#'   and a p-value column (named by \code{p_adj_col}).
#' @param threshold Similarity threshold for clustering (0–1). Higher values
#'   produce fewer, broader clusters. Default \code{0.7}.
#' @param p_adj_col Name of the adjusted p-value column used to score terms.
#'   Default \code{"p_adjust"}.
#'
#' @return A combined data frame from \code{rrvgo::reduceSimMatrix} for all
#'   three GO ontologies, with columns including \code{term}, \code{parent},
#'   \code{parentTerm}, and \code{score}.
#'
#' @examples
#' \dontrun{
#' parents <- find_parent_terms(fenr_res = enr_sig, threshold = 0.7)
#' }
find_parent_terms <- function(
    fenr_res,
    threshold = 0.7,
    p_adj_col = "p_adjust"
) {
  library(rrvgo)
  
  combined_res <- data.frame()
  
  for (ont in c("BP", "CC", "MF")) {
    message("Calculating Similarity for:", ont)
    simMatrix <- calculateSimMatrix(
      fenr_res$term_id,
      orgdb  = "org.Hs.eg.db",
      ont    = ont,
      method = "Rel"
    )
    
    scores       <- setNames(-log10(fenr_res[[p_adj_col]]), fenr_res$term_id)
    reducedTerms <- reduceSimMatrix(simMatrix, scores, threshold = threshold, orgdb = "org.Hs.eg.db")
    
    combined_res <- combined_res |> bind_rows(reducedTerms)
  }
  
  return(combined_res)
}


#' Gene Set Enrichment Analysis with fgsea + fenr Term Databases
#'
#' Fetches pathway annotations via fenr, builds a named gene-set list, and
#' runs \code{fgsea::fgsea} on a pre-ranked gene vector.
#'
#' @param ranked_genes Named numeric vector of genes sorted by a ranking
#'   statistic (e.g. \code{sign(logFC) * -log10(P.Value)}). Names must be
#'   gene symbols.
#' @param db Database string. One of \code{"GO"}, \code{"KEGG"},
#'   \code{"Reactome"}, \code{"BioPlanet"}, \code{"WikiPathways"}.
#' @param species Species string for GO (e.g. \code{"goa_human"}). Required
#'   when \code{db = "GO"}.
#' @param feature_col Gene symbol column in the mapping table. Default
#'   \code{"gene_symbol"}.
#' @param go_url GO annotation URL. Default current release.
#' @param min_size Minimum gene set size. Default \code{10}.
#' @param max_size Maximum gene set size. Default \code{500}.
#' @param eps Boundary for calculating p-values in fgsea. Default \code{0}.
#' @param nperm_seed Random seed for reproducibility. Default \code{42}.
#'
#' @return A data frame of fgsea results with columns \code{term_id},
#'   \code{term_name}, and standard fgsea output (\code{pval}, \code{padj},
#'   \code{NES}, \code{leadingEdge}, etc.).
#'
#' @examples
#' \dontrun{
#' ranked <- setNames(deg$logFC, deg$gene_name) |> sort(decreasing = TRUE)
#' gsea_res <- run_fgsea(ranked, db = "Reactome")
#' gsea_res |> filter(padj < 0.05) |> arrange(desc(NES))
#' }
run_fgsea <- function(
    ranked_genes,
    db          = c("GO", "KEGG", "Reactome", "BioPlanet", "WikiPathways"),
    species     = NULL,
    term_data   = NULL,
    feature_col = "gene_symbol",
    go_url      = "https://ftp.ebi.ac.uk/pub/databases/GO/goa",
    min_size    = 10,
    max_size    = 500,
    eps         = 0,
    nperm_seed  = 42
) {
  stopifnot(requireNamespace("fenr",  quietly = TRUE))
  stopifnot(requireNamespace("fgsea", quietly = TRUE))
  
  db <- match.arg(db)
  
  ranked_genes <- ranked_genes[!is.na(ranked_genes)]
  ranked_genes <- ranked_genes[!duplicated(names(ranked_genes))]
  ranked_genes <- sort(ranked_genes, decreasing = TRUE)
  
  if (is.null(term_data)) {
    options(GO_ANNOTATION_URL = go_url)
    fetch_fun <- switch(
      db,
      GO           = fenr::fetch_go,
      KEGG         = fenr::fetch_kegg,
      Reactome     = fenr::fetch_reactome,
      BioPlanet    = fenr::fetch_bioplanet,
      WikiPathways = fenr::fetch_wikipathways
    )
    if (db == "GO" && is.null(species))
      stop("Please specify a species for GO. Use `fetch_go_species()` to see options.")
    term_data <- if (db == "GO") fetch_fun(species = species) else fetch_fun()
  }
  
  if (!feature_col %in% names(term_data$mapping))
    stop(
      "feature_col '", feature_col, "' not found. ",
      "Available: ", paste(names(term_data$mapping), collapse = ", ")
    )
  
  gene_sets  <- split(term_data$mapping[[feature_col]], term_data$mapping$term_id) |>
    purrr::map(unique)
  term_names <- term_data$terms |>
    dplyr::distinct(term_id, term_name)
  
  set.seed(nperm_seed)
  fgsea::fgsea(
    pathways = gene_sets,
    stats    = ranked_genes,
    minSize  = min_size,
    maxSize  = max_size,
    eps      = eps
  ) |>
    as.data.frame() |>
    dplyr::mutate(leadingEdge = sapply(leadingEdge, paste, collapse = ",")) |>
    dplyr::rename(term_id = pathway) |>
    dplyr::left_join(term_names, by = "term_id") |>
    dplyr::relocate(term_id, term_name)
}


#' Attach Parent GO Terms to an Enrichment Result Table
#'
#' Convenience wrapper that calls \code{find_parent_terms} and left-joins the
#' resulting parent assignments back to \code{enr_sig} by \code{term_name}.
#'
#' @param enr_sig Data frame of enrichment results (e.g. from \code{run_fenr})
#'   with a \code{term_name} column and a p-value column.
#' @param threshold Passed to \code{find_parent_terms}. Default \code{0.7}.
#' @param p_adj_col Name of the adjusted p-value column. Default
#'   \code{"p_adjust"}.
#'
#' @return \code{enr_sig} with additional columns from \code{find_parent_terms},
#'   most notably \code{parentTerm}.
#'
#' @examples
#' \dontrun{
#' enr_annotated <- attach_parent_terms(enr_sig = sig_enr)
#' }
attach_parent_terms <- function(enr_sig, threshold = 0.9, p_adj_col = "p_adjust") {
  parents <- find_parent_terms(enr_sig, threshold = threshold, p_adj_col = p_adj_col)
  
  dplyr::left_join(enr_sig, parents, by = c("term_name" = "term"))
}


#' Build a GO Term Overlap Network with Jaccard Similarity
#'
#' Computes pairwise Jaccard similarity between enriched GO terms based on
#' their annotated genes, builds an igraph network of sufficiently overlapping
#' terms, and assigns Louvain community clusters.
#'
#' @param fenr_df Data frame with columns \code{term_name} and \code{ids}
#'   (comma-separated gene IDs), e.g. from \code{run_fenr}.
#' @param overlap_thresh Jaccard threshold above which an edge is drawn.
#'   Default \code{0.7}.
#'
#' @return A tibble with columns \code{term} and \code{cluster} (integer
#'   Louvain community membership).
#'
#' @examples
#' \dontrun{
#' clusters <- go_overlap_network(fenr_df = sig_enr, overlap_thresh = 0.5)
#' }
go_overlap_network <- function(fenr_df, overlap_thresh = 0.7) {
  library(igraph)
  
  gene_lists <- fenr_df |>
    separate_rows(ids, sep = ", ") |>
    (\(df) split(df, df$term_name))() |>
    map(\(.x) .x |> pull(ids) |> unique())
  
  terms <- names(gene_lists)
  
  overlap_mat <- matrix(0,
                        nrow = length(terms),
                        ncol = length(terms),
                        dimnames = list(terms, terms)
  )
  
  for (i in seq_along(terms)) {
    for (j in i:length(terms)) {
      A <- gene_lists[[i]]
      B <- gene_lists[[j]]
      jaccard <- length(intersect(A, B)) / length(union(A, B))
      overlap_mat[i, j] <- overlap_mat[j, i] <- jaccard
    }
  }
  
  g  <- igraph::graph_from_adjacency_matrix(overlap_mat > overlap_thresh, mode = "undirected", diag = FALSE)
  cl <- igraph::cluster_louvain(g)
  
  tibble(term = terms, cluster = membership(cl))
}


#' Network Plot of GO Term Overlaps Coloured by Experiment
#'
#' Builds a term-overlap network and plots it with \code{ggraph}, drawing pie
#' slices at each node to indicate which omics experiments contributed to that
#' term. Top-degree nodes per Louvain cluster are labelled with
#' \code{ggrepel}.
#'
#' @param enr_res Enrichment result data frame with columns \code{term_name},
#'   \code{ids} (comma-separated genes), and \code{exp_name} (experiment label).
#' @param layout_algo igraph layout algorithm passed to
#'   \code{ggraph::create_layout}. Default \code{"fr"} (Fruchterman–Reingold).
#' @param node_radius Radius of the pie-chart node arcs. Default \code{0.2}.
#' @param edge_alpha Transparency of edges. Default \code{0.7}.
#' @param pie_colors Named character vector mapping \code{exp_name} values to
#'   colours. Auto-generated if \code{NULL}.
#' @param label_top_n Number of top-degree nodes per cluster to label. Set to
#'   \code{NULL} to suppress labels. Default \code{2}.
#' @param label_size Text size for node labels. Default \code{3}.
#' @param label_colour Colour of node labels. Default \code{"black"}.
#'
#' @return A \code{ggplot} object.
#'
#' @examples
#' \dontrun{
#' plot_network_enrichment(enr_res = combined_enr)
#' }
plot_network_enrichment <- function(
    enr_res,
    layout_algo  = "fr",
    node_radius  = 0.2,
    edge_alpha   = 0.7,
    pie_colors   = NULL,
    label_top_n  = 2,
    label_size   = 3,
    label_colour = "black"
) {
  require(igraph)
  require(tidygraph)
  require(ggraph)
  
  if (nrow(enr_res) < 1) return(NULL)
  
  enr <- enr_res
  
  term_overlaps <- split(enr, enr$term_name) |>
    purrr::map(\(.x) .x |>
                 tidyr::separate_rows("ids", sep = ",") |>
                 dplyr::pull(ids) |>
                 stringr::str_trim() |>
                 unique()) |>
    get_pairwise_overlaps()
  
  edge_df <- term_overlaps |>
    dplyr::mutate(
      source_std = pmin(source, target),
      target_std = pmax(source, target)
    ) |>
    dplyr::select(source = source_std, target = target_std, overlap) |>
    dplyr::filter(overlap > overlap_thresh) |>
    dplyr::distinct()
  
  node_tbl <- enr |>
    dplyr::select(term_name) |>
    dplyr::distinct() |>
    dplyr::mutate(name = term_name)
  
  keep_nodes <- unique(c(edge_df$source, edge_df$target))
  node_tbl   <- node_tbl |> dplyr::filter(name %in% keep_nodes)
  
  g      <- igraph::graph_from_data_frame(edge_df, directed = FALSE, vertices = node_tbl) |>
    tidygraph::as_tbl_graph()
  layout <- ggraph::create_layout(g, layout = layout_algo)
  
  node_omics <- enr |>
    dplyr::select(term_name, exp_name) |>
    dplyr::distinct() |>
    dplyr::group_by(term_name) |>
    dplyr::mutate(
      n     = dplyr::n(),
      angle = 2 * pi / n,
      start = (row_number() - 1) * angle,
      end   = row_number() * angle
    ) |>
    dplyr::ungroup()
  
  arc_data <- layout |>
    as_tibble() |>
    dplyr::left_join(node_omics, by = c("name" = "term_name"))
  
  if (!"exp_name" %in% names(arc_data)) stop("Join failed: 'exp_name' not found in arc_data.")
  
  if (is.null(pie_colors)) {
    omics_types <- unique(arc_data$exp_name)
    col_options <- c("#66C2A5", "#FC8D62", "#8DA0CB", "#E78AC3", "#A6D854",
                     "#FFD92F", "#E5C494", "#B3B3B3")
    pie_colors  <- setNames(rep(col_options, length.out = length(omics_types)), omics_types)
  }
  
  p <- ggraph::ggraph(layout) +
    ggraph::geom_edge_link(aes(width = overlap), alpha = edge_alpha, color = "gray50") +
    ggraph::scale_edge_width(range = c(0.2, 2), guide = "none") +
    ggraph::geom_node_arc_bar(
      data = arc_data,
      aes(x0 = x, y0 = y, r0 = 0, r = node_radius,
          start = start, end = end, fill = exp_name),
      color = "transparent"
    ) +
    theme_void() +
    labs(fill = "Experiment")
  
  if (!is.null(label_top_n)) {
    community    <- igraph::cluster_louvain(g)
    node_metrics <- tidygraph::activate(g, nodes) |>
      dplyr::mutate(degree = tidygraph::centrality_degree(), cluster = community$membership) |>
      dplyr::as_tibble()
    
    top_nodes      <- node_metrics |>
      dplyr::group_by(cluster) |>
      dplyr::top_n(label_top_n, degree) |>
      dplyr::ungroup() |>
      dplyr::pull(name)
    layout_labels  <- layout |> dplyr::filter(name %in% top_nodes)
    
    p <- p +
      ggrepel::geom_label_repel(
        data         = layout_labels,
        aes(x = x, y = y, label = name),
        size         = label_size,
        color        = label_colour,
        force        = 2,
        max.overlaps = Inf,
        segment.color = "grey30",
        segment.size  = 0.2,
        box.padding   = 0.3,
        point.padding = 0.2
      )
  }
  
  p
}


# RNA-seq QC Helpers ------------------

#' Basic Per-Sample QC Metrics from a SummarizedExperiment
#'
#' Computes library size, number of detected features, and the proportion of
#' counts attributable to mitochondrial (\code{MT-}) and ribosomal
#' (\code{RPL}/\code{RPS}) genes for each sample.
#'
#' @param se A \code{SummarizedExperiment} with a \code{gene_name} or
#'   \code{symbol} column in \code{rowData}.
#' @param level String label added as a \code{level} column (e.g.
#'   \code{"gene"} or \code{"isoform"}). Default \code{"gene"}.
#'
#' @return A tibble with columns \code{.sample}, \code{lib_size},
#'   \code{detected}, \code{mito_pct}, \code{ribo_pct}, and \code{level}.
#'
#' @examples
#' \dontrun{
#' qc <- qc_basic_metrics(se)
#' }
qc_basic_metrics <- function(se, level = "gene") {
  counts <- assay(se)
  annot  <- rowData(se) |> as.data.frame()
  get_idx <- \(pattern) {
    if ("gene_name" %in% names(annot)) grepl(pattern, annot$gene_name)
    else if ("symbol" %in% names(annot)) grepl(pattern, annot$symbol)
    else rep(FALSE, nrow(counts))
  }
  mt_idx <- get_idx("^MT-")
  rb_idx <- get_idx("^(RPL|RPS)")
  tibble(
    .sample  = colnames(counts),
    lib_size = colSums(counts),
    detected = colSums(counts > 0),
    mito_pct = colSums(counts[mt_idx, , drop = FALSE]) / pmax(colSums(counts), 1),
    ribo_pct = colSums(counts[rb_idx, , drop = FALSE]) / pmax(colSums(counts), 1),
    level    = level
  )
}


#' PCA-Based Outlier Detection via Mahalanobis Distance
#'
#' Runs PCA on the log1p-transformed count matrix (top variable genes) and
#' flags samples whose Mahalanobis distance in PC space exceeds the
#' chi-squared critical value at \code{alpha}.
#'
#' @param mat Numeric matrix of raw counts (genes × samples).
#' @param top_n_genes Number of most-variable genes to retain before PCA.
#'   Default \code{5000}.
#' @param n_pc Number of PCs to use for the Mahalanobis calculation. Default
#'   \code{2}.
#' @param alpha Significance level for the chi-squared outlier threshold.
#'   Default \code{0.001}.
#'
#' @return A tibble with one row per sample and columns \code{.sample},
#'   \code{PC1}, \code{PC2} (up to \code{n_pc} PCs), \code{mdist}, and
#'   \code{outlier} (logical).
#'
#' @examples
#' \dontrun{
#' outliers <- qc_pca_mahalanobis(assay(se, "counts"))
#' outliers |> filter(outlier)
#' }
qc_pca_mahalanobis <- function(mat, top_n_genes = 5000, n_pc = 2, alpha = 0.001) {
  log1p_counts <- log1p(mat)
  top_genes    <- log1p_counts |>
    rowVars() |>
    sort() |>
    tail(n = top_n_genes) |>
    names()
  log1p_counts <- log1p_counts[top_genes, ]
  
  keep <- matrixStats::rowSds(log1p_counts) > 0
  pc   <- prcomp(t(log1p_counts[keep, ]), center = TRUE, scale. = TRUE)
  pcs  <- as_tibble(pc$x[, 1:n_pc], rownames = ".sample")
  
  md       <- mahalanobis(
    pcs |> dplyr::select(all_of(paste0("PC", 1:n_pc))),
    center = colMeans(pcs |> dplyr::select(all_of(paste0("PC", 1:n_pc)))),
    cov    = cov(pcs |> dplyr::select(all_of(paste0("PC", 1:n_pc)))) + diag(1e-6, n_pc)
  )
  pcs$mdist   <- md
  pcs$outlier <- md > qchisq(1 - alpha, df = n_pc)
  pcs
}


#' Sex Inference from Canonical Marker Genes
#'
#' Assigns inferred sex based on expression of \code{XIST} (female marker) and
#' \code{KDM5D} / \code{DDX3Y} (male markers). Samples where neither set
#' dominates are marked \code{"ambiguous"}.
#'
#' @param se A \code{SummarizedExperiment} with \code{gene_name} or
#'   \code{symbol} in \code{rowData}.
#'
#' @return A tibble with columns \code{.sample}, \code{XIST}, \code{KDM5D},
#'   \code{DDX3Y}, and \code{sex_marker} (\code{"female"}, \code{"male"}, or
#'   \code{"ambiguous"}).
#'
#' @examples
#' \dontrun{
#' sex_tbl <- qc_sex_markers(se)
#' sex_tbl |> dplyr::count(sex_marker)
#' }
qc_sex_markers <- function(se) {
  counts <- assay(se)
  annot  <- rowData(se) |> as.data.frame()
  match_gene <- \(nm)
  if ("gene_name" %in% names(annot)) match(nm, annot$gene_name)
  else if ("symbol" %in% names(annot)) match(nm, annot$symbol)
  else NA_integer_
  idx_xist  <- match_gene("XIST")
  idx_kdm5d <- match_gene("KDM5D")
  idx_ddx3y <- match_gene("DDX3Y")
  tibble(
    .sample = colnames(counts),
    XIST    = counts[idx_xist, ],
    KDM5D   = counts[idx_kdm5d, ],
    DDX3Y   = counts[idx_ddx3y, ]
  ) |>
    mutate(
      sex_marker = case_when(
        XIST > (KDM5D + DDX3Y) ~ "female",
        (KDM5D + DDX3Y) > XIST ~ "male",
        TRUE                   ~ "ambiguous"
      )
    )
}


#' Custom ggplot2 Theme (pubr + rotated x axis)
#'
#' A project-wide \code{ggplot2} theme based on \code{ggpubr::theme_pubr}
#' with 45° rotated x-axis text, bold titles, and italic captions/subtitles.
#'
#' @param ... Additional arguments passed to \code{ggpubr::theme_pubr}.
#'
#' @return A \code{ggplot2} theme object.
#'
#' @examples
#' \dontrun{
#' ggplot(df, aes(x, y)) + geom_point() + theme_custom()
#' }
theme_custom <- function(...) {
  ggpubr::theme_pubr(legend = "right") +
    ggpubr::rotate_x_text(angle = 60) +
    theme(
      plot.title    = element_text(face = "bold"),
      plot.subtitle = element_text(face = "italic"),
      plot.caption  = element_text(face = "italic"),
      strip.text.x    = element_text(face = "bold"),
      strip.text.y    = element_text(face = "bold",angle=0),
      panel.grid    = element_blank(),
      strip.background = element_rect(fill="white",color="grey30")
    )
}


#' Red–Blue Diverging Fill Scale (centred at 0)
#'
#' A \code{scale_fill_gradient2} preset with navy low, white mid, and dark red
#' high, centred at 0. Intended for log-fold-change heatmaps.
#'
#' @param ... Additional arguments passed to \code{scale_fill_gradient2}.
#'
#' @examples
#' \dontrun{
#' ggplot(df, aes(x, y, fill = logFC)) + geom_tile() + scale_fill_rb()
#' }
scale_fill_rb <- function(...,limits=NULL) {
  scale_fill_gradient2(
    low      = "#101563",
    mid      = "white",
    high     = "#6b0e20",
    midpoint = 0,
    limits = limits,
    oob  = scales::squish
  )
}


#' Red–Blue Diverging Colour Scale (centred at 0)
#'
#' As \code{scale_fill_rb} but for \code{colour} aesthetics.
#'
#' @param ... Additional arguments passed to \code{scale_color_gradient2}.
#'
#' @examples
#' \dontrun{
#' ggplot(df, aes(x, y, colour = logFC)) + geom_point() + scale_color_rb()
#' }
scale_color_rb <- function(...) {
  scale_color_gradient2(
    low      = "#101563",
    mid      = "white",
    high     = "#6b0e20",
    midpoint = 0
  )
}

update_geom_defaults("col",  list(color = "black", linewidth = 0.005))
update_geom_defaults("tile", list(color = "black", linewidth = 0.005))


#' Join Sample Metadata from a SummarizedExperiment
#'
#' Left-joins selected \code{colData} fields onto a data frame that already
#' contains a \code{.sample} column. A lightweight alternative to a full
#' \code{pivot_sample} call.
#'
#' @param df A data frame with a \code{.sample} column.
#' @param se A \code{SummarizedExperiment} with the metadata in \code{colData}.
#' @param fields Character vector of \code{colData} columns to join. Default
#'   \code{c("study", "tissue", "source", "diagnosis")}.
#'
#' @return \code{df} with the requested fields appended.
#'
#' @examples
#' \dontrun{
#' qc_tbl <- join_sample_meta(qc_tbl, se)
#' }
join_sample_meta <- function(
    df,
    se,
    fields = c("study", "tissue", "source", "diagnosis")
) {
  left_join(
    df,
    pivot_sample(se) |> dplyr::select(any_of(c(".sample", fields))),
    by = ".sample"
  )
}


#' QC Metrics for Microarray SummarizedExperiments
#'
#' Computes per-sample QC metrics suited to microarray data: median intensity,
#' library size, detected probes, missing value rates, and the proportion of
#' signal from mitochondrial and ribosomal genes.
#'
#' @param se A \code{SummarizedExperiment} with a gene symbol column
#'   (\code{gene_name}, \code{symbol}, etc.) in \code{rowData}.
#'
#' @return A tibble with one row per sample and columns \code{.sample},
#'   \code{median_intensity}, \code{lib_size}, \code{detected}, \code{n_na},
#'   \code{prop_na}, \code{n_not_probed}, \code{prop_not_probed},
#'   \code{mito_features}, \code{ribo_features}, \code{mito_covered},
#'   \code{ribo_covered}, \code{mito_pct_signal}, \code{ribo_pct_signal},
#'   joined with \code{study}, \code{tissue}, and \code{source}.
#'
#' @examples
#' \dontrun{
#' qc <- qc_microarray(microarray_se)
#' }
qc_microarray <- function(se) {
  mat   <- assay(se) |> as.matrix()
  annot <- rowData(se) |> as.data.frame()
  
  sym_cols <- c("gene_name", "symbol", "GeneSymbol", "GENE_SYMBOL",
                "HGNC.symbol", "SYMBOL", "Gene Symbol", "gene_symbol")
  sym_col  <- sym_cols[sym_cols %in% names(annot)][1]
  genes    <- if (!is.null(sym_col)) as.character(annot[[sym_col]]) else NA_character_
  
  n_na         <- colSums(is.na(mat))
  n_not_probed <- sum(is.na(genes))
  
  mt_idx   <- if (!all(is.na(genes))) grepl("^MT-",       genes) else rep(FALSE, length(genes))
  ribo_idx <- if (!all(is.na(genes))) grepl("^(RPL|RPS)", genes) else rep(FALSE, length(genes))
  
  mito_features <- sum(mt_idx)
  ribo_features <- sum(ribo_idx)
  
  mito_covered <- if (mito_features > 0) colMeans(!is.na(mat[mt_idx, ,   drop = FALSE])) else rep(NA_real_, ncol(mat))
  ribo_covered <- if (ribo_features > 0) colMeans(!is.na(mat[ribo_idx, , drop = FALSE])) else rep(NA_real_, ncol(mat))
  
  col_sums <- colSums(mat, na.rm = TRUE)
  safe_div <- \(num) num / pmax(col_sums, 1)
  
  mito_pct_signal <- if (mito_features > 0) safe_div(colSums(mat[mt_idx,   , drop = FALSE], na.rm = TRUE)) else rep(NA_real_, ncol(mat))
  ribo_pct_signal <- if (ribo_features > 0) safe_div(colSums(mat[ribo_idx, , drop = FALSE], na.rm = TRUE)) else rep(NA_real_, ncol(mat))
  
  tibble(
    .sample          = colnames(mat),
    median_intensity = matrixStats::colMedians(mat, na.rm = TRUE),
    lib_size         = colSums(mat, na.rm = TRUE),
    detected         = colSums(mat > 0, na.rm = TRUE),
    n_na             = n_na,
    prop_na          = n_na / nrow(mat),
    n_not_probed     = n_not_probed,
    prop_not_probed  = n_not_probed / nrow(mat),
    mito_features    = mito_features,
    ribo_features    = ribo_features,
    mito_covered     = mito_covered,
    ribo_covered     = ribo_covered,
    mito_pct_signal  = mito_pct_signal,
    ribo_pct_signal  = ribo_pct_signal
  ) |>
    left_join(
      pivot_sample(se) |> dplyr::select(.sample, study, tissue, source),
      by = ".sample"
    )
}


#' QC Concordance Between Isoform and Gene SummarizedExperiments
#'
#' Compares an isoform-level SE to a gene-level SE by computing per-sample
#' isoform detection counts, isoforms-per-gene ratios, and Spearman correlation
#' between isoform-summed and gene-level expression.
#'
#' @param iso_se Isoform-level \code{SummarizedExperiment} with a gene symbol
#'   column in \code{rowData}.
#' @param gene_se Gene-level \code{SummarizedExperiment} with a gene symbol
#'   column in \code{rowData}.
#'
#' @return A tibble joined to \code{colData(iso_se)}, with columns
#'   \code{.sample}, \code{isoform_detected}, \code{gene_detected},
#'   \code{isoform_per_gene}, and \code{gene_iso_cor}.
#'
#' @examples
#' \dontrun{
#' qc_iso <- qc_isoform(iso_se, gene_se)
#' }
qc_isoform <- function(iso_se, gene_se) {
  iso_counts <- assay(iso_se)
  iso_annot  <- rowData(iso_se) |> as.data.frame()
  
  sym_cols <- c("gene_name", "gene_symbol", "symbol")
  sym_col  <- sym_cols[sym_cols %in% names(iso_annot)][1]
  if (is.null(sym_col)) return(NULL)
  
  iso_sym  <- as.character(iso_annot[[sym_col]])
  keep_iso <- !is.na(iso_sym)
  iso_sum  <- rowsum(iso_counts[keep_iso, , drop = FALSE], iso_sym[keep_iso])
  
  gene_counts <- assay(gene_se)
  gene_annot  <- rowData(gene_se) |> as.data.frame()
  g_sym_col   <- sym_cols[sym_cols %in% names(gene_annot)][1]
  gene_sym    <- as.character(gene_annot[[g_sym_col]])
  keep_gene   <- !is.na(gene_sym)
  gene_sum    <- rowsum(gene_counts[keep_gene, , drop = FALSE], gene_sym[keep_gene])
  
  shared <- intersect(rownames(iso_sum), rownames(gene_sum))
  
  tibble(
    .sample          = colnames(iso_counts),
    isoform_detected = colSums(iso_counts > 0),
    gene_detected    = colSums(iso_sum > 0),
    isoform_per_gene = isoform_detected / pmax(gene_detected, 1),
    gene_iso_cor     = map_dbl(colnames(iso_counts), \(s) {
      if (!(s %in% colnames(gene_sum)) || length(shared) < 50) return(NA_real_)
      suppressWarnings(cor(
        log2(iso_sum[shared,  s, drop = TRUE] + 1),
        log2(gene_sum[shared, s, drop = TRUE] + 1),
        method = "spearman",
        use    = "pairwise.complete.obs"
      ))
    })
  ) |>
    left_join(pivot_sample(iso_se), by = ".sample")
}


#' Per-Gene Isoform Diversity Metrics
#'
#' For each gene in \code{genes} that meets a minimum expression threshold,
#' computes Shannon entropy of isoform proportions, number of detected isoforms,
#' and dominant isoform proportion per sample.
#'
#' @param isoform_se Isoform-level \code{SummarizedExperiment} with
#'   \code{gene_name} in \code{rowData}.
#' @param genes Character vector of gene names to analyse.
#' @param min_counts Minimum mean count across samples for a gene to be
#'   included. Default \code{10}.
#'
#' @return A long tibble with one row per gene × sample and columns \code{gene},
#'   \code{.sample}, \code{shannon}, \code{n_isoforms}, \code{dominant_prop}.
#'
#' @examples
#' \dontrun{
#' div <- compute_isoform_diversity(isoform_se, genes = c("NRXN1", "SHANK3"))
#' div |> group_by(gene) |> summarise(mean_shannon = mean(shannon))
#' }
compute_isoform_diversity <- function(isoform_se, genes, min_counts = 10, min_iso_counts = 1) {
  gene_idx <- rowData(isoform_se)$gene_name %in% genes
  iso_sub  <- isoform_se[gene_idx, ]
  
  mat <- assay(iso_sub, "counts")
  rd  <- rowData(iso_sub) |> as.data.frame()
  
  gene_means <- rowMeans(mat)
  gene_total <- rd |>
    mutate(mean_count = gene_means) |>
    group_by(gene_name) |>
    summarise(total_mean = sum(mean_count))
  
  genes_present <- gene_total |> filter(total_mean >= min_counts) |> pull(gene_name)
  
  map(genes_present, \(g) {
    idx      <- rd$gene_name == g
    gmat     <- mat[idx, , drop = FALSE]
    # zero out isoforms below per-sample count floor before computing proportions
    gmat_filt <- gmat
    gmat_filt[gmat_filt < min_iso_counts] <- 0
    col_sums <- colSums(gmat_filt)
    prop_mat <- sweep(gmat_filt, 2, pmax(col_sums, 1), "/")
    
    tibble(
      gene          = g,
      .sample       = colnames(isoform_se),
      shannon       = apply(prop_mat, 2, \(p) { p <- p[p > 0]; -sum(p * log(p)) }),
      n_isoforms    = colSums(gmat_filt > 0),
      dominant_prop = apply(prop_mat, 2, max)
    )
  }) |>
    bind_rows()
}


#' PCA of Microarray Data with Optional Quantile Normalisation
#'
#' Log-transforms, optionally quantile-normalises, filters to high-variance
#' probes, and runs PCA. Returns sample-level PC scores joined to metadata.
#'
#' @param se A microarray \code{SummarizedExperiment}.
#' @param top Number of most-expressed probes to use for PCA. Default
#'   \code{500}.
#' @param n_pc Number of PCs to return. Default \code{5}.
#' @param normalize Either \code{"quantile"} (cross-study normalisation via
#'   \code{preprocessCore}) or \code{"none"}. Default \code{"quantile"}.
#'
#' @return A tibble with one row per sample and columns \code{.sample},
#'   \code{PC1}…\code{PC{n_pc}}, joined with \code{study}, \code{tissue},
#'   \code{general_tissue}, \code{source}, and \code{diagnosis}.
#'
#' @examples
#' \dontrun{
#' pcs <- qc_microarray_pca(microarray_se, top = 500, normalize = "quantile")
#' ggplot(pcs, aes(PC1, PC2, colour = diagnosis)) + geom_point()
#' }
qc_microarray_pca <- function(se, top = 500, n_pc = 5,
                              normalize = c("quantile", "none")) {
  normalize <- match.arg(normalize)
  
  x <- assay(se)
  x <- log2(pmax(x, 0) + 1)
  
  if (normalize == "quantile") {
    x <- preprocessCore::normalize.quantiles(as.matrix(x))
    rownames(x) <- rownames(assay(se))
    colnames(x) <- colnames(assay(se))
  }
  
  keep     <- rowMeans(!is.na(x)) > 0.8
  x        <- x[keep, , drop = FALSE]
  keep_var <- matrixStats::rowSds(x, na.rm = TRUE) > 0
  x        <- x[keep_var, , drop = FALSE]
  
  if (nrow(x) > top) {
    top_idx <- order(rowMeans(x, na.rm = TRUE), decreasing = TRUE)[seq_len(top)]
    x <- x[top_idx, , drop = FALSE]
  }
  
  pc  <- prcomp(t(x), center = TRUE, scale. = TRUE)
  pcs <- as_tibble(pc$x[, seq_len(n_pc)], rownames = ".sample") |>
    left_join(
      pivot_sample(se) |>
        dplyr::select(.sample, study, tissue, general_tissue, source, diagnosis),
      by = ".sample"
    )
  
  pcs
}


# Gene List Helpers --------

#' Retrieve GWAS Catalog Genes for a Trait
#'
#' Queries the GWAS Catalog for a trait term, extracts mapped genes, and
#' annotates them with Ensembl biotype via biomaRt. Optionally returns only
#' protein-coding genes.
#'
#' @param term String (regex) matched against the \code{MAPPED_TRAIT} column of
#'   the GWAS Catalog (case-insensitive).
#' @param coding_only Logical; filter out known non-coding gene prefixes
#'   (\code{MIR}, \code{SNOR}, \code{LINC}, \code{Y_RNA}). Default \code{TRUE}.
#'
#' @return A data frame of GWAS hits with one row per gene × study, annotated
#'   with Ensembl \code{gene_biotype}, \code{chromosome_name}, and
#'   \code{description}.
#'
#' @examples
#' \dontrun{
#' asd_gwas <- get_gwas("autism spectrum disorder")
#' asd_gwas |> dplyr::count(gene_biotype, sort = TRUE)
#' }
get_gwas <- function(term, 
                     coding_only = TRUE) {
  library(gwascat)
  library(biomaRt)
  library(tidyverse)
  library(janitor)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  
  gwc <- get_cached_gwascat()
  
  term_gwas <- gwc |>
    as_tibble() |>
    filter(str_detect(MAPPED_TRAIT, regex(term, ignore_case = TRUE))) |>
    mutate(MAPPED_GENE = str_replace_all(
      MAPPED_GENE,
      "\\bY_RNA - \\b|\\bMetazoa_SRP - \\b|\\b - Y_RNA\\b", ""
    ))
  
  gene_df <- term_gwas |>
    separate_rows(MAPPED_GENE, sep = ";|,| - ") |>
    mutate(MAPPED_GENE = str_trim(MAPPED_GENE)) |>
    filter(MAPPED_GENE != "" & !is.na(MAPPED_GENE))
  gene_df
  
  # mart <- useMart("ENSEMBL_MART_ENSEMBL",
  #                 host = "https://useast.ensembl.org")
  # mart <- useDataset("hsapiens_gene_ensembl", mart)
  # 
  # gene_annot <- gene_df |>
  #   left_join(
  #     getBM(
  #       mart       = mart,
  #       attributes = c("hgnc_symbol", "gene_biotype", "chromosome_name", "band", "description"),
  #       filter     = "hgnc_symbol",
  #       values     = unique(gene_df$MAPPED_GENE),
  #       uniqueRows = TRUE
  #     ) |>
  #       filter(!grepl("^H|^G", chromosome_name)) |>
  #       mutate(factor = gene_biotype,
  #              factor = factor(factor, levels = c(
  #                "protein_coding", "lncRNA", "transcribed_unprocessed_pseudogene",
  #                "transcribed_processed_pseudogene", "transcribed_unitary_pseudogene",
  #                "unprocessed_pseudogene", "processed_pseudogene", "unitary_pseudogene",
  #                "TEC", "IG_C_gene", "IG_D_gene", "IG_V_gene", "IG_V_pseudogene",
  #                "IG_J_gene", "miRNA", "misc_RNA", "snRNA", "ribozyme", "scaRNA",
  #                "snoRNA", "TR_C_gene", "TR_V_gene", "TR_V_pseudogene",
  #                "translated_processed_pseudogene", "IG_C_pseudogene", "Mt_rRNA",
  #                "Mt_tRNA", "rRNA_pseudogene", "rRNA", "TR_J_gene", "vault_RNA"
  #              ))) |>
  #       group_by(hgnc_symbol) |>
  #       arrange(factor) |>
  #       slice_head(n = 1),
  #     by = c("MAPPED_GENE" = "hgnc_symbol")
  #   )
  # 
  # if (coding_only) {
  #   gene_df <- gene_df |>
  #     filter(!str_detect(MAPPED_GENE, "^MIR|^SNOR|^LINC|^Y_RNA"))
  # }
  # 
  # return(gene_annot)
}


#' Find Cell-Type Enriched Genes from HPA Single-Cell Data
#'
#' Identifies genes whose expression in a given cell type is at least
#' \code{fold_threshold}-fold higher than any other cell type. Optionally maps
#' cell types to broader biological categories.
#'
#' @param data Data frame from the Human Protein Atlas single-cell RNA
#'   (\code{read_tsv("rna_single_cell_type.tsv")}).
#' @param gene_col Name of the gene symbol column. Default \code{"Gene name"}.
#' @param cell_type_col Name of the cell type column. Default \code{"Cell type"}.
#' @param expression_col Name of the expression column. Default \code{"nCPM"}.
#' @param fold_threshold Minimum fold-change vs the next-highest cell type.
#'   Default \code{1.5}.
#' @param min_expression Minimum absolute expression value to include. Default
#'   \code{1}.
#' @param cell_type_categories Optional named list mapping category names to
#'   vectors of cell type strings. If \code{NULL} (default), returns all
#'   enriched genes without category assignment.
#'
#' @return A data frame of enriched genes, optionally with a \code{Category}
#'   column and filtered to \code{cell_type_categories} cell types.
#'
#' @examples
#' \dontrun{
#' hpa_data <- readr::read_tsv("rna_single_cell_type.tsv")
#' neuron_genes <- find_enriched_genes(
#'   hpa_data,
#'   cell_type_categories = list(Neuron = c("Excitatory neurons", "Inhibitory neurons"))
#' )
#' }
find_enriched_genes <- function(
    data,
    gene_col             = "Gene name",
    cell_type_col        = "Cell type",
    expression_col       = "nCPM",
    fold_threshold       = 1.5,
    min_expression       = 1,
    cell_type_categories = NULL
) {
  enriched <- data |>
    group_by(pick(all_of(gene_col))) |>
    reframe(
      cell_type  = .data[[cell_type_col]],
      expression = .data[[expression_col]],
      max_other  = sapply(seq_along(.data[[expression_col]]), \(i) {
        max(.data[[expression_col]][-i], na.rm = TRUE)
      }),
      fold_vs_max_other = .data[[expression_col]] / max_other
    ) |>
    filter(fold_vs_max_other >= fold_threshold, expression > min_expression) |>
    arrange(pick(all_of(gene_col)), desc(fold_vs_max_other))
  
  if (is.null(cell_type_categories)) return(enriched)
  
  category_map <- cell_type_categories |>
    imap(\(cell_types, category) tibble(cell_type = cell_types, Category = category)) |>
    list_rbind()
  
  enriched |>
    filter(cell_type %in% category_map$cell_type) |>
    rename(gene_name = all_of(gene_col)) |>
    left_join(category_map, by = "cell_type") |>
    distinct(gene_name, cell_type, Category)
}


#' GSVA Scores from a SummarizedExperiment
#'
#' Computes GSVA enrichment scores for a named list of gene sets. Optionally
#' log-transforms the data. Returns a wide data frame (one column per gene set)
#' joined to sample metadata.
#'
#' @param se A \code{SummarizedExperiment}. \code{rowData} must contain a
#'   \code{gene_name} column.
#' @param gene_sets Named list of character vectors (gene symbols), one per
#'   pathway/process to score.
#' @param prep_se Logical; if \code{TRUE}, coerces the assay to a matrix and
#'   creates minimal \code{rowData}. Default \code{FALSE}.
#' @param log_trans Logical; log2(x + 1) transform before scoring. Default
#'   \code{FALSE}.
#' @param assay Name of the assay to use. Default \code{"counts"}.
#'
#' @return A wide data frame with one column per gene set, plus all columns
#'   from \code{tidybulk::pivot_sample(se)}.
#'
#' @examples
#' \dontrun{
#' scores <- get_gsva_scores(
#'   se        = my_se,
#'   gene_sets = list(SYN = synapse_genes, MITO = mito_genes),
#'   log_trans = TRUE
#' )
#' }
get_gsva_scores <- function(
    se,
    gene_sets,
    prep_se   = FALSE,
    log_trans = FALSE,
    assay     = "counts"
) {
  library(GSVA)
  
  if (prep_se) {
    se <- se |> (\(se) {
      assay(se, "counts") <- as.matrix(assay(se, "counts"))
      rowData(se) <- data.frame(gene_name = rownames(se))
      se
    })()
  }
  
  keep <- rownames(na.omit(assay(se, assay)))
  se   <- se[rownames(se) %in% keep, ]
  
  score_assay <- if (log_trans) {
    assay(se, "log") <- log2(assay(se, assay) + 1)
    "log"
  } else {
    assay
  }
  
  se <- se[rowData(se)$gene_name %in% unique(unlist(gene_sets)), ]
  
  mat <- se |>
    pivot_se() |>
    dplyr::select(all_of(c(".sample", "gene_name", score_assay))) |>
    dplyr::rename(score_val = all_of(score_assay)) |>
    filter(!is.na(score_val)) |>
    pivot_wider(names_from = gene_name, values_from = score_val, values_fn = mean) |>
    column_to_rownames(".sample") |>
    as.matrix()
  
  gsvaParam(t(mat), gene_sets, kcdf = "Gaussian", absRanking = TRUE) |>
    gsva() |>
    t() |>
    as.data.frame() |>
    rownames_to_column(".sample") |>
    left_join(se |> tidybulk::pivot_sample(), by = ".sample")
}


#' Within-Donor Correlation Between GSVA Gene Set Scores
#'
#' Computes Pearson correlations between a set of GSVA pathway scores across
#' donors (treating each sample as an observation).
#'
#' @param gsva_long Long-format data frame with columns identified by
#'   \code{id_col}, \code{"process"}, and \code{"profile"}.
#' @param gs_terms Character vector of gene set names to correlate.
#' @param id_col Column identifying samples. Default \code{".sample"}.
#'
#' @return A long data frame with columns \code{gs1}, \code{gs2}, and
#'   \code{cor} (Pearson correlation), with duplicate pairs removed
#'   (\code{gs1 < gs2}).
#'
#' @examples
#' \dontrun{
#' cor_tbl <- gsva_within_donor_cor(gsva_long, gs_terms = c("SYN", "MITO"))
#' }
gsva_within_donor_cor <- function(gsva_long, gs_terms, id_col = ".sample") {
  gsva_wide <- gsva_long |>
    dplyr::select(all_of(c(id_col, "process", "profile"))) |>
    pivot_wider(names_from = process, values_from = profile) |>
    column_to_rownames(id_col)
  
  cor_mat <- cor(gsva_wide[, gs_terms], use = "pairwise.complete.obs")
  
  cor_mat |>
    as.data.frame() |>
    rownames_to_column("gs1") |>
    pivot_longer(-gs1, names_to = "gs2", values_to = "cor") |>
    filter(gs1 < gs2)
}


#' Run Linear Models on GSVA Scores
#'
#' For each combination of process × cell type (or other nesting variables),
#' fits a linear model of GSVA profile scores against a formula, handling
#' degenerate predictors gracefully. Returns tidy coefficient estimates.
#'
#' @param se A \code{SummarizedExperiment} (required unless
#'   \code{precomputed_scores} is provided).
#' @param gene_sets Named list of gene sets, as passed to \code{get_gsva_scores}.
#' @param formula Model formula string (e.g. \code{"profile ~ diagnosis + age + sex"}).
#' @param precomputed_scores Optional; a precomputed GSVA score data frame from
#'   \code{get_gsva_scores}. Skips the GSVA step if provided.
#' @param prep_se Logical; passed to \code{get_gsva_scores}. Default \code{FALSE}.
#' @param log_trans Logical; log2-transform before GSVA. Default \code{TRUE}.
#' @param assay Assay name for \code{get_gsva_scores}. Default \code{"counts"}.
#' @param add_dev_stage Logical; add a \code{dev_stage} column based on age.
#'   Default \code{TRUE}.
#' @param dev_stage_var Name of the age column. Default \code{"age"}.
#' @param study_var Name of the study column. Default \code{"study"}.
#' @param levels Factor levels for \code{diagnosis}. Default
#'   \code{c("TD", "ASD")}.
#' @param nest_by Character vector of columns to nest by. Default
#'   \code{c("process", "cell_type")}.
#'
#' @return A tidy tibble of model coefficients (non-intercept terms), one row
#'   per term × nesting group.
#'
#' @examples
#' \dontrun{
#' lm_res <- run_gsva_lm(
#'   se        = my_se,
#'   gene_sets = pathway_list,
#'   formula   = "profile ~ diagnosis + age + sex",
#'   nest_by   = c("process", "cell_type")
#' )
#' lm_res |> filter(term == "diagnosisASD", p.value < 0.05)
#' }
run_gsva_lm <- function(
    se,
    gene_sets,
    formula,
    precomputed_scores = NULL,
    prep_se       = FALSE,
    log_trans     = TRUE,
    assay         = "counts",
    add_dev_stage = TRUE,
    dev_stage_var = "age",
    study_var     = "study",
    levels        = c("TD", "ASD"),
    nest_by       = c("process", "cell_type")
) {
  formula   <- as.formula(formula)
  rhs_terms <- attr(terms(formula), "term.labels")
  
  if (prep_se) {
    se <- se |> (\(se) {
      assay(se, "counts") <- as.matrix(assay(se, "counts"))
      rowData(se) <- data.frame(gene_name = rownames(se))
      se
    })()
  }
  
  result <- if (!is.null(precomputed_scores)) {
    precomputed_scores
  } else {
    se |> get_gsva_scores(gene_sets = gene_sets, log_trans = log_trans, assay = assay)
  }
  
  present_genesets <- names(gene_sets)[names(gene_sets) %in% names(result)]
  
  result <- result |>
    pivot_longer(
      cols      = all_of(present_genesets),
      names_to  = "process",
      values_to = "profile"
    )
  
  if (add_dev_stage) {
    result <- result |>
      mutate(
        dev_stage = case_when(
          .data[[dev_stage_var]] <= 6                                  ~ "Early Childhood",
          .data[[dev_stage_var]] > 6  & .data[[dev_stage_var]] <= 12  ~ "Late Childhood",
          .data[[dev_stage_var]] > 12 & .data[[dev_stage_var]] <= 20  ~ "Adolescence",
          .data[[dev_stage_var]] > 20 & .data[[dev_stage_var]] <= 40  ~ "Young Adulthood",
          .data[[dev_stage_var]] > 40 & .data[[dev_stage_var]] <= 60  ~ "Middle Adulthood",
          .data[[dev_stage_var]] > 60 & .data[[dev_stage_var]] <= 100 ~ "Late Adulthood",
          .data[[study_var]] == "Aksoylu et al. 2023"                 ~ "Late Childhood",
          TRUE                                                          ~ NA_character_
        )
      )
  }
  
  nest_by_present <- nest_by[nest_by %in% names(result)]
  
  out <- result |>
    mutate(diagnosis = factor(diagnosis, levels = levels)) |>
    nest(.by = all_of(nest_by_present)) |>
    mutate(
      fit = map(data, \(d) {
        d <- d[!is.na(d[[all.vars(formula)[1]]]), ]
        if (nrow(d) < 5) return(NULL)
        
        # invalid_vars <- all.vars(formula)[-1] |>
        #   keep(\(v) {
        #     col <- d[[v]]
        #     if (is.factor(col))    nlevels(droplevels(col)) < 2
        #     else if (is.character(col)) length(unique(na.omit(col))) < 2
        #     else FALSE
        #   })
        # 
        # valid_terms <- rhs_terms |>
        #   discard(\(term) any(str_detect(term, fixed(invalid_vars))))
        invalid_vars <- all.vars(formula)[-1] |>
          purrr::keep(\(v) {
            col <- d[[v]]
            if (is.factor(col))    nlevels(droplevels(col)) < 2
            else if (is.character(col)) length(unique(na.omit(col))) < 2
            else FALSE
          })
        
        valid_terms <- rhs_terms |>
          purrr::discard(\(term) any(str_detect(term, fixed(invalid_vars))))
        
        if (length(valid_terms) == 0) return(NULL)
        
        reduced_formula <- reformulate(valid_terms, response = all.vars(formula)[1])
        tryCatch(lm(reduced_formula, data = d), error = \(e) NULL)
      }),
      tidy = map(fit, \(f) if (is.null(f)) tibble() else broom::tidy(f))
    ) |>
    unnest(tidy) |>
    dplyr::select(-data, -fit)
  
  if (!"term" %in% names(out)) return(out)
  
  out |> filter(!grepl("Intercept", term))
}


#' Build a Z-Scored Gene Expression Matrix (Genes x Tissues or Tissues x Genes)
#'
#' Computes median log2 expression per gene × tissue, z-scores within gene (or
#' tissue), and pivots to a matrix for heatmap input. Removes rows with any NA.
#'
#' @param se A \code{SummarizedExperiment} with a \code{counts} assay and
#'   \code{gene_name} + \code{tissue} in metadata.
#' @param genes Character vector of gene names to include.
#' @param pivot_by Whether to pivot by \code{"tissue"} (genes as rows) or
#'   \code{"gene_name"} (tissues as rows). Default \code{"tissue"}.
#'
#' @return A numeric matrix with no \code{NA} values. Row and column identity
#'   depends on \code{pivot_by}.
#'
#' @examples
#' \dontrun{
#' mat <- make_z_scored_mat(se, genes = c("SHANK3", "NRXN1"), pivot_by = "tissue")
#' pheatmap::pheatmap(mat)
#' }
make_z_scored_mat <- function(se, genes, pivot_by = "tissue") {
  stopifnot(pivot_by %in% c("tissue", "gene_name"))
  
  names_from  <- pivot_by
  values_from <- "z"
  rowname_col <- if (pivot_by == "tissue") "gene_name" else "tissue"
  
  se[SummarizedExperiment::rowData(se)$gene_name %in% genes, ] |>
    pivot_se() |>
    dplyr::group_by(tissue, gene_name) |>
    dplyr::summarise(
      med_exp = median(log2(counts + 1), na.rm = TRUE),
      .groups = "drop"
    ) |>
    dplyr::group_by(gene_name) |>
    dplyr::mutate(z = scale(med_exp)[, 1]) |>
    dplyr::ungroup() |>
    dplyr::filter(!is.na(z)) |>
    dplyr::select(tissue, gene_name, z) |>
    tidyr::pivot_wider(
      names_from  = dplyr::all_of(names_from),
      values_from = dplyr::all_of(values_from)
    ) |>
    tibble::column_to_rownames(rowname_col) |>
    as.matrix() |>
    (\(x) x[rowSums(is.na(x)) == 0, ])()
}


#' Hierarchical Clustering of Genes by Tissue Expression Profile
#'
#' Builds a z-scored gene × tissue matrix, computes a correlation-based
#' distance, and cuts the Ward D2 dendrogram into \code{k} clusters.
#'
#' @param se A \code{SummarizedExperiment}.
#' @param genes Character vector of gene names.
#' @param k Number of clusters. Default \code{3L}.
#'
#' @return A tibble with columns \code{gene} and \code{cluster} (integer).
#'
#' @examples
#' \dontrun{
#' clusters <- cluster_se_genes(se, genes = sig_genes, k = 5)
#' clusters |> dplyr::count(cluster)
#' }
cluster_se_genes <- function(se, genes, k = 3L) {
  z_mat    <- make_z_scored_mat(se, genes, pivot_by = "tissue")
  dist_mat <- as.dist(1 - cor(t(z_mat), use = "pairwise.complete.obs"))
  hc       <- hclust(dist_mat, method = "ward.D2")
  clusters <- cutree(hc, k = k)
  
  tibble::tibble(gene = names(clusters), cluster = as.integer(clusters))
}


# SE Metadata Helpers ----------------

#' Update colData of a SummarizedExperiment from a Data Frame
#'
#' Left-joins new columns from \code{df} onto the existing \code{colData},
#' matching by \code{.sample}. Existing columns in \code{colData} (other than
#' \code{.sample}) are not overwritten.
#'
#' @param se A \code{SummarizedExperiment}.
#' @param df A data frame with a \code{.sample} column and the new metadata
#'   columns to add.
#'
#' @return The input \code{se} with updated \code{colData}.
#'
#' @examples
#' \dontrun{
#' new_meta <- tibble(.sample = colnames(se), batch = c("A", "A", "B"))
#' se <- update_coldata(se, new_meta)
#' }
update_coldata <- function(se, df) {
  existing_cols <- colnames(tidybulk::pivot_sample(se))
  
  new_coldata <- tidybulk::pivot_sample(se) |>
    dplyr::left_join(
      df |> dplyr::select(-dplyr::any_of(setdiff(existing_cols, ".sample"))),
      by = ".sample"
    ) |>
    tibble::column_to_rownames(".sample")
  
  stopifnot(identical(
    rownames(new_coldata),
    rownames(as.data.frame(SummarizedExperiment::colData(se)))
  ))
  
  SummarizedExperiment::colData(se) <- S4Vectors::DataFrame(new_coldata)
  se
}


#' Pivot a SummarizedExperiment to Long Format
#'
#' Converts all assays to long format and joins \code{rowData} and
#' \code{colData}, producing a tidy data frame with one row per feature ×
#' sample × assay value. Equivalent to \code{tidybulk::pivot_longer_se} but
#' handles multiple assays cleanly.
#'
#' @param se A \code{SummarizedExperiment}.
#' @param features Optional character vector of feature IDs to retain. If
#'   \code{NULL} (default), all features are included.
#' @param id_col Optional string; if provided, a column named \code{se_id} is
#'   prepended with this value (useful when binding multiple SEs).
#'
#' @return A tibble with columns \code{.feature}, \code{.sample}, one column
#'   per assay, and all \code{rowData} / \code{colData} columns.
#'
#' @examples
#' \dontrun{
#' long_df <- pivot_se(se, features = c("SHANK3", "NRXN1"))
#' long_df |> ggplot(aes(.sample, counts)) + geom_boxplot()
#' }
pivot_se <- function(se, features = NULL, id_col = NULL) {
  stopifnot(inherits(se, "SummarizedExperiment"))
  
  if (!is.null(features)) {
    se <- se[rownames(se) %in% features, , drop = FALSE]
  }
  
  rd <- as.data.frame(rowData(se))
  cd <- as.data.frame(colData(se))
  
  assay_list <- lapply(names(assays(se)), function(aname) {
    a <- assays(se)[[aname]]
    tidyr::pivot_longer(
      tibble::as_tibble(a, rownames = ".feature"),
      cols      = -.feature,
      names_to  = ".sample",
      values_to = aname
    )
  })
  
  assay_df <- Reduce(
    function(x, y) dplyr::left_join(x, y, by = c(".feature", ".sample")),
    assay_list
  )
  
  assay_df <- assay_df |>
    dplyr::left_join(tibble::rownames_to_column(rd, ".feature"), by = ".feature") |>
    dplyr::left_join(tibble::rownames_to_column(cd, ".sample"),  by = ".sample")
  
  if (!is.null(id_col)) {
    assay_df <- dplyr::mutate(assay_df, se_id = id_col, .before = .feature)
  }
  
  assay_df
}


#' Collapse a Transcript/Probe-Level SE to Gene Level
#'
#' Averages (via \code{rowsum}) expression across all Ensembl IDs sharing the
#' same gene symbol, then creates a new gene-level
#' \code{SummarizedExperiment}.
#'
#' @param se A \code{SummarizedExperiment} with transcript or probe rows.
#' @param assay_slot Name of the assay to collapse.
#' @param gene_col \code{rowData} column containing gene symbols. Default
#'   \code{"gene_name"}.
#' @param ens_col \code{rowData} column containing Ensembl IDs. Default
#'   \code{"gene_id"}.
#' @param fun Aggregation function (currently unused; aggregation is via
#'   \code{rowsum} mean). Default \code{mean}.
#' @param na.rm Logical; ignore NAs. Default \code{TRUE}.
#'
#' @return A new \code{SummarizedExperiment} with gene-level rows, one
#'   \code{"expr"} assay, and \code{rowData} columns \code{gene_name} and
#'   \code{n_ens_ids}.
#'
#' @examples
#' \dontrun{
#' gene_se <- collapse_se_to_gene(
#'   se         = isoform_se,
#'   assay_slot = "counts",
#'   gene_col   = "gene_name",
#'   ens_col    = "gene_id"
#' )
#' }
collapse_se_to_gene <- function(
    se,
    assay_slot,
    gene_col = "gene_name",
    ens_col  = "gene_id",
    fun      = mean,
    na.rm    = TRUE
) {
  require(SummarizedExperiment)
  require(Matrix)
  require(dplyr)
  
  stopifnot(
    assay_slot %in% assayNames(se),
    gene_col   %in% colnames(rowData(se)),
    ens_col    %in% colnames(rowData(se))
  )
  
  mat <- assay(se, assay_slot)
  
  rd   <- rowData(se) |> as.data.frame() |> dplyr::select(all_of(c(gene_col, ens_col)))
  keep <- !is.na(rd[[gene_col]])
  mat  <- mat[keep, , drop = FALSE]
  rd   <- rd[keep, , drop = FALSE]
  
  message("Collapsing ENS IDs to gene-level means")
  
  mat_gene <- rowsum(x = mat, group = rd[[gene_col]], reorder = TRUE)
  n_ens    <- table(rd[[gene_col]])
  mat_gene <- mat_gene / as.numeric(n_ens[rownames(mat_gene)])
  
  SummarizedExperiment(
    assays  = list(expr = mat_gene),
    colData = colData(se),
    rowData = DataFrame(
      gene_name  = rownames(mat_gene),
      n_ens_ids  = as.integer(n_ens[rownames(mat_gene)])
    )
  )
}


#' Fit a Linear or Generalised Linear Model on colData of a SE
#'
#' Extracts \code{colData} as a data frame, drops degenerate predictors (zero
#' variance or fewer than 2 levels), builds a reduced formula, and returns
#' \code{broom::tidy} output.
#'
#' @param se A \code{SummarizedExperiment}.
#' @param formula Model formula (character or formula object) with the outcome
#'   as a \code{colData} column (e.g. \code{"diagnosis ~ age + sex + RIN"}).
#' @param model One of \code{"lm"} or \code{"glm"}. Default \code{"lm"}.
#' @param family Family object for GLM. Default \code{gaussian()}.
#'
#' @return A tidy tibble from \code{broom::tidy}, or an empty tibble if the
#'   model cannot be fit.
#'
#' @examples
#' \dontrun{
#' fit_coldata_model(se, "age ~ diagnosis + sex + RIN")
#' fit_coldata_model(se, "diagnosis ~ age + sex", model = "glm",
#'                   family = binomial())
#' }
fit_coldata_model <- function(
    se,
    formula,
    model  = c("lm", "glm"),
    family = gaussian()
) {
  model     <- match.arg(model)
  formula   <- as.formula(formula)
  rhs_terms <- attr(terms(formula), "term.labels")
  
  df <- se |> SummarizedExperiment::colData() |> as.data.frame()
  df <- df[!is.na(df[[all.vars(formula)[1]]]), ]
  
  if (nrow(df) < 5) return(tibble())
  
  invalid_vars <- all.vars(formula)[-1] |>
    keep(\(v) {
      col <- df[[v]]
      if (is.factor(col))    nlevels(droplevels(col)) < 2
      else if (is.character(col)) length(unique(na.omit(col))) < 2
      else if (is.numeric(col))   length(unique(na.omit(col))) < 2
      else FALSE
    })
  
  valid_terms <- if (length(invalid_vars) > 0) {
    rhs_terms |> discard(\(term) any(str_detect(term, fixed(invalid_vars))))
  } else {
    rhs_terms
  }
  
  if (length(valid_terms) == 0) return(tibble())
  
  reduced_formula <- reformulate(valid_terms, response = all.vars(formula)[1])
  
  fit <- tryCatch(
    if (model == "lm") lm(reduced_formula, data = df) else glm(reduced_formula, data = df, family = family),
    error = \(e) NULL
  )
  
  if (is.null(fit)) return(tibble())
  broom::tidy(fit)
}


#' Suggest Covariates via PC Association in a SummarizedExperiment
#'
#' For each study × tissue (or other grouping) sub-set, identifies candidate
#' covariates that (1) are associated with top PCs, (2) are not collinear with
#' the outcome, and (3) pass a VIF check. Useful for building DE model
#' formulas.
#'
#' @param se A \code{SummarizedExperiment}.
#' @param outcome Name of the primary outcome column in \code{colData}. Default
#'   \code{"diagnosis"}.
#' @param group_vars Columns to split the SE by before computing PCs. Default
#'   \code{c("study", "tissue")}.
#' @param abundance_col Assay name to use. Defaults to the first assay.
#' @param log_trans Logical; log2 transform counts. Defaults to \code{TRUE}
#'   when \code{abundance_col = "counts"}.
#' @param pc_k Number of PCs to compute. Default \code{5}.
#' @param min_non_na_prop Minimum proportion of non-NA values for a variable
#'   to be considered. Default \code{0.7}.
#' @param max_levels Maximum number of factor levels to consider. Default
#'   \code{8}.
#' @param min_per_level Minimum samples per factor level. Default \code{3}.
#' @param top_var_features Number of most-variable features for PCA. Default
#'   \code{3000}.
#' @param candidate_cols Optional character vector restricting which
#'   \code{colData} columns are evaluated.
#' @param exclude_additional Additional column names to exclude from
#'   consideration.
#'
#' @return A tibble with one row per group × candidate variable, with
#'   assessment columns including \code{pc_neg_logp}, \code{outcome_p},
#'   \code{vif}, and \code{include} (logical recommendation).
#'
#' @examples
#' \dontrun{
#' covars <- suggest_covariates(se, outcome = "diagnosis")
#' covars |> filter(include) |> dplyr::select(study, tissue, variable)
#' }
suggest_covariates <- function(
    se,
    outcome              = "diagnosis",
    group_vars           = c("study", "tissue"),
    abundance_col        = NULL,
    log_trans            = NULL,
    pc_k                 = 5,
    min_non_na_prop      = 0.7,
    max_levels           = 8,
    min_per_level        = 3,
    top_var_features     = 3000,
    candidate_cols       = NULL,
    exclude_additional   = NULL
) {
  df <- as.data.frame(SummarizedExperiment::colData(se))
  
  group_vars <- intersect(group_vars, names(df))
  if (length(group_vars) == 0) {
    df$.__all__ <- "all"
    group_vars  <- ".__all__"
  }
  
  if (is.null(abundance_col)) {
    abundance_col <- SummarizedExperiment::assayNames(se)[1]
  }
  if (is.null(log_trans)) {
    log_trans <- identical(abundance_col, "counts")
  }
  
  groups_df    <- dplyr::distinct(df, dplyr::across(dplyr::all_of(group_vars)))
  exclude_cols <- unique(c(".sample", "sra", "gse_id", "title", "study", "tissue",
                           "source", outcome, exclude_additional))
  
  compute_pcs <- function(se_sub) {
    mat <- as.matrix(SummarizedExperiment::assay(se_sub, abundance_col))
    if (log_trans) mat <- log2(mat + 1)
    keep <- matrixStats::rowSds(mat, na.rm = TRUE) > 0
    mat  <- mat[keep, , drop = FALSE]
    if (nrow(mat) > top_var_features) {
      idx <- order(matrixStats::rowSds(mat), decreasing = TRUE)[seq_len(top_var_features)]
      mat <- mat[idx, , drop = FALSE]
    }
    if (ncol(mat) < 3) return(NULL)
    pc <- tryCatch(stats::prcomp(t(mat), scale. = TRUE), error = function(e) NULL)
    if (is.null(pc)) return(NULL)
    k   <- min(pc_k, ncol(pc$x))
    pcs <- pc$x[, seq_len(k), drop = FALSE]
    colnames(pcs) <- paste0("PC", seq_len(k))
    pcs
  }
  
  assoc_p <- function(v, pcs) {
    pvals <- apply(pcs, 2, function(pc) {
      if (is.numeric(v)) stats::cor.test(pc, v, method = "spearman")$p.value
      else stats::anova(stats::lm(pc ~ as.factor(v)))$`Pr(>F)`[1]
    })
    min(suppressWarnings(as.numeric(pvals)), na.rm = TRUE)
  }
  
  outcome_p <- function(v, y, yfac) {
    result <- NA_real_
    tryCatch({
      if (is.numeric(v) && !is.null(yfac))
        result <- stats::anova(stats::lm(v ~ yfac))$`Pr(>F)`[1]
      else if (!is.numeric(v) && !is.null(yfac))
        result <- stats::chisq.test(table(as.factor(v), yfac))$p.value
      else if (is.numeric(v) && is.numeric(y))
        result <- stats::cor.test(v, y, method = "spearman")$p.value
    }, error = function(e) {})
    result
  }
  
  res <- purrr::pmap_dfr(groups_df, function(...) {
    grp <- list(...)
    idx <- rep(TRUE, nrow(df))
    for (i in seq_along(group_vars)) idx <- idx & (df[[group_vars[i]]] == grp[[i]])
    se_sub <- se[, idx]
    df_sub <- df[idx, , drop = FALSE]
    
    if (ncol(se_sub) < 3) return(NULL)
    
    pcs <- compute_pcs(se_sub)
    if (is.null(pcs)) return(NULL)
    
    outcome_vec <- df_sub[[outcome]]
    outcome_fac <- if (!is.numeric(outcome_vec)) droplevels(as.factor(outcome_vec)) else NULL
    cand        <- setdiff(colnames(df_sub), exclude_cols)
    if (!is.null(candidate_cols)) cand <- intersect(cand, candidate_cols)
    
    rows <- purrr::map_dfr(cand, function(cn) {
      v       <- df_sub[[cn]]
      is_num  <- is.numeric(v)
      prop_non_na <- mean(!is.na(v))
      if (is_num) {
        feasible <- is.finite(stats::sd(v, na.rm = TRUE)) && stats::sd(v, na.rm = TRUE) > 0
        n_levels <- NA_integer_
      } else {
        fac      <- as.factor(v)
        tbl      <- table(fac, useNA = "no")
        n_levels <- length(tbl)
        feasible <- n_levels >= 2 && n_levels <= max_levels && all(tbl >= min_per_level)
      }
      if (feasible) {
        p_pc  <- assoc_p(v, pcs)
        score <- -log10(p_pc)
        p_out <- outcome_p(v, outcome_vec, outcome_fac)
      } else {
        p_pc <- score <- p_out <- NA_real_
      }
      tibble::tibble(
        !!!grp,
        variable    = cn,
        type        = if (is_num) "numeric" else "categorical",
        prop_non_na = prop_non_na,
        n_levels    = n_levels,
        pc_min_p    = p_pc,
        pc_neg_logp = score,
        outcome_p   = p_out,
        feasible    = feasible
      )
    })
    
    covars  <- rows |> dplyr::filter(feasible) |> dplyr::pull(variable)
    vif_tbl <- compute_vif_tbl(df_sub, covars, outcome)
    
    rows |>
      dplyr::left_join(vif_tbl, by = "variable") |>
      dplyr::mutate(
        pc_recommended = pc_neg_logp >= -log10(0.05),
        vif_ok = ifelse(!is.na(vif), vif < 5, ifelse(!is.na(gvif_adj), gvif_adj < 5, NA)),
        vif_ok = case_when(failure_tag == "lt_2_covars" ~ TRUE, .default = vif_ok),
        include = feasible & pc_recommended & vif_ok & outcome_p > 0.05
      )
  })
  
  if (nrow(res) == 0) return(tibble::tibble())
  
  res |>
    dplyr::arrange(dplyr::across(dplyr::all_of(group_vars)), dplyr::desc(pc_neg_logp))
}


#' Detect Collinear Predictors in a Fitted Model via Alias Analysis
#'
#' Uses \code{stats::alias} to identify pairs of perfectly collinear predictors
#' in a fitted linear model.
#'
#' @param fit A fitted \code{lm} object.
#'
#' @return A tibble with columns \code{var1} and \code{var2} for each collinear
#'   pair, with dummy-encoding suffixes stripped. Returns an empty tibble if no
#'   collinearity is detected.
#'
#' @examples
#' \dontrun{
#' fit <- lm(y ~ x1 + x2, data = df)
#' detect_collinear_vars(fit)
#' }
detect_collinear_vars <- function(fit) {
  vars <- tryCatch(all.vars(formula(fit)), error = function(e) NULL)
  if (is.null(vars) || length(vars) < 2) return(tibble::tibble(var1 = character(), var2 = character()))
  
  ali <- tryCatch(alias(fit)$Complete, error = function(e) NULL)
  if (is.null(ali) || nrow(ali) == 0) return(tibble::tibble(var1 = character(), var2 = character()))
  
  row_names <- rownames(ali)
  col_names <- colnames(ali)
  nz        <- which(ali != 0, arr.ind = TRUE)
  if (nrow(nz) == 0) return(tibble::tibble(var1 = character(), var2 = character()))
  
  get_base <- function(nm) {
    nm <- sub("[:\\.].*", "", nm)
    nm <- sub("[0-9]+$",  "", nm)
    trimws(nm)
  }
  
  tibble::tibble(
    aliased_var = row_names[nz[, 1]],
    depends_on  = col_names[nz[, 2]],
    var1 = vapply(row_names[nz[, 1]], get_base, character(1)),
    var2 = vapply(col_names[nz[, 2]], get_base, character(1))
  ) |>
    dplyr::filter(var1 != var2) |>
    dplyr::distinct(var1, var2) |>
    dplyr::filter(var1 %in% vars & var2 %in% vars)
}


#' Compute VIF Table for a Set of Covariates
#'
#' Fits a surrogate linear model with all covariates predicting a numeric
#' encoding of the outcome, then computes VIF (numeric predictors) or
#' GVIF (factor predictors) via \code{car::vif}.
#'
#' @param df_sub Data frame containing the covariates and outcome.
#' @param covars Character vector of covariate column names.
#' @param outcome Name of the outcome column.
#'
#' @return A tibble with columns \code{variable}, \code{vif}, \code{gvif_adj},
#'   and \code{failure_tag} (see Details).
#'
#' @details
#' \code{failure_tag} values:
#' \describe{
#'   \item{\code{"car_missing"}}{car package unavailable}
#'   \item{\code{"lt_2_covars"}}{Fewer than 2 predictors}
#'   \item{\code{"lt_4_rows"}}{Too few rows after NA drop}
#'   \item{\code{"lm_failed"}}{Linear model could not be fit}
#'   \item{\code{"vif_failed"}}{car::vif() errored}
#'   \item{\code{"gvif_factor"}}{Factor predictors, GVIF returned}
#'   \item{\code{"ok"}}{VIF computed successfully}
#' }
compute_vif_tbl <- function(df_sub, covars, outcome) {
  base_out <- function(tag) {
    tibble::tibble(variable = covars, vif = NA_real_, gvif_adj = NA_real_, failure_tag = tag)
  }
  
  if (!requireNamespace("car", quietly = TRUE)) return(base_out("car_missing"))
  if (length(covars) < 2) return(base_out("lt_2_covars"))
  
  dat <- df_sub[, c(outcome, covars), drop = FALSE]
  dat$outcome_num <- as.numeric(as.factor(dat[[outcome]]))
  dat <- tidyr::drop_na(dat)
  
  if (nrow(dat) < 4) return(base_out("lt_4_rows"))
  
  frm <- stats::as.formula(paste("outcome_num ~", paste(covars, collapse = " + ")))
  fit <- tryCatch(stats::lm(frm, dat), error = function(e) NULL)
  if (is.null(fit)) return(base_out("lm_failed"))
  
  v <- tryCatch(car::vif(fit), error = function(e) NULL)
  if (is.null(v)) return(base_out("vif_failed"))
  
  if (is.null(dim(v))) {
    tibble::tibble(variable = names(v), vif = as.numeric(v), gvif_adj = NA_real_, failure_tag = "ok")
  } else {
    vdf <- as.data.frame(v)
    tibble::tibble(
      variable    = rownames(vdf),
      vif         = NA_real_,
      gvif_adj    = vdf$GVIF^(1 / (2 * vdf$Df)),
      failure_tag = "gvif_factor"
    )
  }
}


#' Aggregate Microarray Probes to Gene Symbols from a GEO Object
#'
#' Takes a GEO \code{ExpressionSet}, joins probe-to-symbol mapping, optionally
#' cleans symbol names, and selects the highest-mean probe per gene.
#'
#' @param geo An \code{ExpressionSet} from \code{GEOquery}.
#' @param id_col Name of the probe ID column in \code{fData(geo)}.
#' @param symbol_col Name of the gene symbol column in \code{fData(geo)}.
#'   Set to \code{"SYMBOL"} when using \code{column_to_map}.
#' @param pattern_rm_after Optional regex; everything after the first match is
#'   stripped from symbol names (e.g. \code{" ///"}).
#' @param pattern_second_between Optional regex delimiter; the second field
#'   between delimiters is extracted as the symbol.
#' @param column_to_map Optional column in \code{fData} to map to HGNC symbols
#'   via \code{clusterProfiler::bitr}. Requires \code{fromType}.
#' @param fromType Keytype for \code{bitr} (e.g. \code{"ENTREZID"}).
#'
#' @return A data frame (probes × samples) with gene symbols as row names,
#'   containing one representative probe per gene.
#'
#' @examples
#' \dontrun{
#' geo <- GEOquery::getGEO("GSE12345")[[1]]
#' agg <- aggregate_geo(geo, id_col = "ID", symbol_col = "Gene Symbol")
#' }
aggregate_geo <- function(
    geo,
    id_col,
    symbol_col,
    pattern_rm_after        = NULL,
    pattern_second_between  = NULL,
    column_to_map           = NULL,
    fromType                = NULL
) {
  if (!is.null(column_to_map)) {
    message("If you are mapping your genes to a gene symbol, please set symbol_col = 'SYMBOL'")
    map_tbl <- bitr(
      fData(geo) |> as.data.frame() |> pull(!!sym(column_to_map)),
      fromType = fromType,
      toType   = c(fromType, "SYMBOL"),
      OrgDb    = "org.Hs.eg.db"
    )
    new_fData  <- left_join(
      fData(geo) |> as.data.frame(),
      map_tbl,
      by = setNames(fromType, column_to_map)
    )
    fData(geo) <- new_fData
  }
  
  dat <- exprs(geo) |>
    as.data.frame() %>%
    mutate(mean = rowMeans(., na.rm = TRUE)) %>%
    mutate(!!id_col := rownames(.)) %>%
    inner_join(
      fData(geo) |>
        as.data.frame() |>
        dplyr::select(all_of(c(id_col, symbol_col))) |>
        mutate(across(all_of(id_col), as.character)),
      by = id_col
    )
  
  if (!is.null(pattern_rm_after)) {
    dat <- dat |>
      mutate(!!symbol_col := gsub(paste0(pattern_rm_after, ".*"), "", .data[[symbol_col]]))
  } else if (!is.null(pattern_second_between)) {
    dat <- dat |>
      mutate(!!symbol_col := sapply(.data[[symbol_col]], function(x) {
        parts <- strsplit(x, pattern_second_between)[[1]]
        if (length(parts) >= 2) str_trim(parts[2]) else NA_character_
      }))
  }
  
  dat |>
    filter(!is.na(.data[[symbol_col]])) |>
    group_by(.data[[symbol_col]]) |>
    arrange(desc(mean)) |>
    slice_head(n = 1) |>
    ungroup() |>
    column_to_rownames(symbol_col) |>
    dplyr::select(-mean)
}

#' Per-Cell-Type PCA on a Pseudobulked SummarizedExperiment
#'
#' For each cell type in \code{colData(se)$cell_type}, subsets the SE, filters
#' zero-count genes, log1p-transforms, retains the top variable genes by row
#' variance, and runs PCA with \code{prcomp}. Genes are treated as features and
#' samples as observations (the count matrix is transposed before PCA).
#'
#' @param se A pseudobulked \code{SummarizedExperiment} with \code{cell_type}
#'   and \code{patient} columns in \code{colData}.
#' @param assay_slot Name of the assay containing raw counts. Default
#'   \code{"counts"}.
#' @param top_var_genes Number of most-variable genes (by row variance, post
#'   log1p) to retain before PCA. Default \code{3000}.
#' @param n_pc Number of PCs to extract per cell type. Capped at the maximum
#'   available from \code{prcomp}. Default \code{5}.
#'
#' @return A tibble with one row per sample × cell type and columns
#'   \code{PC1} … \code{PC{n_pc}}, \code{patient}, and \code{cell_type}.
#'
#' @examples
#' \dontrun{
#' pc_long <- compute_celltype_pc1(pm_combo_se, n_pc = 3)
#' pc_long |> dplyr::count(cell_type)
#' }
compute_celltype_pc1 <- function(se,
                                 assay_slot    = "counts",
                                 top_var_genes = 3000,
                                 n_pc          = 5) {
  
  cell_types <- unique(colData(se)$cell_type)
  
  purrr::map(cell_types, function(ct) {
    
    se_ct <- se[, colData(se)$cell_type == ct]
    mat   <- assay(se_ct, assay_slot)
    
    mat <- mat[rowSums(mat) > 0, ]
    mat <- log1p(mat)
    
    gene_vars <- matrixStats::rowVars(mat)
    keep      <- order(gene_vars, decreasing = TRUE)[seq_len(min(top_var_genes, nrow(mat)))]
    mat       <- mat[keep, ]
    
    pca     <- prcomp(t(mat), center = TRUE, scale. = TRUE)
    n_pc_actual <- min(n_pc, ncol(pca$x))
    pc_cols <- pca$x[, seq_len(n_pc_actual), drop = FALSE]
    colnames(pc_cols) <- paste0("PC", seq_len(n_pc_actual))
    
    as_tibble(pc_cols) |>
      dplyr::mutate(
        patient   = colData(se_ct)$patient,
        cell_type = ct
      )
    
  }) |>
    list_rbind()
}

#' Pivot Per-Cell-Type PC Scores to Wide Format
#'
#' Takes the long-format output of \code{compute_celltype_pc1}, averages PC
#' scores across regions for donors present in more than one dataset, pivots to
#' one row per patient with columns named \code{PC{n}_{cell_type}}, and
#' left-joins patient-level metadata from \code{colData(se)}.
#'
#' @param pc1_long Long-format tibble from \code{compute_celltype_pc1} with
#'   columns \code{patient}, \code{cell_type}, and \code{PC1} … \code{PC{n}}.
#' @param se The same \code{SummarizedExperiment} passed to
#'   \code{compute_celltype_pc1}, used to extract \code{patient}, \code{diagnosis},
#'   \code{sex}, \code{age}, and \code{study} from \code{colData}.
#' @param n_pc Number of PCs to pivot. Must match the value used in
#'   \code{compute_celltype_pc1}. Default \code{5}.
#'
#' @return A wide tibble with one row per patient and columns
#'   \code{PC{n}_{cell_type}} for every PC × cell type combination, plus
#'   \code{patient}, \code{diagnosis} (factor, TD reference), \code{sex}
#'   (factor), \code{age}, and \code{study}.
#'
#' @examples
#' \dontrun{
#' pc_wide <- build_pc1_wide(pc_long, pm_combo_se, n_pc = 3)
#' dplyr::glimpse(pc_wide)
#' }
build_pc1_wide <- function(pc1_long, se, n_pc = 5) {
  
  meta <- colData(se) |>
    as_tibble() |>
    dplyr::select(patient, diagnosis, sex, age, study) |>
    dplyr::distinct(patient, .keep_all = TRUE) |>
    dplyr::mutate(
      diagnosis = factor(diagnosis, levels = c("TD", "ASD")),
      sex       = factor(sex)
    )
  
  pc_cols <- paste0("PC", seq_len(n_pc))
  
  pc1_long |>
    dplyr::summarise(
      dplyr::across(dplyr::all_of(pc_cols), \(x) mean(x, na.rm = TRUE)),
      .by = c(patient, cell_type)
    ) |>
    tidyr::pivot_wider(
      names_from   = cell_type,
      values_from  = dplyr::all_of(pc_cols),
      names_glue   = "{.value}_{cell_type}"
    ) |>
    dplyr::left_join(meta, by = "patient")
}

#' Directed Pairwise Inter-Cell-Type PC Coupling Models
#'
#' For every ordered pair of cell types, fits a linear model of the form
#' \code{ct1_PC{n} ~ ct2_PC{n} * diagnosis + sex + age + study} and returns
#' the tidy coefficients for all terms containing \code{"diagnosis"}. The
#' directed design tests whether the transcriptional state of \code{ct2}
#' predicts the state of \code{ct1}, and whether that relationship differs
#' by diagnosis.
#'
#' @param pc1_wide Wide-format tibble from \code{build_pc1_wide}.
#' @param cell_types Character vector of cell type names to include. Typically
#'   \code{unique(colData(se)$cell_type)}.
#' @param pc Integer selecting which PC to use as the coupling axis. Default
#'   \code{1}.
#'
#' @return A tibble with one row per cell-type pair × diagnosis term and columns
#'   from \code{broom::tidy} (\code{term}, \code{estimate}, \code{std.error},
#'   \code{statistic}, \code{p.value}) plus \code{ct1}, \code{ct2}, \code{pc}
#'   (character, e.g. \code{"PC1"}), and \code{n_samples}. Pairs with fewer
#'   than 10 complete observations or only one diagnosis level are silently
#'   dropped.
#'
#' @examples
#' \dontrun{
#' cell_types <- unique(colData(pm_combo_se)$cell_type)
#'
#' coupling_res <- purrr::map(1:3, \(pc) fit_pc1_coupling(pc_wide, cell_types, pc = pc)) |>
#'   list_rbind()
#'
#' coupling_res |>
#'   dplyr::filter(stringr::str_detect(term, ":"), p.value < 0.05) |>
#'   dplyr::arrange(p.value)
#' }
fit_pc_coupling_cross <- function(
    pc1_wide, 
    fm=y ~ x * diagnosis + sex + age + pmi,
    cell_types,
    n_pc = 3) {
  
  pc_combos <- tidyr::expand_grid(
    pc_outcome   = paste0("PC", seq_len(n_pc)),
    pc_predictor = paste0("PC", seq_len(n_pc))
  )
  
  ct_pairs <- tidyr::expand_grid(
    ct1 = cell_types,
    ct2 = cell_types
  ) |>
    dplyr::filter(ct1 != ct2)
  
  all_combos <- tidyr::expand_grid(ct_pairs, pc_combos)
  
  purrr::pmap(all_combos, function(ct1, ct2, pc_outcome, pc_predictor) {
    
    y_col <- paste0(pc_outcome,   "_", ct1)
    x_col <- paste0(pc_predictor, "_", ct2)
    
    df <- pc1_wide |>
      dplyr::select(
        y         = dplyr::all_of(y_col),
        x         = dplyr::all_of(x_col),
        all_of(all.vars(fm)[-c(1,2)])
      ) |>
      tidyr::drop_na()
    
    if (nrow(df) < 10 || dplyr::n_distinct(df$diagnosis) < 2) return(NULL)
    
    fit <- tryCatch(
      lm(fm, data = df),
      error = function(e) NULL
    )
    
    if (is.null(fit)) return(NULL)
    
    broom::tidy(fit) |>
      dplyr::filter(stringr::str_detect(term, "diagnosis")) |>
      dplyr::mutate(
        ct1          = ct1,
        ct2          = ct2,
        pc_outcome   = pc_outcome,
        pc_predictor = pc_predictor,
        n_samples    = nrow(df)
      )
    
  }) |>
    purrr::compact() |>
    list_rbind() |>
    dplyr::group_by(term) |>
    dplyr::mutate(fdr = p.adjust(p.value, method = "BH")) |>
    dplyr::ungroup()
}

#' Compute grouped Spearman (or Pearson) correlations between cell types and variables of interest
#'
#' @param df A data frame containing the grouping variable, cell type columns, and columns of interest.
#' @param group_var Unquoted grouping variable (e.g. `trimester`, `dev_stage`).
#' @param select_cols Unquoted column selection passed to `dplyr::select` (e.g. `c(dna_damage, B.cells.naive:Neutrophils)`).
#' @param cell_cols Character vector of cell type column names, used to distinguish cell types from variables of interest.
#' @param type Correlation type passed to `Hmisc::rcorr`. One of `"spearman"` (default) or `"pearson"`.
#'
#' @return A data frame with columns:
#'   \describe{
#'     \item{var1, var2}{The two variables being correlated.}
#'     \item{r}{Correlation coefficient.}
#'     \item{p}{P-value.}
#'     \item{group}{The value of `group_var` for this subset.}
#'     \item{ct}{The cell type variable in the pair.}
#'     \item{coi}{The variable of interest (non-cell-type) in the pair.}
#'   }
#'
#' @examples
#' mother_gsva_df |>
#'   rcorr_by_group(
#'     group_var   = trimester,
#'     select_cols = c(dna_damage, B.cells.naive:Neutrophils),
#'     cell_cols   = cell_cols
#'   )
#'
#' @importFrom dplyr group_by group_map mutate filter select case_when
#' @importFrom tidyr pivot_longer
#' @importFrom tibble rownames_to_column
#' @importFrom purrr list_rbind
#' @importFrom Hmisc rcorr
#' @export
rcorr_by_group <- function(
    df,
    group_var, 
    select_cols, 
    cell_cols, 
    type = "spearman") {
  df |>
    group_by({{ group_var }}) |>
    group_map(function(grp_df, grp_label) {
      grp_df |>
        dplyr::select({{ select_cols }}) |>
        as.matrix() |>
        Hmisc::rcorr(type = type) |>
        (\(res) {
          res$r |>
            as.data.frame() |>
            rownames_to_column("var1") |>
            pivot_longer(-var1, names_to = "var2", values_to = "r") |>
            inner_join(
              res$P |>
                as.data.frame() |>
                rownames_to_column("var1") |>
                pivot_longer(-var1, names_to = "var2", values_to = "p"),
              by = c("var1", "var2")
            )
        })() |>
        mutate(group = grp_label[[1]])
    }) |>
    list_rbind() |>
    mutate(
      ct  = case_when(
        var1 %in% cell_cols ~ var1,
        var2 %in% cell_cols ~ var2
      ),
      coi = case_when(
        !var1 %in% cell_cols ~ var1,
        !var2 %in% cell_cols ~ var2
      )
    ) |>
    filter(!is.na(coi), !is.na(ct))
}
# Palettes --------------

#' Project Colour Palettes
#'
#' A named list of custom two- or three-colour gradient palettes for use with
#' \code{scale_fill_gradientn}, \code{scale_color_gradientn}, or directly with
#' \code{colorRampPalette}.
#'
#' @format A named list of character vectors. Available palettes:
#'   \code{jupiter}, \code{light_bliss}, \code{muted_blue},
#'   \code{blue_yellow}, \code{lagoon}, \code{syracuse}, \code{relay},
#'   \code{purple_paradise}, \code{argon}, \code{celestial}, \code{burnt_rose}.
#'
#' @examples
#' \dontrun{
#' scale_fill_gradientn(colours = palettes$celestial)
#' colorRampPalette(palettes$relay)(100)
#' }
palettes <- list(
  jupiter          = c("#ffd89b", "#19547b"),
  light_bliss      = c("#360033", "#0b8793", "#FFFDE4"),
  mako             = c("#0B0405FF","#357BA2FF","#DEF5E5FF"),
  magma            = c("#000004FF","#B63679FF","#FCFDBFFF"),
  dream            = c("#03001e", "#19547b", "#fdeff9"),
  muted_blue       = c("#bbd2c5", "#536976", "#292e49"),
  blue_yellow      = c("#003973", "#e5e5be"),
  lagoon           = c("#43c6ac", "#191654"),
  syracuse         = c("#ffa17f", "#00223e"),
  relay            = c("#3a1c71", "#d76d77", "#ffaf7b"),
  purple_paradise  = c("#1d2b64", "#f8cdda"),
  argon            = c("#03001e", "#7303c0", "#ec38bc", "#fdeff9"),
  cosmic_dawn      = c("#03001e","#1d2b64","#FCFDBFFF"),
  ember_rose       = c("#03001e","#7d344f", "#fdeff9"),
  celestial        = c("#c33764", "#1d2671"),
  burnt_rose       = c("#eddcd5", "#4a0422"),
  blue_rest        = c("#19547b","grey90","#191654"),
  andes_mint       = c("#cce6e3","#cbced6", "#000C40")
)

discrete_palettes <-  list(
  boos_palace = c(
    "#C2697FFF",
    "#FDDFA4FF", 
    "#B4B9E0FF", 
    "#513965FF", 
    "#201B43FF", 
    "#2C3778FF"),
  
  xmas = c(
    "#33645FFF",
    "#9D1B1FFF",
    "#CEA0B5FF", 
    "#F6F5F1FF",
    "#7B7987FF",
    "#1D2731FF"),
  
  dakota = c(
    "#A8CDECFF", 
    "#F6955EFF", 
    "#682C37FF",
    "#9B6981FF",
    "#7887A4FF",
    "#A89F8EFF"),
  
  bayala = c(
    "#F6B6C2FF",
    "#A6A0F2FF",
    "#FBE7B8FF",
    "#6DEDDDFF",
    "#3E6992FF",
    "#FCD47CFF"),
  
  
  kirby = c(
    "#B8396BFF",
    "#FFD1D7FF", 
    "#FFF5CCFF", 
    "#76BAE0FF", 
    "#B28F81FF", 
    "#54483EFF"),
  
  saffron_meadow = c(
    "#E3C1CBFF",
    "#AD5A6BFF", 
    "#C993A2FF", 
    "#365C83FF", 
    "#384351FF", 
    "#4D8F8BFF", 
    "#CDD6ADFF"),
  
  steel_mill = c(
    "#FBE697FF", 
    "#F3AE6DFF", 
    "#516888FF", 
    "#C9DACAFF", 
    "#14232AFF", 
    "#557780FF", 
    "#1F304AFF", 
    "#802729FF"),
  
  
  cyber_punk = c(
    "#B8B8C8FF",
    "#8080A8FF", 
    "#404058FF", 
    "#E0E0E8FF", 
    "#585878FF", 
    "#580800FF", 
    "#F8F8F8FF", 
    "#A83828FF"),
  
  
  periwinkle_dream = c(
    "#D0B8C8FF",
    "#E0C8E0FF", 
    "#284060FF",
    "#F0E0F0FF", 
    "#A090A0FF",
    "#586888FF", 
    "#182848FF", 
    "#686868FF",
    "#90A0D0FF",
    "#F8F8F8FF",
    "#98A0C0FF", 
    "#B0C8F8FF", 
    "#C8E0F8FF"),
  
  akala_forest = c(
    "#D06040FF",
    "#703830FF",
    "#F8D0B0FF",
    "#D8B898FF",
    "#88C0F8FF",
    "#E88058FF",
    "#F8E0D0FF", 
    "#90A8C0FF", 
    "#686078FF",
    "#000000FF",
    "#E08088FF", 
    "#B05040FF", 
    "#A06850FF", 
    "#F8A080FF"),
  
  
  myhero_academia = c(
    "#484850FF", 
    "#000000FF", 
    "#A0B0C0FF", 
    "#604830FF", 
    "#E05060FF",
    "#D8B850FF",
    "#7888A0FF",
    "#F8F8F8FF",
    "#C83850FF", 
    "#888890FF", 
    "#883048FF", 
    "#F8E050FF", 
    "#D8D8D8FF", 
    "#F08070FF", 
    "#485068FF"),
  
  
  pleisosaur = c(
    "#5888C0FF",
    "#3870A8FF", 
    "#80B0E0FF",
    "#000000FF", 
    "#D8E0F8FF",
    "#305078FF",
    "#F8F8F8FF", 
    "#C0C8D8FF", 
    "#F8D880FF", 
    "#A08058FF",
    "#F8F8A0FF", 
    "#F8C060FF"),
  
  
  emperor_penguin =c(
    "#6890D0FF",
    "#E8C8A8FF",
    "#F8E0B8FF",
    "#F8F8F8FF", 
    "#385070FF",
    "#88A8F8FF", 
    "#000000FF",
    "#9898B0FF", 
    "#587890FF", 
    "#D8D8F8FF", 
    "#B8B8D0FF", 
    "#D0B090FF",
    "#B89878FF", 
    "#4068A0FF",
    "#B8C8F8FF"))

# Plotting Utilities -----------------

#' Circular / Linear Network Plot (Circos-Style)
#'
#' Draws an arc-based network using \code{ggraph}, with edges coloured by a
#' continuous variable and nodes coloured by a categorical variable. Designed
#' for displaying gene set or cell-type overlap networks.
#'
#' @param df Edge data frame with at least the columns named by \code{edge_color}
#'   and \code{edge_width}.
#' @param vertex_df Node data frame with a \code{name} column (required by
#'   igraph) and the column named by \code{node_col}.
#' @param edge_color Name of the edge column to map to colour.
#' @param edge_width Name of the edge column to map to line width (rescaled
#'   internally to [\code{min_edge_width}, \code{max_edge_width}]).
#' @param node_col Name of the node column to map to fill colour.
#' @param colors Named character vector of fill colours for nodes. Default:
#'   10 JCO colours from \code{ggpubr}.
#' @param layout Layout algorithm for \code{ggraph}. Default \code{"linear"}.
#' @param circular Logical; use a circular layout. Default \code{TRUE}.
#' @param low Colour for the low end of the edge gradient scale. Default
#'   \code{"blue4"}.
#' @param mid Colour for the midpoint of the edge gradient scale. Default
#'   \code{"white"}.
#' @param high Colour for the high end of the edge gradient scale. Default
#'   \code{"red4"}.
#' @param midpoint Midpoint of the edge colour gradient. Default \code{0.5}.
#' @param edge_col_lab Legend label for edge colour. Default \code{"Overlap"}.
#' @param node_col_lab Legend label for node fill. Default \code{"Cell Line"}.
#' @param max_edge_width Maximum rescaled edge width. Default \code{0.5}.
#' @param min_edge_width Minimum rescaled edge width. Default \code{0.1}.
#' @param canvas_expand Numeric; half-width of the \code{coord_fixed} window.
#'   Increase to zoom out and shrink the circos ring while keeping text size
#'   fixed. Default \code{1.8}.
#' @param label_expand Numeric; multiplier applied to node \code{x}/\code{y}
#'   coordinates to push labels outside the ring. Tune alongside
#'   \code{canvas_expand} to avoid clipping. Default \code{1.25}.
#'
#' @return A \code{ggplot} object.
#'
#' @examples
#' \dontrun{
#' circos_plot(
#'   df           = edge_df,
#'   vertex_df    = node_df,
#'   edge_color   = "jaccard",
#'   edge_width   = "num_shared",
#'   node_col     = "cell_type",
#'   canvas_expand = 2.2,
#'   label_expand  = 1.3
#' )
#' }
circos_plot <- function(
    df,
    vertex_df,
    edge_color,
    edge_width,
    node_col,
    colors         = ggpubr::get_palette("jco", k = 10),
    layout         = "linear",
    circular       = TRUE,
    low      = "#101563",
    mid      = "white",
    high     = "#6b0e20",
    limits         = NULL,
    midpoint       = 0.5,
    edge_col_lab   = "Overlap",
    node_col_lab   = "Cell Line",
    max_edge_width = 0.5,
    min_edge_width = 0.1,
    canvas_expand  = 1.8,
    label_expand   = 1.25,
    facet_var      = NULL
) {
  require(igraph)
  require(ggraph)
  require(rlang)
  require(scales)
  
  if (!"name" %in% colnames(vertex_df)) {
    stop("vertex_df must contain a column named 'name' (node ID)")
  }
  
  df <- df |>
    arrange(!!sym(edge_width)) |>
    mutate(.edge_width_rescaled = rescale(!!sym(edge_width), to = c(min_edge_width, max_edge_width)))
  
  graph <- igraph::graph_from_data_frame(df, vertices = vertex_df)
  
  p <- ggraph(graph, layout = layout, circular = circular) +
    geom_edge_arc(aes(color = !!sym(edge_color), width = .edge_width_rescaled, alpha = 0.5)) +
    geom_node_point(aes(fill = !!sym(node_col)), shape = 21, size = 4, alpha = 0.8) +
    geom_node_text(
      aes(label = name, x = label_expand * x, y = label_expand * y),
      angle         = 0,
      hjust         = "outward",
      check_overlap = TRUE
    ) +
    theme_graph() +
    scale_fill_manual(values = colors) +
    scale_edge_color_gradient2(
      low      = low,
      mid      = mid,
      high     = high,
      midpoint = midpoint,
      limits   = limits,
      oob      = scales::squish,
      guide    = guide_edge_colorbar()
    ) +
    coord_fixed(
      xlim = c(-canvas_expand, canvas_expand),
      ylim = c(-canvas_expand, canvas_expand)
    ) +
    guides(edge_width = "none", edge_alpha = "none") +
    labs(edge_color = edge_col_lab, fill = node_col_lab)
  
  if (!is.null(facet_var)) {
    p <- p + facet_edges(vars(!!sym(facet_var)))
  }
  
  p
}


#' Chord Diagram of Pairwise Set Overlaps
#'
#' Draws a circlize chord diagram from the output of \code{get_pairwise_overlaps},
#' with dotted leader lines and horizontal labels coloured by a named colour vector.
#'
#' @param overlaps A data frame from \code{get_pairwise_overlaps} with columns
#'   \code{source}, \code{target}, and at least one numeric overlap column.
#' @param colors Named character vector mapping sector names to colours (e.g.
#'   \code{tissue_colors}).
#' @param edge_var Column name in \code{overlaps} to use for chord width.
#'   One of \code{"num_shared"}, \code{"overlap"}, or \code{"jaccard"}.
#'   Default \code{"num_shared"}.
#' @param transparency Numeric in [0, 1]; transparency of chord fills. Default
#'   \code{0.4}.
#' @param canvas_lim Numeric; half-width of the canvas in both x and y.
#'   Increase to shrink the chord diagram relative to the plot area. Default
#'   \code{1.6}.
#' @param label_r Numeric; radial distance of labels from the origin. Should
#'   be greater than \code{segment_r}. Default \code{1.35}.
#' @param segment_r Numeric; radial distance at which leader lines begin (i.e.
#'   just outside the grid). Default \code{1.02}.
#' @param label_cex Numeric; text size for sector labels. Default \code{1}.
#' @param label_col Colour of sector label text. Default \code{"black"}.
#' @param label_font Integer font face for labels (1 = plain, 2 = bold, 3 =
#'   italic). Default \code{2}.
#' @param segment_lwd Numeric; line width of leader segments. Default \code{0.8}.
#' @param segment_lty Line type of leader segments. Default \code{"dotted"}.
#' @param track_height Numeric; height of the pre-allocated annotation track.
#'   Default \code{0.01}.
#'
#' @return Invisibly returns \code{NULL}; called for its side effect of drawing
#'   a chord diagram on the active graphics device.
#'
#' @examples
#' \dontrun{
#' meta_adj |>
#'   filter(pooled_p < 0.01) |>
#'   (\(df) split(df, df$tissue_group))() |>
#'   map(~.x |> pull(gene_name) |> unique()) |>
#'   get_pairwise_overlaps() |>
#'   plot_chord_overlaps(colors = tissue_colors)
#'
#' # use jaccard index for chord width instead
#' overlaps |> plot_chord_overlaps(colors = tissue_colors, edge_var = "jaccard")
#' }
plot_chord_overlaps <- function(
    overlaps,
    colors,
    edge_var     = "num_shared",
    transparency = 0.4,
    canvas_lim   = 1.6,
    label_r      = 1.35,
    segment_r    = 1.02,
    label_cex    = 1,
    label_col    = "black",
    label_font   = 2,
    segment_lwd  = 0.8,
    segment_lty  = "dotted",
    track_height = 0.01
) {
  mat <- overlaps |>
    dplyr::select(source, target, value = dplyr::all_of(edge_var)) |>
    (\(df) {
      all_names <- unique(c(df$source, df$target))
      m <- matrix(0, nrow = length(all_names), ncol = length(all_names),
                  dimnames = list(all_names, all_names))
      for (i in seq_len(nrow(df))) {
        m[df$source[i], df$target[i]] <- df$value[i]
        m[df$target[i], df$source[i]] <- df$value[i]
      }
      m
    })()
  
  circlize::circos.par(
    canvas.xlim = c(-canvas_lim, canvas_lim),
    canvas.ylim = c(-canvas_lim, canvas_lim)
  )
  
  circlize::chordDiagram(
    mat,
    transparency      = transparency,
    annotationTrack   = "grid",
    preAllocateTracks = list(track.height = track_height),
    grid.col          = colors[colnames(mat)] |> scales::alpha(0.5)
  )
  
  for (si in circlize::get.all.sector.index()) {
    xlim  <- circlize::get.cell.meta.data("xlim", sector.index = si, track.index = 1)
    theta <- circlize::circlize(mean(xlim), 1, sector.index = si, track.index = 1)
    rad   <- theta[1, "theta"] * pi / 180
    
    graphics::segments(
      x0  = segment_r * cos(rad), y0 = segment_r * sin(rad),
      x1  = label_r   * cos(rad), y1 = label_r   * sin(rad),
      col = colors[si],
      lwd = segment_lwd,
      lty = segment_lty
    )
    
    graphics::text(
      x      = label_r * cos(rad),
      y      = label_r * sin(rad),
      labels = si,
      cex    = label_cex,
      font   = label_font,
      col    = label_col,
      srt    = 0,
      adj    = c(
        ifelse(cos(rad) < -0.1, 1, ifelse(cos(rad) > 0.1, 0, 0.5)),
        ifelse(sin(rad) < -0.1, 1, ifelse(sin(rad) > 0.1, 0, 0.5))
      )
    )
  }
  
  circlize::circos.clear()
  invisible(NULL)
}

#' Create a donut chart
#'
#' Counts occurrences of a categorical variable and renders them as a donut
#' chart using \code{coord_polar()}.
#'
#' @param df A data frame.
#' @param fill_var A string naming the column in \code{df} to count and map to fill.
#' @param fill_vals A named character vector of colours, with names matching the
#'   levels of \code{fill_var}.
#' @param title A string used as the legend title.
#'
#' @return A \code{ggplot} object.
#' @export
#'
#' @examples
#' make_donut(mtcars, "cyl", c("4" = "#E69F00", "6" = "#56B4E9", "8" = "#009E73"), "Cylinders")
make_donut <- function(df, fill_var, fill_vals, title) {
  df |>
    dplyr::count(.data[[fill_var]]) |>
    ggplot(aes(
      x    = 2,
      y    = n,
      fill = .data[[fill_var]]
    )) +
    geom_col(
      width     = 1,
      color     = "black",
      linewidth = 0.4
    ) +
    coord_polar(theta = "y") +
    xlim(0.5, 2.5) +
    scale_fill_manual(values = fill_vals) +
    labs(
      #title = title,
      fill  = title
    ) +
    theme_void() +
    theme(
      plot.title      = element_text(hjust = 0.5, size = 11, face = "bold"),
      text = element_text(size=14),
      legend.position = "right"
    )
}

make_donut_highlight <- function(df, fill_var, fill_vals, title, highlight, explode = 0.4) {
  df |>
    dplyr::count(.data[[fill_var]]) |>
    dplyr::mutate(
      ymax  = cumsum(n),
      ymin  = ymax - n,
      shift = dplyr::if_else(.data[[fill_var]] == highlight, explode, 0)
    ) |>
    ggplot(aes(
      xmin = 1.5 + shift,
      xmax = 2.5 + shift,
      ymin = ymin,
      ymax = ymax,
      fill = .data[[fill_var]]
    )) +
    geom_rect(
      color     = "black",
      linewidth = 0.4
    ) +
    coord_polar(theta = "y") +
    xlim(0.5, 2.5 + explode) +
    scale_fill_manual(values = fill_vals) +
    labs(
      fill = title
    ) +
    theme_void() +
    theme(
      plot.title      = element_text(hjust = 0.5, size = 11, face = "bold"),
      text            = element_text(size = 14),
      legend.position = "right"
    )
}

#' Heatmap of Fisher's Exact Test Results
#'
#' Displays a tile heatmap of odds ratios from pairwise Fisher tests, with
#' overlaid significance dots scaled and shaped by p-value category.
#'
#' @param fisher_res Data frame from \code{fisher_from_list} (or similar) with
#'   columns \code{odds_ratio} and \code{p_value}, plus the variables named
#'   by \code{x_var} and \code{y_var}.
#' @param x_var Column name mapped to the x axis. Default \code{"cell_type"}.
#' @param y_var Column name mapped to the y axis. Default \code{"region"}.
#' @param fill_limits Numeric vector of length 2 capping the colour scale.
#'   Default \code{c(0, 3)}.
#' @param dot_color Colour of significance dots. Default \code{"grey70"}.
#' @param colours Character vector of two colours for the fill gradient.
#'   Default: light purple to dark purple.
#' @param title Plot title string. Default \code{""}.
#' @param facet_formula Optional formula string passed to
#'   \code{facet_grid} (e.g. \code{"rows ~ cols"}). Default \code{NULL}.
#'
#' @return A \code{ggplot} object.
#'
#' @examples
#' \dontrun{
#' plot_fisher(
#'   fisher_res = fisher_results,
#'   x_var      = "gene_set",
#'   y_var      = "tissue",
#'   title      = "Gene Set × Tissue Enrichment"
#' )
#' }
plot_fisher <- function(
    fisher_res,
    x_var       = "cell_type",
    y_var       = "region",
    fill_limits = c(0, 3),
    dot_color   = "grey70",
    colours     = NULL,
    title       = "",
    facet_formula = NULL
) {
  if (is.null(colours)) colours <- c("#f0e6f6", "#4a235a")
  
  p <- fisher_res |>
    dplyr::mutate(
      p_cat = factor(
        dplyr::case_when(
          p_value < 0.001 ~ "P < 0.001",
          p_value < 0.01  ~ "P < 0.01",
          p_value < 0.05  ~ "P < 0.05",
          TRUE            ~ NA_character_
        ),
        levels = c("P < 0.001", "P < 0.01", "P < 0.05")
      )
    ) |>
    ggplot2::ggplot(
      ggplot2::aes(
        x    = reorder(.data[[x_var]], odds_ratio),
        y    = reorder(.data[[y_var]], odds_ratio),
        fill = odds_ratio
      )
    ) +
    ggplot2::geom_tile(color = "black") +
    ggplot2::geom_point(
      ggplot2::aes(shape = p_cat, size = p_cat),
      data  = \(x) dplyr::filter(x, !is.na(p_cat)),
      color = dot_color
    ) +
    ggpubr::theme_pubr(legend = "right") +
    ggplot2::scale_fill_gradientn(
      colours = colours,
      limits  = fill_limits,
      oob     = scales::squish,
      name    = "Odds Ratio"
    ) +
    ggplot2::scale_shape_manual(
      values = c("P < 0.001" = 16, "P < 0.01" = 16, "P < 0.05" = 16),
      name   = "Significance"
    ) +
    ggplot2::scale_size_manual(
      values = c("P < 0.001" = 5, "P < 0.01" = 3, "P < 0.05" = 1),
      name   = "Significance"
    ) +
    ggplot2::labs(x = "", y = "", title = title) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      strip.text  = ggplot2::element_text(face = "bold"),
      plot.title  = ggplot2::element_text(face = "bold")
    )
  
  if (!is.null(facet_formula)) {
    p <- p + ggplot2::facet_grid(
      stats::as.formula(facet_formula),
      space  = "free",
      scales = "free"
    )
  }
  
  p
}