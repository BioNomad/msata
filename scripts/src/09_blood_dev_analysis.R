# Blood Analysis -----------

## Libraries ------------------
library(tidyverse)
library(tidybulk)
library(fenr)
library(SummarizedExperiment)
library(sva)
library(ggpubr)

invisible(lapply(
  list.files(path = "./scripts/bin/",
             pattern = "*.R", full.names = TRUE),
  source))

## Load Data ------------
microarray_se <- readRDS("./results/qc/microarray_se.rds")

msig <- msigdbr::msigdbr(species = "human",collection = "C5")

marker_specificity <- function(
    ref,
    logfc_thresh = 1,
    tau_thresh = 0.8){
  ref |>
    tibble::rownames_to_column("gene") |>
    tidyr::pivot_longer(
      cols = -gene,
      names_to = "cell_type",
      values_to = "log_exp"
    ) |>
    dplyr::group_by(gene) |>
    dplyr::arrange(dplyr::desc(log_exp), .by_group = TRUE) |>
    dplyr::mutate(
      top_cell = dplyr::first(cell_type),
      log2fc_vs_second = log_exp[1] - log_exp[2],
      tau = sum(1 - log_exp / max(log_exp)) / (dplyr::n() - 1)
    ) |>
    dplyr::ungroup() |>
    dplyr::filter(
      log2fc_vs_second > logfc_thresh,
      tau > tau_thresh
    ) |>
    dplyr::select(gene, top_cell, cell_type, log_exp, log2fc_vs_second, tau)
  
}


# load scRNA-seq references
mother_ref <- read.csv(
  "./results/blood_dev/signature_celltype_mean_mv.csv") |> 
  pivot_longer(
    cols = B.memory:pDC,
    names_to = "cell_type",
    values_to = "exp"
  ) |> 
  filter(feature_name %in% c(
    assay(microarray_se[
      ,microarray_se$diagnosis %in% c("ASDMO","TDMO")]) |>
      na.omit() |> 
      rownames() 
  )) |> 
  group_by(cell_type,feature_name) |> 
  reframe(
    mean_exp = mean(exp)
  ) |> 
  pivot_wider(
    names_from = "cell_type",
    values_from = "mean_exp") |> 
  column_to_rownames("feature_name") |> 
  mutate_all(~log2(.x+1)) 

child_ref <- read.csv(
  "./results/blood_dev/signature_celltype_mean_mv_child.csv") |> 
  pivot_longer(
    cols = B.memory:pDC,
    names_to = "cell_type",
    values_to = "exp"
  ) |> 
  filter(feature_name %in% c(
    assay(microarray_se[
      ,microarray_se$diagnosis %in% c("ASD","TD")]) |>
      na.omit() |> 
      rownames() 
  )) |> 
  group_by(cell_type,feature_name) |> 
  reframe(
    mean_exp = mean(exp)
  ) |> 
  pivot_wider(
    names_from = "cell_type",
    values_from = "mean_exp") |> 
  column_to_rownames("feature_name") |> 
  mutate_all(~log2(.x+1)) 

## Modify Microarray colData ---------
# Mordaunt et al. 2019 includes EARLI + MARBLES cohorts with big batch effects
microarray_se$study <- ifelse(
  microarray_se$study == "Mordaunt et al. 2019",
  paste(microarray_se$study,microarray_se$sub_batch,sep="_"),
  microarray_se$study)

## Cohort Builder -----------------
build_cohort_se <- function(se,
                            tissues,
                            diagnoses,
                            adjust=TRUE,
                            deconvolute = F,
                            decon_ref) {
  
  cohort_se <- se[,se$tissue %in% tissues &
                    se$diagnosis %in% diagnoses]
  
  cohort_se <- cohort_se[
    cohort_se |> assay() |> na.omit() |> rownames(),
  ]
  
  assay(cohort_se, "exp") <- abs(min(assay(cohort_se, "exp"))) + assay(cohort_se, "exp")
  
  if(adjust){
    message("Working on Study Adjustment")
    # Resolve Study Variation
    counts_corrected <- cohort_se |>
      assay("exp") |>
      as.matrix() |>
      ComBat(batch = cohort_se$study)
    
    assay(cohort_se, "exp") <- abs(min(counts_corrected))+counts_corrected
  }
  
  assay(cohort_se, "log") <- log2(assay(cohort_se, "exp") + 1)
  
  
  if(deconvolute){
    message("Working on Deconvolution")
    cohort_se <- cohort_se |>
      deconvolve_cellularity(
        .abundance = "log",
        method = "cibersort",
        reference = decon_ref)
  }
  
  return(cohort_se)
}

## Build Cohorts -----------------
child_se_adjusted <- microarray_se |>
  build_cohort_se(
    tissues   = c("Blood", "Cord Blood"),
    diagnoses = c("TD", "ASD"),
    decon_ref = child_sig,
    deconvolute = F,
    adjust = TRUE
  )

mother_se_adjusted <- microarray_se |>
  build_cohort_se(
    tissues   = c("Maternal Blood"),
    diagnoses = c("TDMO", "ASDMO"),
    decon_ref = mother_sig,
    adjust = FALSE
  )

## Tune Deconvolution --------------
source("./scripts/bin/CIBERSORT.R")

library(furrr)
plan(multisession)

tuning_decon_mother <- expand.grid(
  lfc = c(0.5,1,1.5,2),
  t = c(0.7,0.8,0.9,0.95)
) |> furrr::future_pmap(\(lfc,t){
  message("LogFC: ",lfc)
  message("Tau: ",t)
  sig <- build_signature_matrix(mother_ref,
                                logfc_thresh = lfc,
                                tau_thresh = t,
                                n_per_pair = 0 # stops from adding genes
  )
  
  res <- CIBERSORT(
    sig_matrix = sig |> 
      (\(Y) (2^Y - 1) |>
         pmax(0))(), 
    mixture_file = assay(mother_se_adjusted,"log") |> 
      (\(Y) (2^Y - 1) |>
         pmax(0))(), 
    perm = 100, 
    QN = TRUE,        # Set to FALSE for RNA-seq, TRUE for microarray
    absolute = TRUE,  # Enable absolute mode
    abs_method = 'sig.score' # Optional: choose method to compute absolute score
  ) |> 
    as.data.frame()
  
  summary <- data.frame(
    logfc = lfc,
    tau = t,
    med_cor = median(res$Correlation),
    med_rmse = median(res$RMSE),
    med_p = median(res$`P-value`)
  )
}) |> 
  bind_rows()

tuning_decon_child <- expand.grid(
  lfc = c(0.5,1,1.5,2),
  t = c(0.7,0.8,0.9,0.95)
) |> furrr::future_pmap(\(lfc,t){
  message("LogFC: ",lfc)
  message("Tau: ",t)
  sig <- build_signature_matrix(child_ref,
                                logfc_thresh = lfc,
                                tau_thresh = t,
                                n_per_pair = 0 # stops from adding genes
  )
  
  res <- CIBERSORT(
    sig_matrix = sig |> 
      (\(Y) (2^Y - 1) |>
         pmax(0))(), 
    mixture_file = assay(child_se_adjusted,"log") |> 
      (\(Y) (2^Y - 1) |>
         pmax(0))(), 
    perm = 100, 
    QN = TRUE,        # Set to FALSE for RNA-seq, TRUE for microarray
    absolute = TRUE,  # Enable absolute mode
    abs_method = 'sig.score' # Optional: choose method to compute absolute score
  ) |> 
    as.data.frame()
  
  summary <- data.frame(
    logfc = lfc,
    tau = t,
    med_cor = median(res$Correlation),
    med_rmse = median(res$RMSE),
    med_p = median(res$`P-value`)
  )
}) |> 
  bind_rows()

## Deconvolute ----------------
mother_sig <- build_signature_matrix(mother_ref,
                              logfc_thresh = tuning_decon_mother |> 
                                arrange(desc(med_cor)) |>
                                slice_head(n = 1) |> 
                                pull(logfc),
                              tau_thresh = tuning_decon_mother |> 
                                arrange(desc(med_cor)) |>
                                slice_head(n = 1) |> 
                                pull(tau),
                              n_per_pair = 0)

mother_decon <- CIBERSORT(
  sig_matrix = mother_sig |> 
    (\(Y) (2^Y - 1) |>
       pmax(0))(), 
  mixture_file = assay(mother_se_adjusted,"log") |> 
    (\(Y) (2^Y - 1) |>
       pmax(0))(), 
  perm = 100, 
  QN = TRUE,        # Set to FALSE for RNA-seq, TRUE for microarray
  absolute = TRUE,  # Enable absolute mode
  abs_method = 'sig.score' # Optional: choose method to compute absolute score
)

child_sig <- build_signature_matrix(child_ref,
                                     logfc_thresh = tuning_decon_child |> 
                                       arrange(desc(med_cor)) |>
                                       slice_head(n = 1) |> 
                                       pull(logfc),
                                     tau_thresh = tuning_decon_child |> 
                                       arrange(desc(med_cor)) |>
                                       slice_head(n = 1) |> 
                                       pull(tau),
                                     n_per_pair = 0)

child_decon <- CIBERSORT(
  sig_matrix = child_sig |> 
    (\(Y) (2^Y - 1) |>
       pmax(0))(), 
  mixture_file = assay(child_se_adjusted,"log") |> 
    (\(Y) (2^Y - 1) |>
       pmax(0))(), 
  perm = 100, 
  QN = TRUE,        # Set to FALSE for RNA-seq, TRUE for microarray
  absolute = TRUE,  # Enable absolute mode
  abs_method = 'sig.score' # Optional: choose method to compute absolute score
)

## Add to SE Objects -----------
child_se_adjusted <- update_coldata(se = child_se_adjusted,
                    df = child_decon |> 
                      as.data.frame() |> 
                      dplyr::select(B.memory:pDC) |> 
                      rownames_to_column(".sample"))

mother_se_adjusted <- update_coldata(se = mother_se_adjusted,
                                    df = mother_decon |> 
                                      as.data.frame() |> 
                                      dplyr::select(B.memory:pDC) |> 
                                      rownames_to_column(".sample"))


cell_types <- child_se_adjusted |>
  pivot_sample() |>
  dplyr::select(B.memory:pDC) |> 
  names()

## ASD Models (children) -----------------
asd_res <- child_se_adjusted |>
  pivot_sample() |> 
  dplyr::filter(!is.na(dev_stage)) |>
      dplyr::mutate(
        diagnosis = factor(
          diagnosis,
          levels = c("TD", "ASD", "NonTD", "TDMO", "NonTDMO", "ASDMO")
        )
      ) |>
      dplyr::select(
        .sample, diagnosis, trimester, dev_stage, sex,
        B.memory:pDC
      ) |>
      tidyr::pivot_longer(
        cols      = B.memory:pDC,
        names_to  = "cell_type",
        values_to = "proportion"
      ) |> 
  dplyr::filter(diagnosis %in% c("TD", "ASD")) |>
  tidyr::nest(.by = c(cell_type, dev_stage)) |>
  dplyr::mutate(
    tidy = purrr::map(data, \(d) {
      formula <- if (dplyr::n_distinct(d$sex) < 2) {
        proportion ~ diagnosis
      } else {
        proportion ~ diagnosis + sex
      }
      lm(formula, data = d) |> broom::tidy()
    })
  ) |>
  tidyr::unnest(tidy) |>
  dplyr::select(-data) |>
  dplyr::filter(grepl("diagnosis", term))

## ASDMO Models (mothers) -----------------
asdmo_res <- mother_se_adjusted |>
  pivot_sample() |> 
  dplyr::filter(!is.na(dev_stage)) |>
  dplyr::mutate(
    diagnosis = factor(
      diagnosis,
      levels = c("TD", "ASD", "NonTD", "TDMO", "NonTDMO", "ASDMO")
    )
  ) |>
  dplyr::select(
    .sample, diagnosis, trimester, dev_stage, sex,
    B.memory:pDC
  ) |>
  tidyr::pivot_longer(
    cols      = B.memory:pDC,
    names_to  = "cell_type",
    values_to = "proportion"
  ) |> 
  dplyr::filter(diagnosis %in% c("TDMO", "ASDMO")) |>
  tidyr::nest(.by = c(cell_type, trimester)) |>
  dplyr::mutate(
    fit  = purrr::map(data, \(d) lm(proportion ~ diagnosis + sex, data = d)),
    tidy = purrr::map(fit, broom::tidy)
  ) |>
  tidyr::unnest(tidy) |>
  dplyr::select(-data, -fit) |>
  dplyr::filter(grepl("diagnosis", term))

## Differential Expression --------------
### Mothers -------------

mother_degs <- c("First Trimester", "Second Trimester", "Third Trimester") |>
  purrr::map(\(trim) {
    mother_se_adjusted |>
      (\(se) {
        se$sex       <- factor(se$sex, levels = c("female", "male"))
        se$diagnosis <- factor(se$diagnosis, levels = c("TDMO", "ASDMO"))
        se[, grepl("Zhu et al. 2021", se$study) & se$trimester == trim]
      })() |>
      (\(se) { se$sex <- droplevels(se$sex); se })() |>
      run_limma(
        formula       = ~ diagnosis + sex,
        method        = "trend",
        levels        = c("TDMO", "ASDMO"),
        abundance_col = "exp",
        log_trans     = TRUE
      ) |>
      dplyr::mutate(trimester = trim)
  }) |>
  purrr::list_rbind()


### ASD Children -------------
child_degs <- c("Neonatal", "Early Childhood", "Late Childhood", "Adolescence") |>
  purrr::map(\(stage) {
    child_se_adjusted |>
      (\(se) {
        se$sex       <- factor(se$sex, levels = c("female", "male"))
        se$diagnosis <- factor(se$diagnosis, levels = c("TD", "ASD"))
        se[, !is.na(se$dev_stage) & se$dev_stage == stage]
      })() |>
      (\(se) { se$sex <- droplevels(se$sex); se })() |>
      run_limma(
        formula       = ~ diagnosis + sex,
        method        = "trend",
        levels        = c("TD", "ASD"),
        abundance_col = "exp",
        log_trans     = TRUE
      ) |>
      dplyr::mutate(dev_stage = stage)
  }) |>
  purrr::list_rbind()

## GSEA --------------
blood_ranks <- mother_degs |>
  mutate(
    rank_stat = sign(logFC) * -log10(P.Value)
  ) |> 
  (\(df) split(df, df$trimester))() |>
  map(~{
    .x |>
      distinct(gene_name, rank_stat) |>
      deframe()
  }) |>
  (\(lst) lst[lengths(lst) > 10])() |> 
  c(
    child_degs |>
      mutate(
        rank_stat = sign(logFC) * -log10(P.Value)
      ) |> 
      (\(df) split(df, df$dev_stage))() |>
      map(~{
        .x |>
          distinct(gene_name, rank_stat) |>
          deframe()
      }) |>
      (\(lst) lst[lengths(lst) > 10])()
  )

# Fetch term data once in main session
go_term_data <- {
  options(GO_ANNOTATION_URL = "https://ftp.ebi.ac.uk/pub/databases/GO/goa/HUMAN")
  fenr::fetch_go(species = "goa_human")
}

blood_gsea_res <- furrr::future_map(
  blood_ranks,
  ~{
    run_fgsea(
      ranked_genes = .x,
      db = "GO",
      term_data = go_term_data,
      species = "goa_human",
      feature_col = "gene_symbol"
    )
  },
  .progress = TRUE) |>
  bind_rows(.id = "group")

blood_gsea_res_sig <- blood_gsea_res |> 
  mutate(leadingEdge = sapply(leadingEdge, paste, collapse = ", ")) |> 
  # filter  significant hits
  filter(
    size > 10,
    padj < 0.1
  )


## Cluster GSEA -----------
blood_pathway_overlaps <- blood_gsea_res_sig |> 
  separate_rows(leadingEdge,sep=",") |> 
  (\(df) split(df$leadingEdge,df$term_name))() |> 
  map(~.x |> unique()) |> 
  get_pairwise_overlaps() 


blood_pathway_clusters <- blood_pathway_overlaps |>
  dplyr::filter(jaccard > 0.3) |>
  dplyr::select(source, target, overlap, jaccard, num_shared) |>
  tidygraph::as_tbl_graph(directed = FALSE) |>
  dplyr::mutate(
    degree  = tidygraph::centrality_degree(),
    cluster = tidygraph::group_leiden(
      weights            = jaccard,
      objective_function = "modularity"
    ) |>
      factor()
  ) |> 
  as.data.frame() |> 
  group_by(cluster) |> 
  mutate(n_terms = n()) |> 
  ungroup() |> 
  filter(n_terms>5) |> 
  arrange(cluster,desc(degree)) 

blood_pathway_clusters <- blood_pathway_clusters |> 
  mutate(cluster_label = case_when(
    cluster == 1 ~ "Proteasome",
    cluster == 2 ~ "Cholinergic signaling",
    cluster == 3 ~ "Ribosomal subunits",
    cluster == 4 ~ "Spliceosome assembly",
    cluster == 5 ~ "RNA exosome and decay",
    cluster == 6 ~ "MHC II antigen presentation",
    cluster == 7 ~ "Catalytic spliceosome",
    cluster == 8 ~ "Translation initiation",
    cluster == 9 ~ "Chromatin remodeling",
    cluster == 10 ~ "Voltage-gated potassium channels",
    cluster == 11 ~ "Chemotaxis",
    cluster == 12 ~ "Calcium-regulated exocytosis",
    cluster == 13 ~ "Glutamatergic signaling"
  ))

## Save Data ---------------
# degs
saveRDS(child_degs,         "./results/blood_dev/child_degs.rds")
saveRDS(mother_degs,        "./results/blood_dev/mother_degs.rds")

# tuning parameters
saveRDS(tuning_decon_child,    "./results/blood_dev/tuning_decon_child.rds")
saveRDS(tuning_decon_mother,    "./results/blood_dev/tuning_decon_mother.rds")

# deconvolution res
saveRDS(asd_res,            "./results/blood_dev/asd_res.rds")
saveRDS(asdmo_res,          "./results/blood_dev/asdmo_res.rds")

# gsea
saveRDS(blood_gsea_res,     "./results/blood_dev/blood_gsea_res.rds")
saveRDS(blood_gsea_res_sig, "./results/blood_dev/blood_gsea_res_sig.rds")

# adjusted objects
saveRDS(child_se_adjusted,  "./results/blood_dev/child_se_adjusted.rds")
saveRDS(mother_se_adjusted, "./results/blood_dev/mother_se_adjusted.rds")


# blood pathway clusters
saveRDS(blood_pathway_overlaps,         "./results/blood_dev/blood_pathway_overlaps.rds")
saveRDS(blood_pathway_clusters,         "./results/blood_dev/blood_pathway_clusters.rds")
