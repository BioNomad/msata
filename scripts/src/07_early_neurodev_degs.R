# Early Neurodev Analysis ----------------

## Libraries and Scripts Required -----------------
library(tidyverse)
library(tidybulk)
library(SummarizedExperiment)
library(furrr)


invisible(lapply(
  list.files(path = "./scripts/bin/",
             pattern="*.R",full.names = TRUE),
  source))

## Import Data -----------------
gene_se       <- readRDS("./results/qc/gene_se.rds")
isoform_se       <- readRDS("./results/qc/isoform_se.rds")
microarray_se       <- readRDS("./results/qc/microarray_se.rds")

## Differential Gene Expression ------------------

### iPSCs ---------------------
ipsc_degs <- c("ASD_16p11_2_del", "ASD_16p11_2_dup") |>
  purrr::map(\(diag) {
    gene_se[, gene_se$tissue == "iPSCs"] |>
      (\(se) {
        se <- se[, se$diagnosis %in% c("TD", diag)]   
        se$diagnosis <- factor(se$diagnosis, levels = c("TD", diag))
        if (length(unique(se$study)) > 1) {           
          se <- adjust_abundance(                     
            se,
            .factor_unwanted   = study,
            .factor_of_interest = diagnosis
          )
        }
        se
      })() |>
      identify_abundant() |> 
      keep_abundant() |> 
      (\(se){
        assay(se,"counts") <- assay(se,"counts") |>
          as.data.frame() |> 
          mutate_all(as.integer) |> 
          as.matrix()
        res <- se |> 
          test_differential_expression(
            ~ diagnosis,
            method = "DESeq2"
          ) |> 
          (\(se) se@metadata$tidybulk$DESeq2_fit)() |> 
          inner_join(
            tidybulk::pivot_transcript(se),
            by=c("transcript"=".feature")
          )
      })()  |>
      dplyr::mutate(diagnosis = diag)
  }) |>
  purrr::list_rbind() |> 
  mutate(tissue="iPSCs")


### iPSC NPC ----------------
ipsc_npc_degs <- c("ASD") |>
  purrr::map(\(diag) {
    gene_se[, gene_se$tissue == "iPSC-Derived NPC"] |>
      (\(se) {
        se <- se[, se$diagnosis %in% c("TD", diag)]   
        se$diagnosis <- factor(se$diagnosis, levels = c("TD", diag))
        if (length(unique(se$study)) > 1) {           
          se <- adjust_abundance(                     
            se,
            .factor_unwanted   = study,
            .factor_of_interest = diagnosis,
            method = "combat"
          )
        }
        se
      })() |>
      identify_abundant() |> 
      keep_abundant() |> 
      (\(se){
        assay(se,"counts") <- assay(se,"counts") |>
          as.data.frame() |> 
          mutate_all(as.integer) |> 
          as.matrix()
        res <- se |> 
          test_differential_expression(
            ~ diagnosis,
            method = "DESeq2"
          ) |> 
          (\(se) se@metadata$tidybulk$DESeq2_fit)() |> 
          inner_join(
            tidybulk::pivot_transcript(se),
            by=c("transcript"=".feature")
          )
      })()  |>
      dplyr::mutate(diagnosis = diag)
  }) |>
  purrr::list_rbind() |> 
  mutate(tissue="iPSC-Derived NPC")


### iPSC Neuron ----------------
ipsc_neuron_degs <- c("ASD") |>
  purrr::map(\(diag) {
    gene_se[, gene_se$tissue == "iPSC-Derived Neuron"] |>
      (\(se) {
        se <- se[, se$diagnosis %in% c("TD", diag)]   
        se$diagnosis <- factor(se$diagnosis, levels = c("TD", diag))
        if (length(unique(se$study)) > 1) {           
          se <- adjust_abundance(                     
            se,
            .factor_unwanted   = study,
            .factor_of_interest = diagnosis,
            method = "combat"
          )
        }
        se
      })() |>
      identify_abundant() |> 
      keep_abundant() |> 
      (\(se){
        assay(se,"counts") <- assay(se,"counts") |>
          as.data.frame() |> 
          mutate_all(as.integer) |> 
          as.matrix()
        res <- se |> 
          test_differential_expression(
            ~ diagnosis,
            method = "DESeq2"
          ) |> 
          (\(se) se@metadata$tidybulk$DESeq2_fit)() |> 
          inner_join(
            tidybulk::pivot_transcript(se),
            by=c("transcript"=".feature")
          )
      })()  |>
      dplyr::mutate(diagnosis = diag)
  }) |>
  purrr::list_rbind() |> 
  mutate(tissue="iPSC-Derived Neuron")

### Organoid ----------------
organoid_degs <- c("ASD_15q11_13","ASD_16p11_2_del","ASD_16p11_2_dup") |>
  purrr::map(\(diag) {
    gene_se[, grepl("Organoid",gene_se$tissue)] |>
      (\(se) {
        se <- se[, se$diagnosis %in% c("TD", diag)]   
        se$diagnosis <- factor(se$diagnosis, levels = c("TD", diag))
        if (length(unique(se$study)) > 1) {           
          se <- adjust_abundance(                     
            se,
            .factor_unwanted   = study,
            .factor_of_interest = diagnosis,
            method = "combat"
          )
        }
        se
      })() |>
      
      identify_abundant() |> 
      keep_abundant() |> 
      (\(se){
        assay(se,"counts") <- assay(se,"counts") |>
          as.data.frame() |> 
          mutate_all(as.integer) |> 
          as.matrix()
        res <- se |> 
          test_differential_expression(
            ~ diagnosis,
            method = "DESeq2"
          ) |> 
          (\(se) se@metadata$tidybulk$DESeq2_fit)() |> 
          inner_join(
            tidybulk::pivot_transcript(se),
            by=c("transcript"=".feature")
          )
      })()  |>
      dplyr::mutate(diagnosis = diag)
  }) |>
  purrr::list_rbind() |> 
  mutate(tissue="Organoid")


## Differential Isoform Expression ------------------

### iPSCs ---------------------
ipsc_iso <- c("ASD_16p11_2_del", "ASD_16p11_2_dup") |>
  purrr::map(\(diag) {
    isoform_se[, isoform_se$tissue == "iPSCs"] |>
      (\(se) {
        se <- se[, se$diagnosis %in% c("TD", diag)]   
        se$diagnosis <- factor(se$diagnosis, levels = c("TD", diag))
        if (length(unique(se$study)) > 1) {           
          se <- adjust_abundance(                     
            se,
            .factor_unwanted   = study,
            .factor_of_interest = diagnosis
          )
        }
        se
      })() |>
      identify_abundant() |> 
      keep_abundant() |> 
      (\(se){
        assay(se,"counts") <- assay(se,"counts") |>
          as.data.frame() |> 
          mutate_all(as.integer) |> 
          as.matrix()
        res <- se |> 
          test_differential_expression(
            ~ diagnosis,
            method = "DESeq2"
          ) |> 
          (\(se) se@metadata$tidybulk$DESeq2_fit)() |> 
          inner_join(
            tidybulk::pivot_transcript(se),
            by=c("transcript"=".feature")
          )
      })()  |>
      dplyr::mutate(diagnosis = diag)
  }) |>
  purrr::list_rbind() |> 
  mutate(tissue="iPSCs")


### iPSC NPC ----------------
ipsc_npc_iso <- c("ASD") |>
  purrr::map(\(diag) {
    isoform_se[, isoform_se$tissue == "iPSC-Derived NPC"] |>
      (\(se) {
        se <- se[, se$diagnosis %in% c("TD", diag)]   
        se$diagnosis <- factor(se$diagnosis, levels = c("TD", diag))
        if (length(unique(se$study)) > 1) {           
          se <- adjust_abundance(                     
            se,
            .factor_unwanted   = study,
            .factor_of_interest = diagnosis,
            method = "combat"
          )
        }
        se
      })() |>
      identify_abundant() |> 
      keep_abundant() |> 
      (\(se){
        assay(se,"counts") <- assay(se,"counts") |>
          as.data.frame() |> 
          mutate_all(as.integer) |> 
          as.matrix()
        res <- se |> 
          test_differential_expression(
            ~ diagnosis,
            method = "DESeq2"
          ) |> 
          (\(se) se@metadata$tidybulk$DESeq2_fit)() |> 
          inner_join(
            tidybulk::pivot_transcript(se),
            by=c("transcript"=".feature")
          )
      })()  |>
      dplyr::mutate(diagnosis = diag)
  }) |>
  purrr::list_rbind() |> 
  mutate(tissue="iPSC-Derived NPC")


### iPSC Neuron ----------------
ipsc_neuron_iso <- c("ASD") |>
  purrr::map(\(diag) {
    isoform_se[, isoform_se$tissue == "iPSC-Derived Neuron"] |>
      (\(se) {
        se <- se[, se$diagnosis %in% c("TD", diag)]   
        se$diagnosis <- factor(se$diagnosis, levels = c("TD", diag))
        if (length(unique(se$study)) > 1) {           
          se <- adjust_abundance(                     
            se,
            .factor_unwanted   = study,
            .factor_of_interest = diagnosis,
            method = "combat"
          )
        }
        se
      })() |>
      identify_abundant() |> 
      keep_abundant() |> 
      (\(se){
        assay(se,"counts") <- assay(se,"counts") |>
          as.data.frame() |> 
          mutate_all(as.integer) |> 
          as.matrix()
        res <- se |> 
          test_differential_expression(
            ~ diagnosis,
            method = "DESeq2"
          ) |> 
          (\(se) se@metadata$tidybulk$DESeq2_fit)() |> 
          inner_join(
            tidybulk::pivot_transcript(se),
            by=c("transcript"=".feature")
          )
      })()  |>
      dplyr::mutate(diagnosis = diag)
  }) |>
  purrr::list_rbind() |> 
  mutate(tissue="iPSC-Derived Neuron")

### Organoid ----------------
organoid_iso <- c("ASD_15q11_13","ASD_16p11_2_del","ASD_16p11_2_dup") |>
  purrr::map(\(diag) {
    isoform_se[, grepl("Organoid",isoform_se$tissue)] |>
      (\(se) {
        se <- se[, se$diagnosis %in% c("TD", diag)]   
        se$diagnosis <- factor(se$diagnosis, levels = c("TD", diag))
        if (length(unique(se$study)) > 1) {           
          se <- adjust_abundance(                     
            se,
            .factor_unwanted   = study,
            .factor_of_interest = diagnosis,
            method = "combat"
          )
        }
        se
      })() |>
      
      identify_abundant() |> 
      keep_abundant() |> 
      (\(se){
        assay(se,"counts") <- assay(se,"counts") |>
          as.data.frame() |> 
          mutate_all(as.integer) |> 
          as.matrix()
        res <- se |> 
          test_differential_expression(
            ~ diagnosis,
            method = "DESeq2"
          ) |> 
          (\(se) se@metadata$tidybulk$DESeq2_fit)() |> 
          inner_join(
            tidybulk::pivot_transcript(se),
            by=c("transcript"=".feature")
          )
      })()  |>
      dplyr::mutate(diagnosis = diag)
  }) |>
  purrr::list_rbind() |> 
  mutate(tissue="Organoid")

## Aggregate Df -------------------
# DEG results
deg_df <- list(
  ipsc_degs,
  ipsc_npc_degs,
  ipsc_neuron_degs,
  organoid_degs
) |>
  purrr::list_rbind() 

# DEI results
dei_df <- list(
  ipsc_iso,
  ipsc_npc_iso,
  ipsc_neuron_iso,
  organoid_iso
) |>
  purrr::list_rbind() 

## Enrichment -----------------
go_term_data <- {
  options(GO_ANNOTATION_URL = "https://ftp.ebi.ac.uk/pub/databases/GO/goa/HUMAN")
  fenr::fetch_go(species = "goa_human")
}

### Gene GSEA ------------------
gene_ranks <- deg_df |>
  mutate(rank_stat = sign(log2FoldChange) * -log10(pvalue)) |>
  filter(
    is.finite(rank_stat),
    !is.na(rank_stat)
  ) |>
  (\(df) split(df, 
               interaction(df$diagnosis, 
                           df$tissue, 
                           drop = TRUE)))() |>
  purrr::map(\(grp) {
    grp |>
      slice_max(abs(rank_stat), 
                by = gene_name, 
                n = 1, 
                with_ties = FALSE) |>
      distinct(gene_name, rank_stat) |>
      tibble::deframe()
  }) |>
  (\(lst) lst[lengths(lst) > 10])()

gene_gsea_res <- map(
  gene_ranks,
  \(ranks) run_fgsea(
    ranked_genes = ranks,
    db           = "GO",
    term_data    = go_term_data,
    species      = "goa_human",
    feature_col  = "gene_symbol"
  )
) |>
  dplyr::bind_rows(.id = "group") |>
  mutate(leadingEdge = sapply(leadingEdge, paste, collapse = ", ")) |>
  filter(
    size > 10,
    padj < 0.1
  )
### Isoform GO enrichment ----------
# (DEGs filtered to P.Value < 0.05)
# list(
#   ipsc_iso,
#   ipsc_npc_iso,
#   ipsc_neuron_iso,
#   organoid_iso
# ) |>
#   purrr::list_rbind() |>
isoform_enr <- dei_df |> 
  dplyr::filter(pvalue < 0.05 & abs(log2FoldChange) > log2(1.5)) |>
  (\(df) split(df, interaction(df$diagnosis, df$tissue, drop = TRUE)))() |>
  purrr::map(\(grp) {
    run_fenr(
      selected_genes = grp |> dplyr::pull(gene_name),
      universe_genes = unique(rowData(isoform_se)$gene_name),
      db             = "GO",
      term_data      = go_term_data,
      species        = "goa_human",
      feature_col    = "gene_symbol"
    ) |>
      dplyr::mutate(
        diagnosis = unique(grp$diagnosis),
        tissue    = unique(grp$tissue)
      )
  }) |>
  dplyr::bind_rows(.id = "group") |>
  dplyr::filter(
    p_adjust  < 0.1,
    n_with_sel > 5,
    N_with    < 1000
  )

## No. of DEGs/DEIs -------------------

## Save Data --------------
# DEGs
saveRDS(deg_df,"./results/early_neurodev/deg_df.rds")
saveRDS(dei_df,"./results/early_neurodev/dei_df.rds")

# Enrichment
saveRDS(gene_gsea_res,     "./results/early_neurodev/gene_gsea_res.rds")
saveRDS(isoform_enr,  "./results/early_neurodev/isoform_enr.rds")
