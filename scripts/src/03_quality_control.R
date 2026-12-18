# Quality Control ---------------------

## Load Libraries -----------------------

library(tidyverse)
library(tidybulk)
library(openxlsx)
library(ggpubr)
library(ggsci)
library(ggh4x)
library(ggnewscale)
library(scales)
library(patchwork)
library(SummarizedExperiment)
library(matrixStats)

invisible(lapply(
  list.files(
    path = "./scripts/bin/",
    pattern = "*.R", full.names = TRUE
  ),
  source
))



## Import Data ------------
gene_se       <- readRDS("./results/base_obj/gene_se.rds")
isoform_se    <- readRDS("./results/base_obj/isoform_se.rds")
microarray_se <- readRDS("./results/base_obj/microarray_se.rds")


## Gene-Level QC ------------------
qc_gene_df <- qc_basic_metrics(gene_se, level = "gene") |>
  left_join(
    pivot_sample(gene_se) |> dplyr::select(-starts_with("PC")),
    by = ".sample"
  ) |>
  left_join(
    qc_pca_mahalanobis(
      mat         = assay(gene_se),
      top_n_genes = 10000,
      n_pc        = 5
    ),
    by = ".sample"
  ) |>
  left_join(qc_sex_markers(gene_se), by = ".sample") |>
  mutate(
    detected_prop = detected / nrow(assay(gene_se)),
    mito_flag     = mito_pct > median(mito_pct, na.rm = TRUE) + 5 * mad(mito_pct, na.rm = TRUE),
    ribo_flag     = ribo_pct > median(ribo_pct, na.rm = TRUE) + 5 * mad(ribo_pct, na.rm = TRUE),
    lib_flag      = lib_size < 1e5,
    any_flag      = mito_flag | ribo_flag | lib_flag | replace_na(outlier, FALSE)
  )

gene_se <- update_coldata(gene_se, qc_gene_df)



## Microarray QC ----------------------
qc_micro_df <- qc_microarray(microarray_se)
microarray_se <- update_coldata(microarray_se, qc_micro_df)



## Isoform-Level QC -------------------------
gene_qc_cols <- setdiff(colnames(qc_gene_df), colnames(pivot_sample(isoform_se)))
gene_qc_cols <- gene_qc_cols[!grepl("^PC", gene_qc_cols)]

qc_isoform_df <- qc_isoform(isoform_se, gene_se) |>
  left_join(
    qc_gene_df |> dplyr::select(.sample, all_of(gene_qc_cols)),
    by = ".sample"
  )

isoform_se <- update_coldata(isoform_se, qc_isoform_df)

## Update Metadata -------------------------------

gene_se$dev_stage <- dplyr::case_when(
  
  # Griesi-Oliveira et al. 2021
  gene_se$study == "Griesi-Oliveira et al. 2021" &
    gene_se$tissue == "iPSC-Derived NPC" ~ "1 Month",      
  gene_se$study == "Griesi-Oliveira et al. 2021" &
    gene_se$tissue == "iPSC-Derived Neuron" ~ "2 Months",     
  
  # Urresti et al. 2021
  gene_se$study == "Urresti et al. 2021" &
    gene_se$tissue %in% c("iPSCs", "Pluripotent stem cells") ~ "0 Months",
  gene_se$study == "Urresti et al. 2021" &
    gene_se$tissue == "1M Cerebral Organoids" ~ "1 Month",
  gene_se$study == "Urresti et al. 2021" &
    gene_se$tissue == "3M Cerebral Organoids" ~ "3 Months",
  
  
  # Default: keep existing real stage
  .default = gene_se$dev_stage
)

gene_se$dev_stage <- factor(
  gene_se$dev_stage,
  levels=c(
    "0 Months",
    "1 Month",
    "2 Months",
    "3 Months",
    "Neonatal","Early Childhood","Late Childhood",
    "Adolescence","Young Adulthood","Middle Adulthood","Late Adulthood","None"
  )
)


microarray_se$dev_stage <- dplyr::case_when(
  # Liu et al. 2017
  microarray_se$study == "Liu et al. 2017" &
    microarray_se$tissue %in% c("iPSC", "Pluripotent stem cells") ~ "0 Months",
  microarray_se$study == "Liu et al. 2017" &
    microarray_se$tissue == "iPSC-Derived NPC" ~ "1 Month",
  microarray_se$study == "Liu et al. 2017" &
    microarray_se$tissue == "iPSC-Derived Neuron" ~ "2 Months",
  
  # Default: keep existing real stage
  .default = microarray_se$dev_stage
)

microarray_se$dev_stage <- factor(
  microarray_se$dev_stage,
  levels=c(
    "0 Months",
    "1 Month",
    "2 Months",
    "3 Months",
    "Neonatal","Early Childhood","Late Childhood",
    "Adolescence","Young Adulthood","Middle Adulthood","Late Adulthood","None"
  )
)

## Filter Outliers ------------
message("Number of Gene SE Outliers: ",
        nrow(gene_se |> 
               pivot_sample() |> 
               filter(any_flag)))

message("Number of Isoform SE Outliers: ",
        nrow(isoform_se |> 
               pivot_sample() |> 
               filter(any_flag)))

gene_se <- gene_se[,gene_se$any_flag != TRUE]
isoform_se <- isoform_se[,isoform_se$any_flag != TRUE]

# Save Data -------------------
saveRDS(gene_se,       file = "./results/qc/gene_se.rds")
saveRDS(isoform_se,    file = "./results/qc/isoform_se.rds")
saveRDS(microarray_se, file = "./results/qc/microarray_se.rds")
