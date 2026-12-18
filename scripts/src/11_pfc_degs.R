# Combined PFC DEG Analysis-----------------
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

## Load Data ----------------

# Postmortem brain SEs
pm_v_2019_se <- readRDS("./results/base_obj/pm_v_2019_se.rds")
pm_w_2024_se <- readRDS("./results/base_obj/pm_w_2024_se.rds")

# Create Combined PFC SE ------------
common_genes <- intersect(rownames(pm_v_2019_se), rownames(pm_w_2024_se))

pm_v_2019_se_filt <- pm_v_2019_se[common_genes, ] |>
  (\(se) {
    assay(se, "counts") <- as.matrix(assay(se, "counts"))
    rowData(se) <- data.frame(gene_name = rownames(se))
    se
  })() 

pm_w_2024_se_filt <- pm_w_2024_se[
  common_genes, pm_w_2024_se$sex != "XYY"]|>
  (\(se) {
    assay(se, "counts") <- as.matrix(assay(se, "counts"))
    rowData(se) <- data.frame(gene_name = rownames(se))
    se
  })() 

pm_w_2024_se_filt$sex <- pm_w_2024_se_filt$sex |>
  recode(M = "XY", F = "XX")

colData(pm_v_2019_se_filt) <- colData(pm_v_2019_se_filt) |>
  as_tibble() |>
  dplyr::select(sample, cell_type, region, patient, diagnosis, age, sex, study,pmi) |> 
  (\(df) {rownames(df) = df$sample;df})()|> 
  DataFrame()

colData(pm_w_2024_se_filt) <- colData(pm_w_2024_se_filt) |>
  as_tibble() |>
  dplyr::select(sample, cell_type, region, patient, diagnosis, age, sex, study,pmi) |> 
  (\(df) {rownames(df) = df$sample;df})()|> 
  DataFrame()

pm_combo_se <- cbind(pm_v_2019_se_filt, pm_w_2024_se_filt)

pm_combo_se <- pm_combo_se[,pm_combo_se$region == "PFC"] |> 
  adjust_abundance(
    .factor_of_interest = diagnosis,
    .factor_unwanted = study)

## Fix up PFC Obj. ---------
pm_combo_se$dev_stage <- case_when(
  pm_combo_se$age <= 12 ~ "Early/Late Childhood",
  pm_combo_se$age > 12 & pm_combo_se$age <= 20 ~ "Adolescence",
  pm_combo_se$age > 20 & pm_combo_se$age <= 60 ~ "Young/Middle Adulthood",
  pm_combo_se$age > 60 & pm_combo_se$age <= 100 ~ "Late Adulthood",
  TRUE ~ NA_character_
)

pm_combo_se$sex <- case_when(
  pm_combo_se$sex == "XY" ~ "M",
  pm_combo_se$sex == "XX" ~ "F",
  .default = pm_combo_se$sex
)

cell_cycle_score <- pm_combo_se |> 
  pivot_se(features = cell_cycle_genes) |> 
  group_by(.sample) |> 
  reframe(cell_cycle_score=median(counts_adjusted))

# adding in VST
assay(pm_combo_se,"vst") <- DESeq2::vst(assay(pm_combo_se,"counts_adjusted"))


pm_combo_se <- pm_combo_se[,!pm_combo_se$cell_type %in% c(
  "Neu-mat","Neu-NRGN-I","Neu-NRGN-II" 
)]

saveRDS(pm_combo_se,
        file = "./results/pfc/pm_combo_se.rds")

#pm_combo_se <- readRDS("./results/pfc/pm_combo_se.rds")

## Differential Expression --------

pm_combo_dev_res <- pivot_sample(pm_combo_se) |>
  distinct(cell_type,dev_stage) |>
  pmap(
    \(cell_type,dev_stage) {
      
      message(cell_type,dev_stage)
      
      se_sub <- pm_combo_se[, pm_combo_se$cell_type == cell_type & pm_combo_se$dev_stage == dev_stage]
      
      lvls <- c("TD", "ASD")
      
      covars <- c()
      if (length(unique(se_sub$sex)) > 1) covars <- c(covars, "sex")
      
      fm <- paste(
        "~ diagnosis + age + pmi",
        if (length(covars) > 0) paste("+", paste(covars, collapse = " + ")) else ""
      ) |>
        as.formula()
      
      
      res <- se_sub |> 
        identify_abundant() |> 
        keep_abundant() |> 
        (\(se){
          res <- se |> 
            test_differential_expression(
              fm,
              .abundance = "counts_adjusted",
              method = "DESeq2"
            ) |> 
            (\(se) se@metadata$tidybulk$DESeq2_fit)() |> 
            inner_join(
              tidybulk::pivot_transcript(se),
              by=c("transcript"=".feature")
            )
        })()  |>
        dplyr::mutate(
          cell_type = cell_type,
          dev_stage = dev_stage,
          n_td = length(se_sub$diagnosis[se_sub$diagnosis == lvls[1]]),
          n_asd = length(se_sub$diagnosis[se_sub$diagnosis == lvls[2]]),
          comparison = paste(lvls, collapse = " vs. "),
          formula = fm |> all.vars() |> paste(collapse = ","),
          study = "combined",
          level = "single_nuclei"
        )
      
      return(res)
    }
  ) |>
  bind_rows()

saveRDS(pm_combo_dev_res,file="./results/pfc/pm_combo_dev_res.rds")

## GSEA ---------------------------------
go_term_data <- {
  options(GO_ANNOTATION_URL = "https://ftp.ebi.ac.uk/pub/databases/GO/goa/HUMAN")
  fenr::fetch_go(species = "goa_human")
}

pfc_ranks <- pm_combo_dev_res |>
  mutate(combo=paste(cell_type,dev_stage,sep="_")) |> 
  mutate(combo=gsub("\\:","_int_",combo)) |> 
  mutate(
    rank_stat = sign(log2FoldChange) * -log10(pvalue)
  ) |> 
  (\(df) split(df, df$combo))() |>
  map(~{
    .x |>
      distinct(gene_name, rank_stat) |>
      deframe()
  }) |>
  (\(lst) lst[lengths(lst) > 10])()

pfc_gsea_res <- furrr::future_map(
  pfc_ranks,
  ~{
    run_fgsea(
      ranked_genes = .x,
      db = "GO",
      term_data =go_term_data,
      species = "goa_human",
      feature_col = "gene_symbol"
    )
  },
  .progress = TRUE) |>
  bind_rows(.id = "group")


pfc_gsea_res_sig <- pfc_gsea_res |>
  filter(
    size > 10,
    padj < 0.1
  ) 

## Save Data --------
saveRDS(pfc_gsea_res_sig,file="./results/pfc/pfc_gsea_res_sig.rds")
