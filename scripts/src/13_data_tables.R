# Data Tables ---------
## Load Libraries -----------
library(tidyverse)
library(tidybulk)

## Load Data -----------
# microarray
microarray_se <- readRDS("./results/qc/microarray_se.rds")

# bulk RNA-seq
gene_se <- readRDS("./results/qc/gene_se.rds")

# pseudobulked snRNA-seq
pm_v_2019_se <- readRDS("./results/base_obj/pm_v_2019_se.rds")
pm_w_2024_se <- readRDS("./results/base_obj/pm_w_2024_se.rds")
bo_j_2023_se <- readRDS("./results/base_obj/bo_j_2023_se.rds")

## No. of Studies/Samples -------------

data_tbl <- bind_rows(
  
  # microarray data
  microarray_se |> 
    pivot_sample() |> 
    # fix Kong et al.
    mutate(study = case_when(
      grepl("Kong et al. 2012",study) ~ "Kong et al. 2012",
      .default = study
    )) |> 
    group_by(study) |> 
    reframe(
      n_samples=n_distinct(.sample),
      tissue=paste(unique(tissue),collapse = ", "),
      tissue_group=paste(unique(tissue_group),collapse = ", "),
      diagnoses=paste(unique(diagnosis),collapse = ", "),
      
    ) |> 
    inner_join(
      microarray_se |> 
        pivot_sample() |>  
        # fix Kong et al.
        mutate(study = case_when(
          grepl("Kong et al. 2012",study) ~ "Kong et al. 2012",
          .default = study
        )) |>
        dplyr::count(study,diagnosis) |> 
        pivot_wider(
          names_from = "diagnosis",
          values_from = "n"),
      by="study") |> 
    mutate(modality = "Microarray"),
  
  # bulk RNA-seq data
  gene_se |> 
    pivot_sample() |> 
    group_by(study) |> 
    reframe(
      n_samples=n_distinct(.sample),
      tissue=paste(unique(tissue),collapse = ", "),
      tissue_group=paste(unique(tissue_group),collapse = ", "),
      diagnoses=paste(unique(diagnosis),collapse = ", "),
      
    ) |> 
    inner_join(
      gene_se |> 
        pivot_sample() |> 
        dplyr::count(study,diagnosis) |> 
        pivot_wider(
          names_from = "diagnosis",
          values_from = "n"),
      by="study") |> 
    mutate(modality = "Bulk RNA-seq"),
  
  # Velmeshev et al. postmortem brain snRNA-seq
  pm_v_2019_se |> 
    pivot_sample() |> 
    distinct(patient,diagnosis,study,region) |> 
    group_by(study) |> 
    reframe(
      n_samples=n_distinct(patient),
      diagnoses=paste(unique(diagnosis),collapse = ", "),
      tissue=paste(unique(region),collapse = ", ")
    ) |> 
    inner_join(
      pm_v_2019_se |> 
        pivot_sample() |> 
        distinct(patient,diagnosis,study) |> 
        dplyr::count(study,diagnosis) |> 
        pivot_wider(
          names_from = "diagnosis",
          values_from = "n"),
      by="study")  |> 
    mutate(modality = "snRNA-seq"),
  
  # Wamsley et al. postmortem brain snRNA-seq
  pm_w_2024_se |> 
    pivot_sample() |> 
    distinct(patient,diagnosis,study,region) |> 
    group_by(study) |> 
    reframe(
      n_samples=n_distinct(patient),
      diagnoses=paste(unique(diagnosis),collapse = ", "),
      tissue=paste(unique(region),collapse = ", ")
    ) |> 
    inner_join(
      pm_w_2024_se |> 
        pivot_sample() |> 
        distinct(patient,diagnosis,study) |> 
        dplyr::count(study,diagnosis) |> 
        pivot_wider(
          names_from = "diagnosis",
          values_from = "n"),
      by="study")  |> 
    mutate(modality = "snRNA-seq"),
  
  # Jourdan et al.- brain organoid snRNA-seq
  bo_j_2023_se |> 
    pivot_sample() |> 
    distinct(patient,diagnosis,study,region) |> 
    group_by(study) |> 
    reframe(
      n_samples=n_distinct(patient),
      diagnoses=paste(unique(diagnosis),collapse = ", "),
      tissue=paste(unique(region),collapse = ", ")
    ) |> 
    inner_join(
      bo_j_2023_se |> 
        pivot_sample() |> 
        distinct(patient,diagnosis,study) |> 
        dplyr::count(study,diagnosis) |> 
        pivot_wider(
          names_from = "diagnosis",
          values_from = "n"),
      by="study")  |> 
    mutate(modality = "snRNA-seq")
  
) |> view()

### Stats --------
# No. of Studies
data_tbl |> 
  filter(modality !="snRNA-seq") |> 
  pull(study) |> 
  unique() |> 
  length()

# No. of Samples
data_tbl |> 
  filter(modality!="snRNA-seq") |> 
  pull(n_samples) |> 
  sum()

## Save Data -----------
write_csv(data_tbl,file = "./results/supplemental/datasets.csv")
write_csv(data_tbl,file = "./img/datasets.csv")
