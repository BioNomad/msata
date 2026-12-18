# Single-Nuclei Preprocessing -----------------
  
## Setup -----------------
  
### Libraries and Scripts Required -----------------

library(tidyverse)
library(tidybulk)
library(openxlsx)
library(janitor)
library(ggpubr)
library(ggridges)
library(ggsci)
library(ggh4x)
library(scales)
library(patchwork)
library(SummarizedExperiment)
library(biomaRt)
library(GEOquery)
library(ggsci)
library(furrr)

invisible(lapply(
  list.files(path = "./scripts/bin/",
             pattern="*.R",full.names = TRUE),
  source))


### Import Data -----------------

pb_counts_pm_v_2019 <- readRDS("./results/pm_pb_data/pb_counts_pm_v_2019_f.rds")

pb_counts_pm_w_2024 <- readRDS("./results/pm_pb_data/pb_counts_pm_w_2024_f.rds")

pb_counts_bo_j_2023 <- readRDS("./results/pm_pb_data/pb_counts_bo_j_2023_f.rds")

# Load Supplement
pm_v_2019_sup <- readRDS("./results/pm_pb_data/pm_v_2019_sup.rds")

pm_w_2024_sup <- readRDS("./results/pm_pb_data/pm_w_2024_sup.rds")


### Convert To SE -----------------

pb_counts_pm_v_2019_meta <- data.frame(
  sample=pb_counts_pm_v_2019 |> colnames()
) |> 
  separate(sample,
           into = c("cell_type","region","patient","diagnosis"),
           sep = "_",
           remove = F) |> 
  left_join(pm_v_2019_sup |> 
              mutate(patient=as.character(patient)),
            by="patient") |> 
  mutate(age=as.numeric(age),
         pmi=as.numeric(pmi),
         study="Velmeshev et al. 2019",
         diagnosis=case_when(
           diagnosis=="Control" ~ "TD",
           .default = diagnosis
         )) |> 
  (\(df){
    rownames(df)=df$sample
    df
  })() 

pb_counts_pm_w_2024_meta <- data.frame(
  sample=pb_counts_pm_w_2024 |> colnames()
) |> 
  separate(sample,
           into = c("cell_type","region","patient","diagnosis"),
           sep = "_",
           remove = F) |> 
  mutate(region=gsub("\\/","_",region),
         region=case_when(
           region == "BA4_6" ~ "PMC/pMC",
           region == "BA9" ~ "PFC",
           .default = region)) |> 
  left_join(pm_w_2024_sup,
            by="patient") |> 
  mutate(age=as.numeric(age),
         pmi=as.numeric(pmi),
         study="Wamsley et al. 2024",
         diagnosis=case_when(
           diagnosis=="CTL" ~ "TD",
           .default = diagnosis
         )) |> 
  (\(df){
    rownames(df)=df$sample
    df
  })() 

pb_counts_bo_j_2023_meta <- data.frame(
  sample=pb_counts_bo_j_2023 |> colnames()
) |> 
  separate(sample,
           into = c("cell_type","day","patient","diagnosis"),
           sep = "_",
           remove = F) |> 
  mutate(region="Organoid") |>
  mutate(study="Jourdon et al. 2023",
         diagnosis=case_when(
           diagnosis=="Control" ~ "TD",
           .default = diagnosis
         )) |> 
  (\(df){
    rownames(df)=df$sample
    df
  })()

# ensure sample order matches and stop if it does not
# Velmeshev 2019
stopifnot(all(rownames(pb_counts_pm_v_2019_meta) == colnames(pb_counts_pm_v_2019)))

# Wamsely 2024
stopifnot(all(rownames(pb_counts_pm_w_2024_meta) == colnames(pb_counts_pm_w_2024)))

# Jourdan 2023
stopifnot(all(rownames(pb_counts_bo_j_2023_meta) == colnames(pb_counts_bo_j_2023)))

# Create SE objects
pm_v_2019_se <- SummarizedExperiment(
  assays = list(counts=pb_counts_pm_v_2019),
  colData = pb_counts_pm_v_2019_meta
)

pm_w_2024_se <- SummarizedExperiment(
  assays = list(counts=pb_counts_pm_w_2024),
  colData = pb_counts_pm_w_2024_meta
)

# Remove sample from BA44_45 given low representation 
pm_w_2024_se <- pm_w_2024_se[,pm_w_2024_se$region != "BA44_45"]

bo_j_2023_se <- SummarizedExperiment(
  assays = list(counts=pb_counts_bo_j_2023),
  colData = pb_counts_bo_j_2023_meta
)


## Save Data -----------------

# save the se objects
saveRDS(bo_j_2023_se,file="./results/base_obj/bo_j_2023_se.rds")
saveRDS(pm_v_2019_se,file="./results/base_obj/pm_v_2019_se.rds")
saveRDS(pm_w_2024_se,file="./results/base_obj/pm_w_2024_se.rds")
