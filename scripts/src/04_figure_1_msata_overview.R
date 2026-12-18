# Load Libraries -------------------
library(tidyverse)
library(tidybulk)
library(patchwork)
library(SummarizedExperiment)

invisible(lapply(
  list.files(path = "./scripts/bin/",
             pattern="*.R",full.names = TRUE),
  source))

### Import Data ------------------
gene_se <- readRDS("./results/qc/gene_se.rds")
isoform_se <- readRDS("./results/qc/isoform_se.rds")
microarray_se <- readRDS("./results/qc/microarray_se.rds")

pm_v_2019_se <- readRDS("./results/base_obj/pm_v_2019_se.rds")
pm_w_2024_se <- readRDS("./results/base_obj/pm_w_2024_se.rds")
bo_j_2023_se <- readRDS("./results/base_obj/bo_j_2023_se.rds")


# adjusted objects
child_se_adjusted  <- readRDS("./results/blood_dev/child_se_adjusted.rds")
mother_se_adjusted <- readRDS("./results/blood_dev/mother_se_adjusted.rds")

# Harmonise sex labels ------------------------─
harmonise_sex <- function(x) {
  dplyr::case_when(
    tolower(x) %in% c("male", "m", "xy")  ~ "Male",
    tolower(x) %in% c("female", "f", "xx") ~ "Female",
    TRUE                                    ~ "Not reported"
  )
}

# Harmonize Diagnosis --------------------
harmonise_diagnosis <- function(x) {
  dplyr::case_when(
    x == "TD"                                          ~ "TD",
    x %in% c("ASD", "ASD_LPS", "ASD_LTA", "ASD_NT",
             "ASD_15q11_13", "ASD_16p11_2_del",
             "ASD_16p11_2_dup")                       ~ "ASD",
    x %in% c("PDDNOS_LPS", "PDDNOS_LTA", "PDDNOS_NT") ~ "PDDNOS",
    x %in% c("NonTD", "NonTDMO")                      ~ "NonTD",
    x %in% c("ASDMO", "TDMO")                         ~ "Mother",
    TRUE                                               ~ "Other"
  )
}

#  Build a unified sample table --------

# Bulk RNA-seq (gene-level)
bulk_df <- gene_se |>
  tidybulk::pivot_sample() |>
  dplyr::select(.sample, tissue_group, diagnosis, sex, age,dev_stage) |>
  dplyr::mutate(
    modality    = "Bulk RNA-seq",
    sex_label   = harmonise_sex(sex),
    tissue_group = tissue_group,
    diagnosis = harmonise_diagnosis(diagnosis)
  )

# Isoform RNA-seq — same samples as bulk, add modality label only
# iso_df <- isoform_se |>
#   tidybulk::pivot_sample() |>
#   dplyr::select(.sample, tissue_group, diagnosis, sex, age) |>
#   dplyr::mutate(
#     modality  = "Isoform RNA-seq",
#     sex_label = harmonise_sex(sex),
#     diagnosis = harmonise_diagnosis(diagnosis)
#     
#   )

# Microarray
arr_df <- microarray_se |>
  tidybulk::pivot_sample() |>
  dplyr::select(.sample, tissue_group, diagnosis, sex, age,dev_stage) |>
  dplyr::mutate(
    modality  = "Microarray",
    sex_label = harmonise_sex(sex),
    diagnosis = harmonise_diagnosis(diagnosis)
    
  )

# snRNA-seq — deduplicate to unique patient per study/region
snrna_df <- list(
  pm_v_2019_se |>
    tidybulk::pivot_sample() |>
    dplyr::distinct(patient, study, .keep_all = TRUE) |>
    dplyr::mutate(tissue_group = "Brain: postmortem (snRNA-seq)"),
  pm_w_2024_se |>
    tidybulk::pivot_sample() |>
    dplyr::distinct(patient, study, .keep_all = TRUE) |>
    dplyr::mutate(tissue_group = "Brain: postmortem (snRNA-seq)")
) |>
  dplyr::bind_rows() |>
  dplyr::select(.sample, tissue_group, diagnosis, sex, age) |>
  dplyr::mutate(
    modality  = "snRNA-seq",
    sex_label = harmonise_sex(sex),
    diagnosis = harmonise_diagnosis(diagnosis)
  )|> 
  mutate(
    # map developmental stage for consistency with NGS
    dev_stage = case_when(
      age <= 6 ~ "Early Childhood",
      age > 6 & age <= 12 ~ "Late Childhood",
      age > 12 & age <= 20 ~ "Adolescence",
      age > 20 & age <= 40 ~ "Young Adulthood",
      age > 40 & age <= 60 ~ "Middle Adulthood",
      age > 60 & age <= 100 ~ "Late Adulthood"
    ),
    dev_stage = ifelse(is.na(dev_stage),"Not reported",dev_stage)
  )


combined_df <- dplyr::bind_rows(
  bulk_df, 
  #iso_df,
  arr_df,
  snrna_df) |>
  dplyr::mutate(
    modality    = factor(
      modality, 
      levels = c(
        "Bulk RNA-seq",
        #"Isoform RNA-seq", 
        "Microarray", 
        "snRNA-seq")),
    sex_label   = factor(
      sex_label, 
      levels = c("Male", "Female", "Not reported")),
    diagnosis   = diagnosis,
    dev_stage = ifelse(is.na(dev_stage),"Not reported",dev_stage),
    dev_stage = case_when(tissue_group %in% c(
      "Brain: in vitro neural" ,"Somatic cell lines","Brain: organoids","Pluripotent stem cells"
    ) ~ "in vitro",
    .default = dev_stage)
  ) 


p_sex       <- make_donut(combined_df, "sex_label",          sex_cols,       "Sex")
p_diagnosis <- make_donut(combined_df, "diagnosis",    diag_cols, "Diagnosis")
p_tissue    <- make_donut(combined_df, "tissue_group", tissue_cols |> scales::alpha(.5),    "Tissue")
p_dev    <- make_donut(combined_df, "dev_stage", dev_cols,    "Developmental Stage")

p_mode    <- make_donut(combined_df, "modality", modality_cols,    "Modality")

# for figure 2:
make_donut_highlight(combined_df |> 
                       mutate(is_rna = ifelse(
                         modality == "Bulk RNA-seq",
                         "Bulk RNA-seq",
                         "Other Modalities"
                       )), 
                     fill_var="is_rna", 
                     fill_vals=c(
                       "#99485380",
                       "grey30"
                     ), 
                     title="Modality",
                     highlight="Bulk RNA-seq",
                     explode = 0.5)+
  theme(legend.position = "bottom",
        legend.title.position = "top",
        legend.direction = "vertical")

# for figure 3:
make_donut_highlight(combined_df |> 
                       mutate(in_vitro=ifelse(
                         tissue_group %in% c(
                           "Brain: in vitro neural",
                           "Pluripotent stem cells",
                           "Brain: organoids"
                         ), "In Vitro", "Other Tissues"
                       )), 
                     fill_var="in_vitro", 
                     fill_vals=c(
                       "#80B0E0FF","grey30"
                     ),  
                     title="Model Type",
                     highlight="In Vitro",
                     explode = 0.5)+
  theme(legend.position = "bottom",
        legend.direction = "vertical")

# for figure 4:
make_donut_highlight(combined_df |> 
                       mutate(blood=ifelse(
                         (.sample %in% c(
                           colnames(child_se_adjusted),
                           colnames(mother_se_adjusted)
                         )),
                         "Blood",
                         "Other Tissues"
                         )), 
                     fill_var="blood", 
                     fill_vals=c(
                       "#802729FF","grey30"
                     ),  
                     title=NULL,
                     highlight="Blood",
                     explode = 0.5)+
  theme(legend.position = "bottom",
        legend.direction = "vertical")

# for figure 5:
make_donut_highlight(combined_df |> 
                       mutate(snrnaseq=ifelse(
                         tissue_group %in% c( "Brain: postmortem (snRNA-seq)"),
                         "Brain: postmortem (snRNA-seq)",
                         "Other Tissues"
                       )), 
                     fill_var= "snrnaseq", 
                     fill_vals=c(
                       "#8080A8FF","grey30"
                     ),  
                     title=NULL,
                     highlight= "Brain: postmortem (snRNA-seq)",
                     explode = 0.5)+
  theme(legend.position = "bottom",
        legend.direction = "vertical")

p_sex / p_diagnosis / p_tissue / p_dev / p_mode

# PFC image -------------
library(ggseg)
pfc_regions <- c(
  "superior frontal",
  "rostral middle frontal",
  "caudal middle frontal",
  "pars opercularis",
  "pars triangularis",
  "pars orbitalis",
  "lateral orbitofrontal",
  "frontal pole"
)

ggplot() +
  geom_brain(
    atlas = dk(),
    data = tibble::tibble(region = pfc_regions, pfc = TRUE),
    hemi = "left",
    view = "lateral",
    aes(fill = pfc)
  ) +
  scale_fill_manual(values = c("TRUE" = "#8080A8FF"), na.value = "grey95") +
  theme_void() +
  theme(legend.position = "none")+
  labs(
    #title="Velmeshev et al. 2019",
    title="Wamsley et al. 2024"
  )

# Isoforms by tissue --------
pivot_sample(isoform_se) |> 
  ggplot(aes(
    x=fct_reorder(tissue_group,isoform_per_gene,.fun = median),
    y=isoform_per_gene,
    fill=tissue_group))+
  geom_boxplot()+
  theme_custom()+
  guides(fill="none")+
  scale_fill_manual(values = tissue_cols)+
  labs(x="",y="No. of Isoforms Per Gene")+
  ggpubr::rotate_x_text(angle=60)

# Isoforms Per Sex -----------

pivot_sample(isoform_se) |> 
  mutate(sex=harmonise_sex(sex)) |> 
  ggplot(aes(
    y=fct_reorder(sex,isoform_per_gene,.fun = median),
    x=isoform_per_gene,
    fill=sex))+
  geom_boxplot()+
  theme_custom()+
  guides(fill="none")+
  scale_fill_manual(values = sex_cols|> scales::alpha(.7))+
  labs(y="",
       x="No. of Isoforms Per Gene")+
  ggpubr::rotate_x_text(angle=60)+
  facet_grid(tissue_group~.,
             space="free",
             scales="free")+
  theme(strip.text.y = element_text(angle = 0))

# Isoforms Per Dev Stage ------------
pivot_sample(isoform_se) |> 
  mutate(sex=harmonise_sex(sex),diagnosis=harmonise_diagnosis(diagnosis)) |> 
  filter(!is.na(dev_stage)) |> 
  ggplot(aes(
    y=fct_reorder(dev_stage,isoform_per_gene,.fun = median),
    x=isoform_per_gene,
    fill=dev_stage))+
  geom_boxplot()+
  theme_custom()+
  guides(fill="none")+
  scale_fill_manual(values = dev_cols |> scales::alpha(.7))+
  labs(y="",
       x="No. of Isoforms Per Gene")+
  ggpubr::rotate_x_text(angle=60)+
  facet_grid(tissue_group~.,
             space="free",
             scales="free")+
  theme(strip.text.y = element_text(angle = 0))

# Isforms Per Diagnosis ---------------
pivot_sample(isoform_se) |> 
  mutate(sex=harmonise_sex(sex),diagnosis=harmonise_diagnosis(diagnosis)) |> 
  ggplot(aes(
    y=fct_reorder(diagnosis,isoform_per_gene,.fun = median),
    x=isoform_per_gene,
    fill=diagnosis))+
  geom_boxplot()+
  theme_custom()+
  guides(fill="none")+
  scale_fill_manual(values = diag_cols |> scales::alpha(.7))+
  labs(y="",
       x="No. of Isoforms Per Gene")+
  ggpubr::rotate_x_text(angle=60)+
  facet_grid(tissue_group~.,
             space="free",
             scales="free")+
  theme(strip.text.y = element_text(angle = 0))


# Genes by tissue --------
pivot_sample(isoform_se) |> 
  #mutate(gene_detected=log2(gene_detected+1)) |> 
  ggplot(aes(
    x=fct_reorder(tissue_group,gene_detected,.fun = median),
    y=gene_detected,
    fill=tissue_group))+
  geom_boxplot()+
  theme_custom()+
  guides(fill="none")+
  scale_fill_manual(values = tissue_cols)+
  labs(x="",y="No. of Genes Detected")+
  ggpubr::rotate_x_text(angle=60)

# Genes Per Sex -----------

pivot_sample(isoform_se) |> 
  mutate(sex=harmonise_sex(sex)) |> 
  ggplot(aes(
    y=fct_reorder(sex,gene_detected,.fun = median),
    x=gene_detected,
    fill=sex))+
  geom_boxplot()+
  theme_custom()+
  guides(fill="none")+
  scale_fill_manual(values = sex_cols|> scales::alpha(.7))+
  labs(y="",
       x="No. of Genes Detected")+
  ggpubr::rotate_x_text(angle=60)+
  facet_grid(tissue_group~.,
             space="free",
             scales="free")+
  theme(strip.text.y = element_text(angle = 0))

# Genes Per Dev Stage ------------
pivot_sample(isoform_se) |> 
  mutate(sex=harmonise_sex(sex),diagnosis=harmonise_diagnosis(diagnosis)) |> 
  filter(!is.na(dev_stage)) |> 
  ggplot(aes(
    y=fct_reorder(dev_stage,gene_detected,.fun = median),
    x=gene_detected,
    fill=dev_stage))+
  geom_boxplot()+
  theme_custom()+
  guides(fill="none")+
  scale_fill_manual(values = dev_cols |> scales::alpha(.7))+
  labs(y="",
       x="No. of Genes Detected")+
  ggpubr::rotate_x_text(angle=60)+
  facet_grid(tissue_group~.,
             space="free",
             scales="free")+
  theme(strip.text.y = element_text(angle = 0))

# Genes Per Diagnosis ---------------
pivot_sample(isoform_se) |> 
  mutate(sex=harmonise_sex(sex),diagnosis=harmonise_diagnosis(diagnosis)) |> 
  ggplot(aes(
    y=fct_reorder(diagnosis,gene_detected,.fun = median),
    x=gene_detected,
    fill=diagnosis))+
  geom_boxplot()+
  theme_custom()+
  guides(fill="none")+
  scale_fill_manual(values = diag_cols |> scales::alpha(.7))+
  labs(y="",
       x="No. of Genes Detected")+
  ggpubr::rotate_x_text(angle=60)+
  facet_grid(tissue_group~.,
             space="free",
             scales="free")+
  theme(strip.text.y = element_text(angle = 0))

# Gene x Isoforms ---------------
pivot_sample(isoform_se) |> 
  mutate(sex=harmonise_sex(sex),diagnosis=harmonise_diagnosis(diagnosis)) |> 
  ggplot(aes(
    y=isoform_detected,
    x=gene_detected,
    color=isoform_detected*gene_detected))+
  geom_point()+
  theme_custom()+
  #guides(fill="none")+ 
  viridis::scale_color_viridis(discrete = F, option = "magma")+
  labs(y="No. of Isoforms Detected",
       x="No. of Genes Detected",
       color="No. of Genes * Isoforms Detected")+
  ggpubr::rotate_x_text(angle=60)+
  geom_abline(intercept = 0, slope = 1, color = "grey25", linetype = "dashed")+
  theme(strip.text.y = element_text(angle = 0))

pivot_sample(isoform_se) |> 
  mutate(sex=harmonise_sex(sex),diagnosis=harmonise_diagnosis(diagnosis)) |> 
  ggplot(aes(
    y=isoform_detected,
    x=gene_detected,
    color=tissue_group))+
  geom_point()+
  theme_custom()+
  #guides(fill="none")+ 
  #viridis::scale_color_viridis(discrete = F, option = "magma")+
  scale_color_manual(values=tissue_cols)+
  labs(y="No. of Isoforms Detected",
       x="No. of Genes Detected",
       color="")+
  ggpubr::rotate_x_text(angle=60)+
  geom_abline(intercept = 0, slope = 1, color = "grey25", linetype = "dashed")+
  theme(strip.text.y = element_text(angle = 0))

# Gene Coverage ---------------

as.data.frame(
  list(Microarray = (microarray_se |> 
    (\(se){
      se <- se[na.omit(assay(se)) |> rownames(),]
      assay(se,"exp_nonneg") <- assay(se,"exp")+abs(assay(se) |> min(na.rm = T))
      assay(se,"log") <- log2(assay(se,"exp_nonneg")+1)
      se
    })() |> nrow()),
  "Bulk RNA-seq"= (gene_se |> nrow())
))


data.frame(
  modality=c("Microarray","Bulk RNA-seq","snRNA-seq"),
  n=c(
    (microarray_se |> 
       (\(se){
         se <- se[na.omit(assay(se)) |> rownames(),]
         assay(se,"exp_nonneg") <- assay(se,"exp")+abs(assay(se) |> min(na.rm = T))
         assay(se,"log") <- log2(assay(se,"exp_nonneg")+1)
         se
       })() |> nrow()),
    (gene_se |> nrow()),
    (Reduce(intersect,
            list(
              rownames(bo_j_2023_se),
              rownames(pm_v_2019_se),
              rownames(pm_w_2024_se)
            )) |> length())
  )
) |> 
  ggplot(aes(
    x=n,
    y=reorder(modality,n),
    fill=modality
  ))+
  geom_col()+
  theme_custom()+
  scale_fill_manual(values=modality_cols |> scales::alpha(.7))+
  guides(fill="none")+
  labs(
    x="No. of Genes",
    y="",
    fill="Modality"
  )


library(ComplexUpset)

gene_overlap <- list(
  "Microarray"=(microarray_se |> 
                  (\(se){
                    se <- se[na.omit(assay(se)) |> rownames(),]
                    assay(se,"exp_nonneg") <- assay(se,"exp")+abs(assay(se) |> min(na.rm = T))
                    assay(se,"log") <- log2(assay(se,"exp_nonneg")+1)
                    se
                  })() |> rowData() |> as.data.frame() |> pull(gene_name)),
  "Bulk RNA-seq"=(gene_se |> rowData() |> as.data.frame() |> pull(gene_name)),
  "snRNA-seq"=Reduce(intersect,
                     list(
                       rownames(bo_j_2023_se),
                       rownames(pm_v_2019_se),
                       rownames(pm_w_2024_se)
                     )) ) |>
  UpSetR::fromList() |>
  as.data.frame()

ComplexUpset::upset(data = gene_overlap,intersect = names(gene_overlap),
                    name = "",
                    width_ratio = 0.4,
                    min_size = 1,)

# PCA of Omics Datasets --------

gene_se |> 
  (\(se){
    assay(se,"log") <- log2(assay(se,"counts")+1)
    se
  })() |>
  reduce_dimensions(top = 1000,method = "pca",.abundance=log) |>
  pivot_sample() |> 
  ggplot(aes(
    x=PC1,
    y=PC2,
    color=tissue_group
  ))+
  geom_point()+
  theme_custom()+
  scale_color_manual(values = tissue_cols |> scales::alpha(.7))+
  labs(
    color=""
  )

microarray_se |> 
  (\(se){
    se <- se[na.omit(assay(se)) |> rownames(),]
    assay(se,"exp_nonneg") <- assay(se,"exp")+abs(assay(se) |> min(na.rm = T))
    assay(se,"log") <- log2(assay(se,"exp_nonneg")+1)
    se
  })() |> 
  reduce_dimensions(top = 1000,method = "pca",.abundance=log) |>
  pivot_sample() |> 
  ggplot(aes(
    x=PC1,
    y=PC2,
    color=tissue_group
  ))+
  geom_point()+
  theme_custom()+
  scale_color_manual(values = tissue_cols)+
  labs(
    color=""
  )

# PCA By Study --------------

# Old: Barplots -----------
combined_df |>
  dplyr::count(tissue_group, modality) |>
  group_by(tissue_group) |> 
  mutate(sum=sum(n)) |> 
  ungroup() |> 
  ggplot(aes(x = n,
             y = reorder(tissue_group, sum),
             fill = modality)) +
  geom_col(position = "stack") +
  scale_fill_manual(values = modality_cols) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(
    x    = "No. of samples",
    y    = NULL,
    fill = "Modality",
    title = "Samples per tissue group"
  ) +
  theme_custom() +
  theme(legend.position = "right")


combined_df |>
  dplyr::count(tissue_group, sex_label) |>
  group_by(tissue_group) |> 
  mutate(sum=sum(n)) |> 
  ungroup() |> 
  ggplot(aes(x = n,
             y = reorder(tissue_group, sum),
             fill = sex_label)) +
  geom_col(position = "stack") +
  scale_fill_manual(values = sex_cols) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(
    x    = "No. of samples",
    y    = NULL,
    fill = "Sex",
    title = "Samples per tissue group"
  ) +
  theme_custom() +
  theme(legend.position = "right")


combined_df |>
  dplyr::count(tissue_group, diagnosis) |>
  group_by(tissue_group) |> 
  mutate(sum=sum(n)) |> 
  ungroup() |> 
  ggplot(aes(x = n,
             y = reorder(tissue_group, sum),
             fill = diagnosis)) +
  geom_col(position = "stack") +
  scale_fill_manual(values = diag_cols) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(
    x    = "No. of samples",
    y    = NULL,
    fill = "Diagnosis",
    title = "Samples per tissue group"
  ) +
  theme_custom() +
  theme(legend.position = "right")

