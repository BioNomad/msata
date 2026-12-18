# GWAS Expression Preprocessing -----------------

## Setup -----------------

### Libraries and Scripts Required -----------------
library(tidyverse)
library(tidybulk)
library(SummarizedExperiment)
library(furrr)
library(factoextra)


invisible(lapply(
  list.files(path = "./scripts/bin/",
             pattern="*.R",full.names = TRUE),
  source))

### Import Data -----------------
gene_se       <- readRDS("./results/qc/gene_se.rds")
isoform_se    <- readRDS("./results/qc/isoform_se.rds")
microarray_se <- readRDS("./results/qc/microarray_se.rds")

# SFARI
sfari <- read.csv("./results/sfari/SFARI-Gene_genes_07-12-2026release_08-06-2026export.csv")
sfari_genes <- sfari$gene.symbol |> unique()


# Msigdbr
msig <- msigdbr::msigdbr(species = "human",collection = "C5")

## GWAS Genes -----------------
gwas_genes <- get_gwas("autism") |>
  pull(MAPPED_GENE) |>
  unique()

## Picking k Clusters ----------------

fviz_nbclust(
  gene_se[rowData(gene_se)$gene_name %in% sfari_genes, ] |>
    pivot_se() |>
    group_by(tissue, gene_name) |>
    summarise(
      med_exp = median(log2(counts + 1), na.rm = TRUE),
      .groups = "drop"
    ) |>
    group_by(gene_name) |>
    mutate(z = scale(med_exp)[, 1]) |>
    ungroup() |>
    filter(!is.na(z)) |>
    dplyr::select(tissue, gene_name, z) |>
    tidyr::pivot_wider(
      names_from = gene_name,
      values_from = z
    ) |>
    tibble::column_to_rownames("tissue") |>
    as.matrix() |>
    (\(x) x[rowSums(is.na(x)) == 0, ])(),
  kmeans,
  method = "gap_stat",
  verbose = T,
  print.summary = T,
  nboot = 100,
  barfill = "#C2697FFF",
  barcolor = "#C2697FFF",
  linecolor = "#C2697FFF"
)+
  theme_custom()+
  labs(
    title="ASD Rare Variants"
  )


fviz_nbclust(
  gene_se[rowData(gene_se)$gene_name %in% gwas_genes, ] |>
    pivot_se() |>
    group_by(tissue, gene_name) |>
    summarise(
      med_exp = median(log2(counts + 1), na.rm = TRUE),
      .groups = "drop"
    ) |>
    group_by(gene_name) |>
    mutate(z = scale(med_exp)[, 1]) |>
    ungroup() |>
    filter(!is.na(z)) |>
    dplyr::select(tissue, gene_name, z) |>
    tidyr::pivot_wider(
      names_from = gene_name,
      values_from = z
    ) |>
    tibble::column_to_rownames("tissue") |>
    as.matrix() |>
    (\(x) x[rowSums(is.na(x)) == 0, ])() |> t(),
  kmeans,
  method = "gap_stat",
  k.max = 10,
  verbose = T,
  print.summary = T,
  nboot = 100,
  #maxSE=list(method = "firstmax", SE.factor = 1),
  barfill = "#C2697FFF",
  barcolor = "#C2697FFF",
  linecolor = "#C2697FFF"
)+
  theme_custom()+
  labs(
    title="ASD Common Variants"
  )


## GWAS Clusters -----------------
gwas_groups <- cluster_se_genes(
  se    = gene_se,
  genes = gwas_genes,
  k     = 3L
)

## SFARI Clusters ----------------
sfari_groups <- cluster_se_genes(
  se    = gene_se,
  genes = sfari_genes,
  k     = 3L
)

## Enrichment -----------------
gwas_gene_lst <- gwas_groups |>
  mutate(cluster = paste("Cluster", cluster)) |>
  (\(df) split(df, df$cluster))() |>
  map(~ pull(.x, gene))

sfari_gene_lst <- sfari_groups |>
  mutate(cluster = paste("Cluster", cluster)) |>
  (\(df) split(df, df$cluster))() |>
  map(~ pull(.x, gene))

# Fetch term data once in main session
options(timeout = 10000)
go_term_data <- {
  options(GO_ANNOTATION_URL = "https://ftp.ebi.ac.uk/pub/databases/GO/goa/HUMAN")
  fenr::fetch_go(species = "goa_human")
}

gwas_gene_enr <- map(names(gwas_gene_lst),~{
  run_fenr(
    selected_genes = gwas_gene_lst[[.x]],
    universe_genes = unique(rowData(gene_se)$gene_name),
    db          = "GO",
    term_data = go_term_data,
    species     = "goa_human",
    feature_col = "gene_symbol"
  ) |> 
    mutate(cluster=.x)
}) |> 
  bind_rows(.id = "group")

gwas_gene_enr <- gwas_gene_enr |> 
  filter(p_adjust<0.1,
         n_with_sel>5,
         N_with<1000)

sfari_gene_enr <- map(names(sfari_gene_lst),~{
  run_fenr(
    selected_genes = sfari_gene_lst[[.x]],
    universe_genes = unique(rowData(gene_se)$gene_name),
    db          = "GO",
    term_data = go_term_data,
    species     = "goa_human",
    feature_col = "gene_symbol"
  ) |> 
    mutate(cluster=.x)
}) |> 
  bind_rows(.id = "group")

sfari_gene_enr <- sfari_gene_enr |> 
  filter(p_adjust<0.1,
         n_with_sel>5,
         N_with<1000)

## No MHC Sensitivity Test --------
gwas_gene_no_mhc <- gwas_gene_lst |> map(~{.x[!grepl("^HLA",.x)]})

gwas_gene_no_mhc_enr <- map(names(gwas_gene_no_mhc),~{
  run_fenr(
    selected_genes = gwas_gene_no_mhc[[.x]],
    universe_genes = unique(rowData(gene_se)$gene_name),
    db          = "GO",
    term_data = go_term_data,
    species     = "goa_human",
    feature_col = "gene_symbol"
  ) |> 
    mutate(cluster=.x)
}) |> 
  bind_rows(.id = "group") |> 
  filter(p_adjust<0.1,
         n_with_sel>5,
         N_with<1000)


sfari_gene_no_mhc <- sfari_gene_lst |> map(~{.x[!grepl("^HLA",.x)]})

sfari_gene_no_mhc_enr <- map(names(sfari_gene_no_mhc),~{
  run_fenr(
    selected_genes = sfari_gene_no_mhc[[.x]],
    universe_genes = unique(rowData(gene_se)$gene_name),
    db          = "GO",
    term_data = go_term_data,
    species     = "goa_human",
    feature_col = "gene_symbol"
  ) |> 
    mutate(cluster=.x)
}) |> 
  bind_rows(.id = "group") |> 
  filter(p_adjust<0.1,
         n_with_sel>5,
         N_with<1000)


## HPA Cell-Type Expression -----------------
hpa <- read_tsv("./data/rna_single_cell_type.tsv")

hpa_gwas_summary <- hpa |>
  left_join(gwas_groups, by = c("Gene name" = "gene")) |>
  filter(`Gene name` %in% gwas_groups$gene) |>
  group_by(`Cell type`, cluster) |>
  reframe(med = median(nCPM)) |>
  group_by(cluster) |>
  arrange(desc(med)) |>
  #slice_head(n = 10) |>
  ungroup() |>
  mutate(cluster = paste("Cluster", cluster))

hpa_sfari_summary <- hpa |>
  left_join(sfari_groups, by = c("Gene name" = "gene")) |>
  filter(`Gene name` %in% sfari_groups$gene) |>
  group_by(`Cell type`, cluster) |>
  reframe(med = median(nCPM)) |>
  group_by(cluster) |>
  arrange(desc(med)) |>
  #slice_head(n = 10) |>
  ungroup() |>
  mutate(cluster = paste("Cluster", cluster))

## HPA No MHC --------------

hpa_gwas_no_mhc_summary <- hpa |>
  inner_join(gwas_groups |> 
               filter(!grepl("^HLA",gene)), 
             by = c("Gene name" = "gene")) |>
  filter(`Gene name` %in% (gwas_groups |>
                             filter(!grepl("^HLA",gene)) |> 
                             pull(gene))) |>
  group_by(`Cell type`, cluster) |>
  reframe(med = median(nCPM)) |>
  group_by(cluster) |>
  arrange(desc(med)) |>
  slice_head(n = 10) |>
  ungroup() |>
  mutate(cluster = paste("Cluster", cluster)) 

hpa_sfari_no_mhc_summary <- hpa |>
  inner_join(sfari_groups |> 
               filter(!grepl("^HLA",gene)),
             by = c("Gene name" = "gene")) |>
  filter(`Gene name` %in% (sfari_groups |> 
                             filter(!grepl("^HLA",gene)) |>
                             pull(gene))) |>
  group_by(`Cell type`, cluster) |>
  reframe(med = median(nCPM)) |>
  group_by(cluster) |>
  arrange(desc(med)) |>
  slice_head(n = 10) |>
  ungroup() |>
  mutate(cluster = paste("Cluster", cluster)) 

## Blood Cells -------------------
blood_immune_cells <- c(
  "cDC",
  "monocytes",
  "Kupffer cells",
  "Microglia",
  "B-cells",
  "Macrophages",
  "Megakaryocyte progenitors",
  "T-cells",
  "Hematopoietic stem cells",
  "Plasma cells",
  "Erythrocyte progenitors",
  "Mast cells",
  "NK-cells",
  "Monocyte progenitors",
  "Thymocytes",
  "pDCs",
  "Innate lymphoid cells",
  "Neutrophil progenitors",
  "Neutrophils",
  "Megakaryocyte-Erythroid progenitors",
  "Megakaryocytes",
  "Platelets",
  "Erythrocytes",
  "Hofbauer cells"
)

brain_cells <- c(
  "Brain inhibitory neurons",
  "Brain excitatory neurons",
  "Other brain neurons",
  "Oligodendrocyte progenitor cells",
  "Astrocytes",
  "Oligodendrocytes",
  "Ependymal cells",
  "Microglia",
  "Bergmann glia",
  "Choroid plexus epithelial cells",
  "Müller glia",
  "Schwann cells",
  "Pericytes"
)


hpa_sfari_gen_summary <- hpa |>
  filter(`Gene name` %in% unique(unlist(sfari_gene_lst))) |>
  group_by(`Cell type`) |>
  reframe(med = median(nCPM)) 

hpa_gwas_gen_summary <- hpa |>
  filter(`Gene name` %in% unique(unlist(gwas_gene_lst))) |>
  group_by(`Cell type`) |>
  reframe(med = median(nCPM)) 

hpa_gwas_summary |>
  dplyr::filter(`Cell type` %in% blood_immune_cells) |> 
  view()


hpa_gwas_summary |>
  dplyr::filter(`Cell type` %in% blood_immune_cells) |> 
  view()

hpa_gwas_summary |>
  dplyr::filter(`Cell type` %in% blood_immune_cells) |>   
  filter(cluster=="Cluster 1") |> 
  ggplot(aes(
    x=med,
    y=reorder(`Cell type`,med)))+
  geom_col()+
  theme_custom()+
  labs(
    title = "GWAS - C1"
  )

hpa_gwas_gen_summary |>
  dplyr::filter(`Cell type` %in% blood_immune_cells) |>   
  ggplot(aes(
    x=med,
    y=reorder(`Cell type`,med)))+
  geom_col()+
  theme_custom()+
  labs(
    title = "GWAS"
  )


hpa_sfari_gen_summary |>
  dplyr::filter(`Cell type` %in% blood_immune_cells) |>   
  ggplot(aes(
    x=med,
    y=reorder(`Cell type`,med)))+
  geom_col()+
  theme_custom()+
  labs(
    title = "SFARI"
  )

hpa_gaba_diff_gwas_summary <- hpa |>
  filter(`Gene name` %in% c(
    msig |> 
      filter(gs_name == "GOBP_SYNAPTIC_TRANSMISSION_GABAERGIC") |> 
      pull(gene_symbol)
  )) |>
  group_by(`Cell type`) |>
  reframe(med = median(nCPM)) 

hpa_glut_diff_gwas_summary <- hpa |>
  filter(`Gene name` %in% c(
    msig |> 
      filter(gs_name == "GOBP_SYNAPTIC_TRANSMISSION_GLUTAMATERGIC") |> 
      pull(gene_symbol)
  )) |>
  group_by(`Cell type`) |>
  reframe(med = median(nCPM)) 

"GOCC_SYNAPSE" |>
  (\(term){
    hpa |>
      filter(`Gene name` %in% c(
        msig |> 
          filter(gs_name == term) |> 
          pull(gene_symbol)
      )) |>
      group_by(`Cell type`) |>
      reframe(med = median(nCPM)) |> 
      filter(`Cell type` %in% blood_immune_cells) |>
      ggplot(aes(
        x=med,
        y=reorder(`Cell type`,med)))+
      geom_col()+
      theme_custom()+
      labs(title=term)
    })()


"GOCC_IMMUNOLOGICAL_SYNAPSE" |>
  (\(term){
    hpa |>
      filter(`Gene name` %in% c(
        msig |> 
          filter(gs_name == term) |> 
          pull(gene_symbol)
      )) |>
      group_by(`Cell type`) |>
      reframe(med = median(nCPM)) |> 
      filter(`Cell type` %in% brain_cells) |>
      ggplot(aes(
        x=med,
        y=reorder(`Cell type`,med)))+
      geom_col()+
      labs(title=term)
  })()


"GOCC_EXCITATORY_SYNAPSE" |>
  (\(term){
    hpa |>
      filter(`Gene name` %in% c(
        msig |> 
          filter(gs_name == term) |> 
          pull(gene_symbol)
      )) |>
      group_by(`Cell type`) |>
      reframe(med = median(nCPM)) |> 
      filter(`Cell type` %in% blood_immune_cells) |>
      view()
  })()
## Save Data -----------------
saveRDS(gwas_groups,    "./results/gwas/gwas_groups.rds")
saveRDS(sfari_groups,   "./results/gwas/sfari_groups.rds")

saveRDS(gwas_gene_enr,  "./results/gwas/gwas_gene_enr.rds")
saveRDS(sfari_gene_enr, "./results/gwas/sfari_gene_enr.rds")

saveRDS(gwas_gene_no_mhc_enr,  "./results/gwas/gwas_gene_no_mhc_enr.rds")
saveRDS(sfari_gene_no_mhc_enr, "./results/gwas/sfari_gene_no_mhc_enr.rds")

saveRDS(gwas_gene_lst,  "./results/gwas/gwas_gene_lst.rds")
saveRDS(sfari_gene_lst, "./results/gwas/sfari_gene_lst.rds")

saveRDS(hpa_gwas_summary,  "./results/gwas/hpa_gwas_summary.rds")
saveRDS(hpa_sfari_summary, "./results/gwas/hpa_sfari_summary.rds")

saveRDS(hpa_gwas_no_mhc_summary,  "./results/gwas/hpa_gwas_no_mhc_summary.rds")
saveRDS(hpa_sfari_no_mhc_summary, "./results/gwas/hpa_sfari_no_mhc_summary.rds")
