# Combined PFC Analysis-----------------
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
pm_combo_se <- readRDS("./results/pfc/pm_combo_se.rds")
pfc_gsea_res_sig <- readRDS("./results/pfc/pfc_gsea_res_sig.rds")
pm_combo_dev_res <- readRDS("./results/pfc/pm_combo_dev_res.rds")

## No. of Cells/Dev Stage --------
pm_combo_se |>
  colData() |>
  as.data.frame() |> 
  dplyr::count(cell_type,dev_stage) |> 
  mutate(dev_stage = factor(dev_stage,levels=c(
    "Early/Late Childhood","Adolescence", "Young/Middle Adulthood"
  ) |> rev()
  )) |> 
  ggplot(aes(
    y=dev_stage,
    x=reorder(cell_type,n),
    fill=n
  ))+
 geom_tile(
    color = "black",
    linewidth = 0.5
  ) +
  geom_text(
    aes(
      label = n,
      color = n > max(n) / 1.5
    ),
    size = 4
  ) +
  scale_color_manual(
    values = c("TRUE" = "white", "FALSE" = "black"),
    guide = "none"
  ) +
  scale_fill_gradientn(
    colors = c("#F0F2F0","#000C40")
  ) +
  theme_custom() +
  theme(
    legend.position = "right",
    legend.title.position = "top"
  ) +
  labs(
    x = "",
    y = "",
    fill = "No. of Samples"
  )

## No. of DEGs ---------------

pm_combo_dev_res |> 
  filter(abs(log2FoldChange)>log2(1.5),pvalue<0.05) |> 
  dplyr::count(cell_type) |> 
  ggplot(aes(
    x=n,
    y=reorder(cell_type,n),
    fill=n
  ))+
  geom_col()+
  theme_custom() +
  scale_fill_gradientn(
    colors = c("#cce6e3", "#cbced6", "#000C40","#000C40")
  )+
  labs(
    y="",
    x="No. of DEGs",
    fill="No. of DEGs"
  )


## No. of DEGs/Dev Stage ------------
pm_combo_dev_res |>
  filter(abs(log2FoldChange) > log2(1.5), pvalue < 0.05) |>
  dplyr::count(cell_type, dev_stage) |>
  mutate(
    dev_stage = factor(
      dev_stage,
      levels = c(
        "Early/Late Childhood",
        "Adolescence",
        "Young/Middle Adulthood"
      )
    )
  ) |>
  group_by(cell_type) |> 
  mutate(bias=case_when(
    n[dev_stage =="Early/Late Childhood"] > n[dev_stage =="Young/Middle Adulthood"] ~ 1,
    n[dev_stage =="Early/Late Childhood"] < n[dev_stage =="Young/Middle Adulthood"] ~ 2
  )) |> 
  ungroup() |> 
  mutate(cell_type = fct_reorder(cell_type,bias)) |> 
  ggplot(aes(
    x = dev_stage,
    y = n,
    fill = n,
    group = cell_type
  )) +
  geom_line() +
  geom_point(
    shape = 21,
    size = 3
  ) +
  facet_wrap(~cell_type,nrow=2) +
  theme_custom() +
  scale_fill_gradientn(
    colors = palettes$andes_mint
  )+
  # theme(legend.position = "bottom",
  #       legend.title.position = "top")+
  labs(
    x="",
    y="No. of DEGs",
    fill="No. of DEGs"
  )

## Cluster GSEA Terms ----------
pfc_pathway_overlaps <- pfc_gsea_res_sig |> 
  separate_rows(leadingEdge,sep=",") |> 
  (\(df) split(df$leadingEdge,df$term_name))() |> 
  map(~.x |> unique()) |> 
  get_pairwise_overlaps() 


pfc_pathway_clusters <- pfc_pathway_overlaps |>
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
  filter(n_terms>2) |> 
  arrange(cluster,desc(degree)) 

pfc_pathway_clusters <- pfc_pathway_clusters |> 
  mutate(cluster_label = case_when(
    cluster == 1 ~ "GABAergic signaling",
    cluster == 2 ~ "Ribosome/translation",
    cluster == 3 ~ "Cadherin/catenin adherens junctions",
    cluster == 4 ~ "Catalytic spliceosome",
    cluster == 5 ~ "Glutamatergic signaling",
    cluster == 6 ~ "Spliceosome assembly",
    cluster == 7 ~ "G-protein signaling",
    cluster == 8 ~ "Calcium-regulated exocytosis",
    cluster == 9 ~ "Vesicle acidification",
    cluster == 10 ~ "Mitochondrial complex I",
    cluster == 11 ~ "ABC/lipid transporters",
    cluster == 12 ~ "Proteosome",
    cluster == 13 ~ "Small ribosomal subunit",
    cluster == 14 ~ "Voltage-gated potassium channels",
    cluster == 15 ~ "Transcription factor activity",
    cluster == 16 ~ "Translation initiation",
    # seems to overlap heavily with 7
    cluster == 17 ~ "G-protein signaling",
    cluster == 18 ~ " Type II interferon response",
    cluster == 19 ~ "Vocal/social behavior",
    cluster == 20 ~ "Cytokine production",
    cluster == 21 ~ "Microtubule complex",
    cluster == 22 ~ "Intraciliary transport",
    cluster == 23 ~ "Sodium transport"
  ))

pfc_gsea_res_sig_clust <- pfc_gsea_res_sig |> 
  inner_join(
    pfc_pathway_clusters,
    by = c("term_name" = "name")
  ) |> 
  separate(group,
           into = c("cell_type","dev_stage"),
           sep = "_",
           remove = F) 

## Top Trends per Cell Type/Dev Stage ---------
pfc_gsea_res_sig_clust |> 
  group_by(cell_type,dev_stage,cluster_label) |> 
  reframe(med_nes = median(NES)) |> 
  mutate(
    dev_stage = factor(
      dev_stage,
      levels = c(
        "Early/Late Childhood",
        "Adolescence",
        "Young/Middle Adulthood"
      )
    )
  ) |>
  ggplot(aes(
    x=reorder(cell_type,med_nes),
    y=reorder(cluster_label,med_nes),
    fill=med_nes
  ))+
  geom_tile()+
  theme_custom()+
  scale_fill_rb()+
  facet_grid(~dev_stage)+
  labs(
    x="",
    y="",
    fill="Median NES"
  )

### Focused Trends -----------
pfc_gsea_res_sig_clust |> 
  group_by(cell_type,dev_stage,cluster_label) |> 
  reframe(med_nes = median(NES)) |> 
  filter(cluster_label %in% c(
    "Spliceosome assembly",
    "Catalytic spliceosome",
    "G-protein signaling",
    "Cadherin/catenin adherens junctions",
    "Transcription factor activity",
    "GABAergic signaling",
    "Glutamatergic signaling",
    "Vesicle acidification"
  )) |> 
  mutate(
    dev_stage = factor(
      dev_stage,
      levels = c(
        "Early/Late Childhood",
        "Adolescence",
        "Young/Middle Adulthood"
      )
    )
  ) |>
  ggplot(aes(
    x=reorder(cell_type,med_nes),
    y=reorder(cluster_label,med_nes),
    fill=med_nes
  ))+
  geom_tile()+
  theme_custom()+
  scale_fill_rb()+
  facet_grid(~dev_stage)+
  theme(strip.text.x = element_text(size = 10))+
  labs(
    x="",
    y="",
    fill="Median NES"
  )
## Transcription factor trend ---------
# TFs appear to be downregulated in early childhood
tfs <- dorothea::dorothea_hs |> 
  filter(confidence %in% c("A","B","C","D")) |> 
  pull(tf) |> 
  unique()

tf_df <- pm_combo_se |> 
  pivot_se(features = tfs) |> 
  group_by(cell_type,patient) |> 
  reframe(med_vst = median(vst),
          dev_stage,
          diagnosis) |> 
  distinct()

tf_df |> 
  mutate(
    dev_stage = factor(
      dev_stage,
      levels = c(
        "Early/Late Childhood",
        "Adolescence",
        "Young/Middle Adulthood"
      )
    )
  ) |>
  ggplot(aes(
    x = dev_stage,
    y = med_vst,
    fill = diagnosis
  )) +
  geom_boxplot() +
  theme_custom() +
  facet_grid(~cell_type)+
  scale_fill_manual(values=blood_diag_cols)+
  theme(legend.position = "bottom",
        legend.title.position = "top")+
  labs(
    x="",
    y="No. of DEGs",
    fill="No. of DEGs"
  )



pfc_gsea_res_sig_clust |> 
  filter(cluster_label=="Transcription factor activity") |>
  separate_rows(leadingEdge,sep = ",") |>
  distinct(leadingEdge,cell_type) |>
  dplyr::count(leadingEdge) |>
  filter(n>3) |> view()
