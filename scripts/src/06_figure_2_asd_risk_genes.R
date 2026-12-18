# ASD Risk Gene Analysis ----------------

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

# SFARI
sfari <- read.csv("./results/sfari/SFARI-Gene_genes_07-12-2026release_08-06-2026export.csv")
sfari_genes <- sfari$gene.symbol |> unique()


gwas_groups       <- readRDS("./results/gwas/gwas_groups.rds")
sfari_groups      <- readRDS("./results/gwas/sfari_groups.rds")


gwas_gene_enr     <- readRDS("./results/gwas/gwas_gene_enr.rds")
sfari_gene_enr    <- readRDS("./results/gwas/sfari_gene_enr.rds")

gwas_gene_lst     <- readRDS("./results/gwas/gwas_gene_lst.rds")
sfari_gene_lst    <- readRDS("./results/gwas/sfari_gene_lst.rds")

gwas_genes <- unlist(gwas_gene_lst)
sfari_genes <- unlist(sfari_gene_lst)

hpa_gwas_summary  <- readRDS("./results/gwas/hpa_gwas_summary.rds")
hpa_sfari_summary <- readRDS("./results/gwas/hpa_sfari_summary.rds")

gwas_dotplot_data <- readRDS("./results/gwas/gwas_dotplot_data.rds")
sfari_dotplot_data <- readRDS("./results/gwas/sfari_dotplot_data.rds")

## GWAS Clusters -------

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
  (\(x) x[rowSums(is.na(x)) == 0, ])() |>
  (\(x)
   pheatmap::pheatmap(
     x,
     scale = "none",
     clustering_distance_rows = "correlation",
     clustering_distance_cols = "correlation",
     clustering_method = "ward.D2",
     color = colorRampPalette(c("#101563","white","#6b0e20"))(50),
     border_color = NA,
     show_colnames = F,
     main="ASD - Common Variants",
     treeheight_row = 0,
     treeheight_col = 0 ,
     
     annotation_col =
       gwas_groups |>
       dplyr::select(gene, Cluster = cluster) |>
       dplyr::filter(gene %in% colnames(x)) |>
       mutate(Cluster = factor(Cluster)) |>
       tibble::column_to_rownames("gene"),
     
     annotation_colors = list(
       Cluster = c(
         "1" = "#484850FF",
         "2" = "#D8D8D8FF",
         "3" = "#EB6F92FF"
         
         # "1" = "lightblue",
         # "2" = "#FFF0F5",
         # "3" = "hotpink4"
       )
     )
   )
  )()

## SFARI Clusters -------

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
  (\(x) x[rowSums(is.na(x)) == 0, ])() |>
  (\(x)
   pheatmap::pheatmap(
     x,
     scale = "none",
     clustering_distance_rows = "correlation",
     clustering_distance_cols = "correlation",
     clustering_method = "ward.D2",
     color = colorRampPalette(c("#101563","white","#6b0e20"))(50),
     border_color = NA,
     show_colnames = F,
     main="ASD - Rare Variants",
     treeheight_row = 0,
     treeheight_col = 0 ,
     
     annotation_col =
       sfari_groups |>
       dplyr::select(gene, Cluster = cluster) |>
       dplyr::filter(gene %in% colnames(x)) |>
       mutate(Cluster = factor(Cluster)) |>
       tibble::column_to_rownames("gene"),
     
     annotation_colors = list(
       Cluster = c(
         "1"="#585878FF",
         "2"="#E0C8E0FF",
         "3"="#580800FF"
       )
     )
   )
  )()
## GWAS HPA ------------
hpa_gwas_summary |>
  group_by(cluster) |> 
  arrange(desc(med)) |> 
  slice_head(n=10) |> 
  mutate(
    `Cell type`=tidytext::reorder_within(
      `Cell type`,med,cluster
    )) |>  
  ggplot(aes(
    x = med,
    y = `Cell type`,
    fill = med
  )) +
  geom_col(color = "black", linewidth = 0.005) +
  facet_wrap(cluster~., scales = "free_y",ncol = 1) +
  tidytext::scale_y_reordered() +
  scale_fill_gradientn(colors = rev(palettes$light_bliss)) +
  theme_custom(legend = "right") +
  labs(x = "Median nCPM",
       y = "",
       fill="Median nCPM",
       title="ASD Common"
  )+
  #scale_x_continuous(breaks = c(0,6,12))+
  theme(strip.text.x = element_text(
    face = "bold"
  ))

## SFARI HPA ------------
hpa_sfari_summary |>
  group_by(cluster) |> 
  arrange(desc(med)) |> 
  slice_head(n=10) |> 
  mutate(
    `Cell type`=tidytext::reorder_within(
      `Cell type`,med,cluster
    )) |>  
  ggplot(aes(
    x = med,
    y = `Cell type`,
    fill = med
  )) +
  geom_col(color = "black", linewidth = 0.005) +
  facet_wrap(cluster~., scales = "free_y",ncol = 1) +
  tidytext::scale_y_reordered() +
  scale_fill_gradientn(colors = rev(palettes$light_bliss)) +
  theme_custom(legend = "right") +
  labs(x = "Median nCPM",
       y = "",
       fill="Median nCPM",
       title="ASD Rare"
  )+
  #scale_x_continuous(breaks = c(0,6,12))+
  theme(strip.text.x = element_text(
    face = "bold"
  ))

## GWAS Enrichment Barplot ------------
gwas_gene_enr |>
  mutate(logp=-log10(p_adjust+1e-20)) |> 
  group_by(cluster) |> 
  arrange(desc(logp)) |> 
  slice_head(n=10) |>
  mutate(
    term_name=tidytext::reorder_within(
      str_trunc(term_name,width=40),logp,cluster
    )) |>  
  ggplot(aes(
    x = logp,
    y = term_name,
    fill = logp
  )) +
  geom_col(color = "black", linewidth = 0.005,
           width=0.9) +
  facet_wrap(cluster~., scales = "free_y",ncol = 1) +
  tidytext::scale_y_reordered() +
  scale_fill_gradientn(colors = rev(c(
    "#03001e","#1d2b64","#FCFDBFFF"
  ))) +
  theme_custom(legend = "right") +
  labs(x = expression("-Log"[10]*"P"),
       y = "",
       fill=expression("-Log"[10]*"P"),
       title="ASD Common"
  )+
  #scale_x_continuous(breaks = c(0,6,12))+
  theme(strip.text.x = element_text(
    face = "bold"
  ))

## SFARI Enrichment Barplot ------------
sfari_gene_enr |>
  mutate(logp=-log10(p_adjust+1e-20)) |> 
  group_by(cluster) |> 
  arrange(desc(logp)) |> 
  slice_head(n=10) |>
  mutate(
    term_name=tidytext::reorder_within(
      str_trunc(term_name,width=40),logp,cluster
    )) |>  
  ggplot(aes(
    x = logp,
    y = term_name,
    fill = logp
  )) +
  geom_col(color = "black", linewidth = 0.005,
           width=0.9) +
  facet_wrap(cluster~., scales = "free_y",ncol = 1) +
  tidytext::scale_y_reordered() +
  scale_fill_gradientn(colors = rev(c(
    "#03001e","#1d2b64","#FCFDBFFF"
  ))) +
  theme_custom(legend = "right") +
  labs(x = expression("-Log"[10]*"P"),
       y = "",
       fill=expression("-Log"[10]*"P"),
       title="ASD Rare"
  )+
  #scale_x_continuous(breaks = c(0,6,12))+
  theme(strip.text.x = element_text(
    face = "bold"
  ))

## Cluster Overlaps ----------

cluster_cols <- c(
  "GWAS 1"  = "#484850FF",
  "GWAS 2"  = "#D8D8D8FF",
  "GWAS 3"  = "#EB6F92FF",
  "SFARI 1" = "#585878FF",
  "SFARI 2" = "#E0C8E0FF",
  "SFARI 3" = "#580800FF"
)

overlap_circos <- function(sets_df, 
                           title, 
                           low            = "grey90",
                           mid            = "#F4B6C8",
                           high           = "#6b0e20",
                           edge_width = "jaccard") {
  sets_df |>
    dplyr::distinct() |>
    with(split(item, set)) |>
    get_pairwise_overlaps() |>
    dplyr::filter(
      grepl("^GWAS", source),
      grepl("^SFARI", target),
      num_shared > 0
    ) |>
    (\(ov)
     circos_plot(
       df             = ov,
       vertex_df      = data.frame(
         name = names(cluster_cols),
         set  = names(cluster_cols)
       ),
       edge_color     = "jaccard",
       edge_width     = edge_width,
       node_col       = "set",
       colors         = cluster_cols,
       low            = low,
       mid            = mid,
       high           = high,
       limits         = c(0, max(ov$jaccard)),
       midpoint       = max(ov$jaccard) / 2,
       edge_col_lab   = "Jaccard",
       node_col_lab   = "Cluster",
       max_edge_width = 3,
       min_edge_width = 0.3
     ) +
       ggplot2::labs(title = title)
    )()
}


## Gene overlap
dplyr::bind_rows(
  gwas_groups  |> dplyr::mutate(set = paste("GWAS", gsub("\\D", "", cluster))),
  sfari_groups |> dplyr::mutate(set = paste("SFARI", gsub("\\D", "", cluster)))
) |>
  dplyr::select(item = gene, set) |>
  overlap_circos(title = "Gene Overlap Between Clusters",
                 high="#000004FF",
                 mid="#B63679FF",
                 low="#FCFDBFFF")

## Pathway overlap
dplyr::bind_rows(
  gwas_gene_enr  |> dplyr::mutate(set = paste("GWAS", gsub("\\D", "", cluster))),
  sfari_gene_enr |> dplyr::mutate(set = paste("SFARI", gsub("\\D", "", cluster)))
) |>
  dplyr::filter(p_adjust < 0.05) |>
  dplyr::select(item = term_name, set) |>
  overlap_circos(title = "Pathway Overlap Between Clusters",
                 high="#000004FF",
                 mid="#B63679FF",
                 low="#FCFDBFFF")

## Enrichment Dotplot -------
gwas_gene_enr |> 
  filter(grepl("synap|neuron|dendrit|axon",term_name)) |> 
  group_by(cluster) |> 
  reframe(
    med_logp=median(-log10(p_adjust)),
    n_genes=median(n_with_sel),
    cat="Neuronal Structure"
  ) |> 
  bind_rows(
    gwas_gene_enr |> 
      filter(grepl("chromatin|histone|SWI|SNF",term_name)) |> 
      group_by(cluster) |> 
      reframe(
        med_logp=median(-log10(p_adjust)),
        n_genes=median(n_with_sel),
        cat="Chromatin Remodeling"
      )
  )|> 
  bind_rows(
    gwas_gene_enr |> 
      filter(grepl("junction|adhesion|cell.cell|adherens|anchoring",term_name)) |> 
      group_by(cluster) |> 
      reframe(
        med_logp=median(-log10(p_adjust)),
        n_genes=median(n_with_sel),
        cat="Adhesion"
      )
  ) |> 
  bind_rows(
    gwas_gene_enr |> 
      filter(grepl("transcri|DNA.binding|coregulat|corepressor|cis.regulat",term_name)) |> 
      group_by(cluster) |> 
      reframe(
        med_logp=median(-log10(p_adjust)),
        n_genes=median(n_with_sel),
        cat="Transcription Factor Activity"
      )
  ) |> 
  bind_rows(
    gwas_gene_enr |> 
      filter(grepl("ubiquitin|proteol|proteasom|catabol|protein stabil",term_name)) |> 
      group_by(cluster) |> 
      reframe(
        med_logp=median(-log10(p_adjust)),
        n_genes=median(n_with_sel),
        cat="Ubiquitination"
      )
  ) |> 
  bind_rows(
    gwas_gene_enr |> 
      filter(grepl("mitochondr|oxidat",term_name)) |> 
      group_by(cluster) |> 
      reframe(
        med_logp=median(-log10(p_adjust)),
        n_genes=median(n_with_sel),
        cat="Mitochondria"
      )
  )|> 
  bind_rows(
    gwas_gene_enr |> 
      filter(grepl("lyso|vesicle|endosom|trafficking|transmembrane transport",term_name)) |> 
      group_by(cluster) |> 
      reframe(
        med_logp=median(-log10(p_adjust)),
        n_genes=median(n_with_sel),
        cat="Membrane Trafficking"
      )
  )|> 
  bind_rows(
    gwas_gene_enr |> 
      filter(grepl("cili|axonem|flagell",term_name)) |> 
      group_by(cluster) |> 
      reframe(
        med_logp=median(-log10(p_adjust)),
        n_genes=median(n_with_sel),
        cat="Cilium"
      )
  ) |> 
  bind_rows(
    gwas_gene_enr |> 
      filter(grepl("MHC|antigen",term_name)) |> 
      group_by(cluster) |> 
      reframe(
        med_logp=median(-log10(p_adjust)),
        n_genes=median(n_with_sel),
        cat="Antigen Presentation"
      )
  ) |> 
  ggplot(aes(
    x=cluster,
    y=cat,
    size=n_genes,
    fill=med_logp
  ))+
  geom_point(shape=21,color="black")+
  theme_custom()+
  scale_fill_gradientn(colors=palettes$purple_paradise |> rev())+
  labs(
    x="",
    y="",
    size="Median Count",
    fill=expression("Median -Log"[10]*"P")
  )+
  theme(axis.text.x = element_text(angle=90,vjust=.3))

## Developmental Time Dotplots ---------

### GWAS ----------
gwas_dotplot_data |>
  mutate(
    avg.exp=ifelse(avg.exp=="Inf",1.907542e+300,avg.exp),
    stage=factor(stage,levels=c(
      "Fetal (1st trimester)",
      "Fetal (2nd trimester)",
      "Fetal (3rd trimester)",
      "Neonatal",
      "Childhood (1-6Y)",
      "Childhood (6-12Y)" ,
      "Adolescence (12-20Y)",
      "Adult (20-40Y)",
      "Adult (40-60Y)",
      "Adult (60-80Y)",
      "Adult (>80Y)" 
    ))) |> 
  inner_join(
    # gwas_groups |> 
    #            filter(!grepl("^HLA",gene),
    gwas_groups
    ,
    by=c(
      "features.plot"="gene"
    )) |> 
  mutate(cluster=paste("Cluster",cluster)) |> 
  filter(
    id != "Others") |>
  mutate(log_exp=log2(avg.exp+1)) |> 
  group_by(stage,id,cluster) |> 
  reframe(med_exp=median(avg.exp.scaled,na.rm=T),
          med_pct=median(pct.exp)) |> 
  ggplot(aes(
    x = stage,
    y = reorder(id, med_pct),
    size = med_pct,
    fill = med_exp       
  )) +
  geom_point(
    shape = 21,
    color = "black",   # border color
    stroke = 0.6       # border thickness
  ) +
  theme_classic() +
  scale_fill_gradientn(
    colors = c(
      "#360033",
      "#0b8793",
      "#FFFDE4"
    ) |> rev()
  ) +
  scale_size_continuous(
    name = "Median Pct. Exp.",   
    range = c(1.75, 6),          
    breaks = c(5,20,40,60,80)     
  )+
  facet_grid(cluster~.)+
  theme(
    axis.text.x = element_text(angle = 60, hjust = 1),
    axis.text = element_text(size = 12,color="black"),
    strip.background.y = element_rect(fill="white"),
    strip.text.y = element_text(face = "bold"),
    plot.title = element_text(face = "bold"),
    axis.ticks.x = element_blank()
  ) +
  labs(
    x = "",
    y = "",
    size = "Median Pct. Exp.",
    title ="ASD Common",
    fill = expression("Median Exp.")
  )


### SFARI ----------
sfari_dotplot_data |>
  mutate(
    avg.exp=ifelse(avg.exp=="Inf",1.907542e+300,avg.exp),
    stage=factor(stage,levels=c(
      "Fetal (1st trimester)",
      "Fetal (2nd trimester)",
      "Fetal (3rd trimester)",
      "Neonatal",
      "Childhood (1-6Y)",
      "Childhood (6-12Y)" ,
      "Adolescence (12-20Y)",
      "Adult (20-40Y)",
      "Adult (40-60Y)",
      "Adult (60-80Y)",
      "Adult (>80Y)" 
    ))) |> 
  inner_join(
    # sfari_groups |> 
    #           filter(!grepl("^HLA",gene)),
    sfari_groups,
            by=c(
              "features.plot"="gene"
            )) |> 
  mutate(cluster=paste("Cluster",cluster)) |> 
  filter(
    id != "Others") |>
  mutate(log_exp=log2(avg.exp+1)) |> 
  group_by(stage,id,cluster) |> 
  reframe(med_exp=median(avg.exp.scaled,na.rm=T),
          med_pct=median(pct.exp)) |> 
  ggplot(aes(
    x = stage,
    y = reorder(id, med_pct),
    size = med_pct,
    fill = med_exp       
  )) +
  geom_point(
    shape = 21,
    color = "black",   # border color
    stroke = 0.6       # border thickness
  ) +
  theme_classic() +
  scale_fill_gradientn(
    colors = c(
      "#360033",
      "#0b8793",
      "#FFFDE4"
    ) |> rev()
  ) +
  facet_grid(cluster~.)+
  scale_size_continuous(
    name = "Median Pct. Exp.",   
    range = c(1.75, 6),          
    breaks = c(5,20,40,60,80)     
  )+
  theme(
    axis.text.x = element_text(angle = 60, hjust = 1),
    axis.text = element_text(size = 12,color="black"),
    strip.background.y = element_rect(fill="white"),
    strip.text.y = element_text(face = "bold"),
    plot.title = element_text(face = "bold")
  ) +
  labs(
    x = "",
    y = "",
    size = "Median Pct. Exp.",
    title = "ASD Rare",
    fill = expression("Median Exp.")
  )

## Consensus Enrichment Terms -----------
early_dev_terms <- intersect((sfari_gene_enr |> filter(cluster == "Cluster 1") |> pull(term_name)), (gwas_gene_enr |> filter(cluster == "Cluster 1") |> pull(term_name)))

brain_terms <- intersect((sfari_gene_enr |> filter(cluster == "Cluster 3") |> pull(term_name)), (gwas_gene_enr |> filter(cluster == "Cluster 2") |> pull(term_name)))


blood_terms <- intersect((sfari_gene_enr |> filter(cluster == "Cluster 2") |> pull(term_name)), (gwas_gene_enr |> filter(cluster == "Cluster 3") |> pull(term_name)))

# early neurodev
sfari_gene_enr |> 
  filter(term_name %in%  early_dev_terms) |> 
  bind_rows(
    gwas_gene_enr |> 
      filter(term_name %in% early_dev_terms)
  ) |> 
  group_by(term_name) |> 
  reframe(
    med_logp=median(-log10(p_adjust+1e-20))
  ) |> 
  arrange(desc(med_logp)) |> 
  slice_head(n=10) |> 
  mutate(c_clust = "In Vitro Models") |> 
  
  # postmortem brain
  bind_rows(
    sfari_gene_enr |> 
      filter(term_name %in%  brain_terms) |> 
      bind_rows(
        gwas_gene_enr |> 
          filter(term_name %in% brain_terms)
      ) |> 
      group_by(term_name) |> 
      reframe(
        med_logp=median(-log10(p_adjust+1e-20))
      ) |> 
      arrange(desc(med_logp)) |> 
      slice_head(n=10) |> 
      mutate(c_clust = "Postmortem Brain")
  ) |> 
  
  # blood
  bind_rows(
    sfari_gene_enr |> 
      filter(term_name %in%  blood_terms) |> 
      bind_rows(
        gwas_gene_enr |> 
          filter(term_name %in% blood_terms)
      ) |> 
      group_by(term_name) |> 
      reframe(
        med_logp=median(-log10(p_adjust+1e-20))
      ) |> 
      arrange(desc(med_logp)) |> 
      slice_head(n=10) |> 
      mutate(c_clust = "Blood")
  ) |> 
  mutate(
    term_name=tidytext::reorder_within(
      str_trunc(term_name,width=40),med_logp,c_clust
    )) |>  
  ggplot(aes(
    x = med_logp,
    y = term_name,
    fill = med_logp
  )) +
  geom_col(color = "black", linewidth = 0.005,
           width=0.9) +
  facet_wrap(c_clust~., 
             scales = "free_y",
             # remove this
             space="free_y",
             ncol = 1) +
  tidytext::scale_y_reordered() +
  scale_fill_gradientn(colors = rev(c(
    "#03001e","#1d2b64","#FCFDBFFF"
  ))) +
  theme_custom(legend = "right") +
  labs(x = expression("Median -Log"[10]*"P"),
       y = "",
       fill=expression("Median -Log"[10]*"P"),
       #title="ASD Common"
  )+
  #scale_x_continuous(breaks = c(0,6,12))+
  theme(strip.text.x = element_text(
    face = "bold",size=11
  ))


## Consensus Cell Types ---------
hpa_gwas_summary |> 
  filter(`Cell type` != "Other brain neurons") |> 
  mutate(c_clust = case_when(
    cluster == "Cluster 1"  ~ "In Vitro Models",
    cluster == "Cluster 2"  ~ "Postmortem Brain",
    cluster == "Cluster 3"  ~ "Blood",
  )) |> 
  group_by(c_clust) |> 
  mutate(rank=percent_rank(med)) |> 
  ungroup() |> 
  dplyr::select(`Cell type`,c_clust,gwas_rank=rank) |> 
  inner_join(
    hpa_sfari_summary |>
      filter(`Cell type` != "Other brain neurons") |> 
      mutate(c_clust = case_when(
        cluster == "Cluster 1"  ~ "In Vitro Models",
        cluster == "Cluster 3"  ~ "Postmortem Brain",
        cluster == "Cluster 2"  ~ "Blood",
      )) |> 
      group_by(c_clust) |> 
      mutate(rank=percent_rank(med)) |> 
      ungroup() |> 
      dplyr::select(`Cell type`,c_clust,sfari_rank=rank),
    by=c("Cell type"="Cell type",
         "c_clust"="c_clust")
  ) |> 
  mutate(diff=abs(gwas_rank - sfari_rank)) |> 
  #filter(diff<.3) |> 
  rowwise() |>
  mutate(consensus_rank = median(c(gwas_rank, sfari_rank))) |>
  ungroup() |>  
  group_by(c_clust) |> 
  arrange(desc(consensus_rank)) |> 
  slice_head(n=10) |> 
  mutate(
    `Cell type`=tidytext::reorder_within(
      `Cell type`,consensus_rank,c_clust
    )) |> 
  ggplot(aes(
    x = consensus_rank,
    y = `Cell type`,
    fill = consensus_rank
  )) +
  geom_col(color = "black", linewidth = 0.005,width=.9) +
  facet_wrap(c_clust~., scales = "free_y",ncol = 1) +
  tidytext::scale_y_reordered() +
  scale_fill_gradientn(colors = rev(palettes$mako)) +
  theme_custom(legend = "right") +
  labs(x = "Median Rank",
       y = "",
       fill="Median Rank"
  )+
  #scale_x_continuous(breaks = c(0,6,12))+
  theme(strip.text.x = element_text(
    face = "bold",size=12
  ))

## Consensus Developmental Expression --------------
prep_dotplot <- function(data, groups, clusters) {
  data |>
    mutate(
      stage = factor(stage, levels = c(
        "Fetal (1st trimester)",
        "Fetal (2nd trimester)",
        "Fetal (3rd trimester)",
        "Neonatal",
        "Childhood (1-6Y)",
        "Childhood (6-12Y)",
        "Adolescence (12-20Y)",
        "Adult (20-40Y)",
        "Adult (40-60Y)",
        "Adult (60-80Y)",
        "Adult (>80Y)"
      ))
    ) |>
    inner_join(
      groups,
      by = c("features.plot" = "gene")
    ) |>
    filter(id != "Others") |>
    mutate(c_clust = unname(clusters[paste("Cluster", cluster)])) |>
    group_by(stage, id, c_clust) |>
    reframe(
      med_exp = median(avg.exp.scaled, na.rm = TRUE),
      med_pct = median(pct.exp)
    )
}

bind_rows(
  prep_dotplot(
    gwas_dotplot_data,
    gwas_groups,
    c(
      "Cluster 1" = "In Vitro Models",
      "Cluster 2" = "Postmortem Brain",
      "Cluster 3" = "Blood"
    )
  ),
  prep_dotplot(
    sfari_dotplot_data,
    sfari_groups,
    c(
      "Cluster 1" = "In Vitro Models",
      "Cluster 3" = "Postmortem Brain",
      "Cluster 2" = "Blood"
    )
  )
) |>
  group_by(stage, id, c_clust) |>
  reframe(
    med_exp = median(med_exp, na.rm = TRUE),
    med_pct = median(med_pct, na.rm = TRUE)
  ) |>
  mutate(
    c_clust = factor(
      c_clust,
      levels = c("In Vitro Models", "Postmortem Brain", "Blood")
    )
  ) |>
  ggplot(aes(
    x = stage,
    y = reorder(id, med_pct),
    size = med_pct,
    fill = med_exp
  )) +
  geom_point(
    shape = 21,
    color = "black",
    stroke = 0.6
  ) +
  theme_classic() +
  scale_fill_gradientn(
    colors = c(
      "#360033",
      "#0b8793",
      "#FFFDE4"
    ) |> rev()
  ) +
  scale_size_continuous(
    name = "Median Pct. Exp.",
    range = c(1.75, 6),
    breaks = c(5, 20, 40, 60, 80)
  ) +
  facet_grid(c_clust ~ .) +
  theme(
    axis.text.x = element_text(angle = 60, hjust = 1),
    axis.text = element_text(size = 12, color = "black"),
    strip.background.y = element_rect(fill = "white"),
    strip.text.y = element_text(face = "bold"),
    plot.title = element_text(face = "bold"),
    axis.ticks.x = element_blank()
  ) +
  labs(
    x = "",
    y = "",
    size = "Median Pct. Exp.",
    title = "ASD Common & Rare",
    fill = "Median Exp."
  )
