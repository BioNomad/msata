# Early Neurodev Analysis ----------------

## Libraries and Scripts Required -----------------
library(tidyverse)
library(tidybulk)
library(SummarizedExperiment)
library(furrr)
library(ggpubr)
library(patchwork)


invisible(lapply(
  list.files(path = "./scripts/bin/",
             pattern="*.R",full.names = TRUE),
  source))

## Import Data -----------------
gene_se       <- readRDS("./results/qc/gene_se.rds")
isoform_se       <- readRDS("./results/qc/isoform_se.rds")
microarray_se       <- readRDS("./results/qc/microarray_se.rds")

msig <- msigdbr::msigdbr(species = "human",collection = "C5")

deg_df <- readRDS("./results/early_neurodev/deg_df.rds")
dei_df <- readRDS("./results/early_neurodev/dei_df.rds")

gene_gsea_res <- readRDS("./results/early_neurodev/gene_gsea_res.rds") |> 
  separate(group,
           into=c("diagnosis","tissue"),
           sep="\\.",remove = F)

isoform_enr <- readRDS("./results/early_neurodev/isoform_enr.rds") |>
  separate(group,
           into=c("diagnosis","tissue"),
           sep="\\.",remove = F)

## Adjusting Data --------------
models <- list(
  list(tissue_filter = \(se) se[, se$tissue == "iPSCs"],
       diagnoses     = c("ASD_16p11_2_del", "ASD_16p11_2_dup"),
       model_label   = "iPSCs"),
  list(tissue_filter = \(se) se[, se$tissue == "iPSC-Derived NPC"],
       diagnoses     = c("ASD"),
       model_label   = "iPSC-Derived NPC"),
  list(tissue_filter = \(se) se[, se$tissue == "iPSC-Derived Neuron"],
       diagnoses     = c("ASD"),
       model_label   = "iPSC-Derived Neuron"),
  list(tissue_filter = \(se) se[, grepl("Organoid", se$tissue)],
       diagnoses     = c("ASD_15q11_13", "ASD_16p11_2_del", "ASD_16p11_2_dup"),
       model_label   = "Organoid")
)


# helper to harmonise assays before cbind — keeps counts_adjusted if available,
# otherwise falls back to counts only
harmonise_assays <- \(a, b) {
  has_adjusted <- \(se) "counts_adjusted" %in% SummarizedExperiment::assayNames(se)
  
  # if one has counts_adjusted and the other doesn't, drop to counts only
  if (xor(has_adjusted(a), has_adjusted(b))) {
    SummarizedExperiment::assays(a) <- SummarizedExperiment::assays(a)["counts"]
    SummarizedExperiment::assays(b) <- SummarizedExperiment::assays(b)["counts"]
  }
  
  SummarizedExperiment::cbind(a, b)
}

adjusted_se <- models |>
  furrr::future_map(\(m) {
    se_sub <- m$tissue_filter(gene_se)
    m$diagnoses |>
      purrr::map(\(diag) {
        se <- se_sub[, se_sub$diagnosis %in% c("TD", diag)]
        se$diagnosis <- factor(se$diagnosis, levels = c("TD", diag))
        
        if (length(unique(se$study)) > 1) {
          se <- adjust_abundance(
            se,
            .factor_unwanted    = study,
            .factor_of_interest = diagnosis,
            method              = "combat"
          )
        }
        se$model_label <- m$model_label
        se
      }) |>
      purrr::reduce(\(a, b) harmonise_assays(a, b[, b$diagnosis != "TD"]))
  }) |>
  purrr::reduce(harmonise_assays)

adjusted_se <- adjusted_se |> 
  (\(se){
    assay(se,"vst") <- assay(adjusted_se,"counts") |> 
      as.data.frame() |> 
      mutate_all(as.integer) |> 
      as.matrix() |> 
      DESeq2::vst()
    se
  })()

adjusted_iso_se <- models |>
  furrr::future_map(\(m) {
    se_sub <- m$tissue_filter(isoform_se)
    m$diagnoses |>
      purrr::map(\(diag) {
        se <- se_sub[, se_sub$diagnosis %in% c("TD", diag)]
        se$diagnosis <- factor(se$diagnosis, levels = c("TD", diag))
        
        if (length(unique(se$study)) > 1) {
          se <- adjust_abundance(
            se,
            .factor_unwanted    = study,
            .factor_of_interest = diagnosis,
            method              = "combat"
          )
        }
        se$model_label <- m$model_label
        se
      }) |>
      purrr::reduce(\(a, b) harmonise_assays(a, b[, b$diagnosis != "TD"]))
  }) |>
  purrr::reduce(harmonise_assays)

adjusted_iso_se <- adjusted_iso_se |> 
  (\(se){
    assay(se,"vst") <- assay(adjusted_iso_se,"counts") |> 
      as.data.frame() |> 
      mutate_all(as.integer) |> 
      as.matrix() |> 
      DESeq2::vst()
    se
  })()

adjusted_se_pca <- adjusted_se |> 
  reduce_dimensions(
    top = 5000,
    method = "pca",
    .abundance = "vst")

## Model PCA -----
adjusted_se_pca |> 
  pivot_sample() |> 
  ggplot(aes(
    x=PC1,
    y=PC2,
    fill=model_label
  ))+
  geom_point(shape=21,color="grey30",size=2.5)+
  theme_custom()+
  scale_fill_manual(
    values=c(
      "iPSCs"="#6890D0FF",
      "iPSC-Derived NPC"="#E8C8A8FF",
      "iPSC-Derived Neuron"="#9898B0FF",
      "Organoid"="#000000FF"
    )
  )+
  labs(
    fill=""
  )

## GSVA  ---------------

gsva_df <- get_gsva_scores(
  se = adjusted_se,
  assay = "vst",
  gene_sets = list(
    g1s= g1s,
    g2m= g2m,
    mitotic= mitotic,
    mitotic_exit= mitotic_exit,
    cell_cycle_general = c(g1s,g2m,mitotic,mitotic_exit),
    dna_damage_tolerance= msig |> 
      filter(gs_name == "GOBP_DNA_DAMAGE_TOLERANCE")     
    |> pull(gene_symbol),
    dna_damage= msig |> 
      filter(gs_name == "GOBP_DNA_DAMAGE_RESPONSE")          
    |> pull(gene_symbol),
    dna_repair= msig |> 
      filter(gs_name == "GOBP_DNA_REPAIR")       
    |> pull(gene_symbol),
    type_i_interferon= msig |> 
      filter(gs_name == "GOBP_TYPE_I_INTERFERON_PRODUCTION")       
    |> pull(gene_symbol),
    type_ii_interferon= msig |> 
      filter(gs_name == "GOBP_TYPE_II_INTERFERON_PRODUCTION")       
    |> pull(gene_symbol),
    
    
    type_i_interferon_response= msig |> 
      filter(gs_name == "GOBP_RESPONSE_TO_TYPE_I_INTERFERON")       
    |> pull(gene_symbol),
    type_ii_interferon_response = msig |> 
      filter(gs_name == "GOBP_RESPONSE_TO_TYPE_II_INTERFERON")       
    |> pull(gene_symbol),
    
    neuron_maturation= msig |> 
      filter(gs_name == "GOBP_NEURON_MATURATION")       
    |> pull(gene_symbol),
    neuronal_apoptosis= msig |> 
      filter(gs_name == "GOBP_NEURON_APOPTOTIC_PROCESS")       
    |> pull(gene_symbol),
    glutamatergic_synapse= msig |> 
      filter(gs_name == "GOCC_GLUTAMATERGIC_SYNAPSE")     
    |> pull(gene_symbol),
    gabaergic_synapse= msig |>
      filter(gs_name == "GOCC_GABA_ERGIC_SYNAPSE")     
    |> pull(gene_symbol),
    glutamatergic_synapse_transmission= msig |> 
      filter(gs_name == "GOBP_SYNAPTIC_TRANSMISSION_GLUTAMATERGIC")  
    |> pull(gene_symbol),
    gabaergic_synapse_transmission= msig |> 
      filter(gs_name == "GOBP_SYNAPTIC_TRANSMISSION_GABAERGIC")  
    |> pull(gene_symbol),
    cytoskeletal_organization= msig |>
      filter(gs_name == "GOBP_CYTOSKELETON_ORGANIZATION")|>
      pull(gene_symbol),
    r_loop_processing= msig |> 
      filter(gs_name == "GOBP_R_LOOP_PROCESSING")|> 
      pull(gene_symbol),
    splicing= msig |> 
      filter(gs_name == "GOBP_RNA_SPLICING")|> 
      pull(gene_symbol),
    chromatin_remodeling= msig |> 
      filter(gs_name == "GOBP_CHROMATIN_REMODELING")|> 
      pull(gene_symbol),
    chromatin_organization= msig |> 
      filter(gs_name == "GOBP_CHROMATIN_ORGANIZATION")|> 
      pull(gene_symbol),
    euchromatin= msig |> 
      filter(gs_name == "GOCC_EUCHROMATIN")|> 
      pull(gene_symbol),
    heterochromatin= msig |> 
      filter(gs_name == "GOCC_HETEROCHROMATIN")|> 
      pull(gene_symbol),
    cilium_organization= msig |> 
      filter(gs_name == "GOBP_CILIUM_ORGANIZATION")|> 
      pull(gene_symbol),
    cilium= msig |> filter(gs_name == "GOCC_CILIUM")                           |> pull(gene_symbol),
    neuroblast_proliferation= msig |> 
      filter(gs_name == "GOBP_NEUROBLAST_PROLIFERATION")|> 
      pull(gene_symbol),
    neuron_migration= msig |> 
      filter(gs_name == "GOBP_NEURON_MIGRATION")|> 
      pull(gene_symbol),
    gabaergic_neuron_differentiation = msig |> 
      filter(gs_name == "GOBP_GABAERGIC_NEURON_DIFFERENTIATION") |> 
      pull(gene_symbol),
    glutamatergic_neuron_differentiation = msig |> 
      filter(gs_name == "GOBP_GLUTAMATERGIC_NEURON_DIFFERENTIATION") |> 
      pull(gene_symbol),
    interneuron_migration = msig |> 
      filter(gs_name == "GOBP_INTERNEURON_MIGRATION") |> 
      pull(gene_symbol),
    shh_pathway = msig |> 
      filter(gs_name == "GOBP_SMOOTHENED_SIGNALING_PATHWAY") |> 
      pull(gene_symbol),
    wnt_pathway = msig |> 
      filter(gs_name == "GOBP_WNT_SIGNALING_PATHWAY") |> 
      pull(gene_symbol),
    notch_pathway = msig |> 
      filter(gs_name == "GOBP_NOTCH_SIGNALING_PATHWAY") |> 
      pull(gene_symbol),
    bmp_pathway = msig |> 
      filter(gs_name == "GOBP_RESPONSE_TO_BMP") |> 
      pull(gene_symbol),
    fgf_pathway = msig |> 
      filter(gs_name == "GOBP_FIBROBLAST_GROWTH_FACTOR_RECEPTOR_SIGNALING_PATHWAY") |> 
      pull(gene_symbol),
    reelin_pathway = msig |> 
      filter(gs_name == "GOBP_REELIN_MEDIATED_SIGNALING_PATHWAY") |> 
      pull(gene_symbol),
    vesicle_transport = msig |> 
      filter(gs_name == "GOBP_VESICLE_MEDIATED_TRANSPORT") |> 
      pull(gene_symbol),
    intraciliary_transport = msig |> 
      filter(gs_name == "GOBP_INTRACILIARY_TRANSPORT") |> 
      pull(gene_symbol),
    golgi_vesicle_transport = msig |> 
      filter(gs_name == "GOBP_GOLGI_VESICLE_TRANSPORT") |> 
      pull(gene_symbol),
    recycling_endosome = msig |> 
      filter(gs_name == "GOCC_RECYCLING_ENDOSOME") |> 
      pull(gene_symbol),
    synaptic_vesicle_recycling = msig |>
      filter(gs_name == "GOBP_SYNAPTIC_VESICLE_RECYCLING") |>
      pull(gene_symbol),
    synaptic_vesicle_transport = msig |>
      filter(gs_name == "GOBP_SYNAPTIC_VESICLE_TRANSPORT") |>
      pull(gene_symbol),
    synaptic_vesicle_maturation = msig |>
      filter(gs_name == "GOBP_SYNAPTIC_VESICLE_MATURATION") |>
      pull(gene_symbol),
    cell_migration = msig |>
      filter(gs_name == "GOBP_CELL_MIGRATION") |>
      pull(gene_symbol),
    
    # Golgi follow up
    er_to_golgi = msig |> 
      filter(gs_name == "GOBP_ENDOPLASMIC_RETICULUM_TO_GOLGI_VESICLE_MEDIATED_TRANSPORT") |> 
      pull(gene_symbol),
    
    copii_er_to_golgi = msig |> 
      filter(gs_name == "GOCC_COPII_COATED_ER_TO_GOLGI_TRANSPORT_VESICLE") |> 
      pull(gene_symbol),
    
    ergic = msig |> 
      filter(gs_name == "GOCC_ENDOPLASMIC_RETICULUM_GOLGI_INTERMEDIATE_COMPARTMENT") |> 
      pull(gene_symbol),
    
    intra_golgi = msig |> 
      filter(gs_name == "GOBP_INTRA_GOLGI_VESICLE_MEDIATED_TRANSPORT") |> 
      pull(gene_symbol),
    
    retrograde_golgi_to_er = msig |> 
      filter(gs_name == "GOBP_RETROGRADE_VESICLE_MEDIATED_TRANSPORT_GOLGI_TO_ENDOPLASMIC_RETICULUM") |> 
      pull(gene_symbol),
    
    post_golgi = msig |> 
      filter(gs_name == "GOBP_POST_GOLGI_VESICLE_MEDIATED_TRANSPORT") |> 
      pull(gene_symbol),
    
    golgi_to_pm = msig |> 
      filter(gs_name == "GOBP_GOLGI_TO_PLASMA_MEMBRANE_TRANSPORT") |> 
      pull(gene_symbol),
    
    golgi_to_pm_protein = msig |> 
      filter(gs_name == "GOBP_GOLGI_TO_PLASMA_MEMBRANE_PROTEIN_TRANSPORT") |> 
      pull(gene_symbol),
    
    golgi_to_endosome = msig |> 
      filter(gs_name == "GOBP_GOLGI_TO_ENDOSOME_TRANSPORT") |> 
      pull(gene_symbol),
    
    golgi_to_lysosome = msig |> 
      filter(gs_name == "GOBP_GOLGI_TO_LYSOSOME_TRANSPORT") |> 
      pull(gene_symbol),
    
    tgn_transport_vesicle = msig |> 
      filter(gs_name == "GOCC_TRANS_GOLGI_NETWORK_TRANSPORT_VESICLE") |> 
      pull(gene_symbol),
    
    retrograde_endosome_to_golgi = msig |> 
      filter(gs_name == "GOBP_RETROGRADE_TRANSPORT_ENDOSOME_TO_GOLGI") |> 
      pull(gene_symbol),
    
    early_endosome_to_golgi = msig |> 
      filter(gs_name == "GOBP_EARLY_ENDOSOME_TO_GOLGI_TRANSPORT") |> 
      pull(gene_symbol),
    
    late_endosome_to_golgi = msig |> 
      filter(gs_name == "GOBP_LATE_ENDOSOME_TO_GOLGI_TRANSPORT") |> 
      pull(gene_symbol),
    
    endosome_to_lysosome = msig |> 
      filter(gs_name == "GOBP_ENDOSOME_TO_LYSOSOME_TRANSPORT") |> 
      pull(gene_symbol),
    
    lysosomal_transport = msig |> 
      filter(gs_name == "GOBP_LYSOSOMAL_TRANSPORT") |> 
      pull(gene_symbol),
    
    lysosomal_lumen_acidification = msig |> 
      filter(gs_name == "GOBP_LYSOSOMAL_LUMEN_ACIDIFICATION") |> 
      pull(gene_symbol),
    synaptic_vesicle_lumen_acidification = msig |> 
      filter(gs_name == "GOBP_SYNAPTIC_VESICLE_LUMEN_ACIDIFICATION") |> 
      pull(gene_symbol),
    apical_basal = msig |> 
      filter(gs_name == "GOBP_ESTABLISHMENT_OF_EPITHELIAL_CELL_APICAL_BASAL_POLARITY") |> 
      pull(gene_symbol),
    synaptic_vesicle_membrane = msig |> 
      filter(gs_name == "GOCC_SYNAPTIC_VESICLE_MEMBRANE") |> 
      pull(gene_symbol),
    cadherin_binding = msig |> 
      filter(gs_name == "GOMF_CADHERIN_BINDING") |> 
      pull(gene_symbol),
    integrin_binding = msig |> 
      filter(gs_name == "GOMF_INTEGRIN_BINDING") |> 
      pull(gene_symbol),
    tight_junction = msig |> 
      filter(gs_name == "GOCC_TIGHT_JUNCTION") |> 
      pull(gene_symbol),
    cell_cell_adhesion = msig |> 
      filter(gs_name == "GOBP_CELL_CELL_ADHESION") |> 
      pull(gene_symbol),
    cell_matrix_adhesion = msig |> 
      filter(gs_name == "GOBP_CELL_MATRIX_ADHESION") |> 
      pull(gene_symbol),
    actin_myosin = msig |> 
      filter(gs_name == "GOBP_ACTIN_MYOSIN_FILAMENT_SLIDING") |> 
      pull(gene_symbol),
    non_motile_cilium_assembly = msig |> 
      filter(gs_name == "GOBP_NON_MOTILE_CILIUM_ASSEMBLY") |> 
      pull(gene_symbol),
    constituitive_heterochromatin_formation = msig |> 
      filter(gs_name == "GOBP_CONSTITUTIVE_HETEROCHROMATIN_FORMATION") |> 
      pull(gene_symbol),
    facultative_heterochromatin_formation = msig |> 
      filter(gs_name == "GOBP_FACULTATIVE_HETEROCHROMATIN_FORMATION") |> 
      pull(gene_symbol),
    mhc_i = msig |> 
      filter(gs_name == "GOCC_MHC_CLASS_I_PROTEIN_COMPLEX") |> 
      pull(gene_symbol),
    mhc_ii = msig |> 
      filter(gs_name == "GOCC_MHC_CLASS_II_PROTEIN_COMPLEX") |> 
      pull(gene_symbol),
    dorsal_ventral = msig |> 
      filter(gs_name == "GOBP_DORSAL_VENTRAL_PATTERN_FORMATION") |> 
      pull(gene_symbol),
    anterior_posterior = msig |> 
      filter(gs_name == "GOBP_ANTERIOR_POSTERIOR_PATTERN_SPECIFICATION") |> 
      pull(gene_symbol),
    gap_junction = msig |> 
      filter(gs_name == "GOCC_GAP_JUNCTION") |> 
      pull(gene_symbol),
    gap_junction_activity = msig |> 
      filter(gs_name == "GOMF_GAP_JUNCTION_CHANNEL_ACTIVITY") |> 
      pull(gene_symbol),
    rtk_binding = msig |> 
      filter(gs_name == "GOMF_RECEPTOR_TYROSINE_KINASE_BINDING") |> 
      pull(gene_symbol),
    
    rho_signal_transduction = msig |> 
      filter(gs_name == "GOBP_RHO_PROTEIN_SIGNAL_TRANSDUCTION") |> 
      pull(gene_symbol),
    
    adherens_junction = msig |> 
      filter(gs_name == "GOCC_ADHERENS_JUNCTION") |> 
      pull(gene_symbol),
    
    swi_snf_complex = msig |> 
      filter(gs_name == "GOCC_SWI_SNF_COMPLEX") |> 
      pull(gene_symbol),
    
    receptor_internalization = msig |> 
      filter(gs_name == "GOBP_RECEPTOR_INTERNALIZATION") |> 
      pull(gene_symbol),
    
    cgas_sting_pathway = msig |> 
      filter(gs_name == "GOBP_CGAS_STING_SIGNALING_PATHWAY") |> 
      pull(gene_symbol),
    
    g_protein_receptor_internalization = msig |> 
      filter(gs_name == "GOBP_G_PROTEIN_COUPLED_RECEPTOR_INTERNALIZATION") |> 
      pull(gene_symbol),
    
    type_i_interferon_binding = msig |> 
      filter(gs_name == "GOMF_TYPE_I_INTERFERON_RECEPTOR_BINDING") |> 
      pull(gene_symbol),
    dna_damage_signal_transduction = msig |> 
      filter(gs_name == "GOBP_SIGNAL_TRANSDUCTION_IN_RESPONSE_TO_DNA_DAMAGE") |> 
      pull(gene_symbol),
    dna_damage_sensor_activity = msig |> 
      filter(gs_name == "GOMF_DNA_DAMAGE_SENSOR_ACTIVITY") |> 
      pull(gene_symbol),
    er_to_golgi_transport_vesicle = msig |> 
      filter(gs_name == "GOCC_COPII_COATED_ER_TO_GOLGI_TRANSPORT_VESICLE") |> 
      pull(gene_symbol),
    stem_cell_proliferation = msig |> 
      filter(gs_name == "GOBP_STEM_CELL_PROLIFERATION") |> 
      pull(gene_symbol),
    neuronal_stem_cell_population_maintenance = msig |> 
      filter(gs_name == "GOBP_NEURONAL_STEM_CELL_POPULATION_MAINTENANCE") |> 
      pull(gene_symbol),
    regulation_of_stem_cell_population_maintenance = msig |> 
      filter(gs_name == "GOBP_REGULATION_OF_STEM_CELL_POPULATION_MAINTENANCE") |> 
      pull(gene_symbol)
  )
) |>
  mutate(model_label = factor(model_label, levels = c(
    "iPSCs",
    "iPSC-Derived NPC",
    "iPSC-Derived Neuron",
    "Organoid"
  )))

## No. of Samples -----------
## No. of Samples --------
adjusted_se_pca |>
  pivot_sample() |>
  group_by(model_label, diagnosis) |>
  reframe(
    n_study = n_distinct(study),
    n = n()
  ) |>
  tidyr::complete(
    model_label,
    diagnosis,
    fill = list(n_study = 0, n = 0)
  ) |>
  ggplot(
    aes(
      x = model_label,
      y = diagnosis,
      fill = n
    )
  ) +
  geom_tile(
    color = "black",
    linewidth = 0.5
  ) +
  geom_text(
    aes(
      label = n,
      color = n > max(n) / 2
    ),
    size = 4
  ) +
  scale_color_manual(
    values = c("TRUE" = "white", "FALSE" = "black"),
    guide = "none"
  ) +
  scale_fill_gradientn(
    colors = palettes$mako |> rev()
  ) +
  scale_y_discrete(
    labels = \(x) {
      list(
        "TD"              = "TD",
        "ASD_16p11_2_del" = expression("ASD 16p11.2"[del])[[1]],
        "ASD_16p11_2_dup" = expression("ASD 16p11.2"[dup])[[1]],
        "ASD"             = expression("ASD")[[1]],
        "ASD_15q11_13"    = expression("ASD 15q11-13"[dup])[[1]]
      )[x] |>
        as.expression()
    }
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
  ) +
  coord_flip()

## No. of Samples Bar --------
adjusted_se_pca |>
  pivot_sample() |>
  group_by(model_label, diagnosis) |>
  reframe(
    n_study = n_distinct(study),
    n = n()
  ) |>
  mutate(
    diagnosis = tidytext::reorder_within(
      diagnosis,
      by = n,
      within = model_label
    )
  ) |>
  ggplot(
    aes(
      y = diagnosis,
      x = n,
      fill = n
    )
  ) +
  geom_col() +
  geom_text(
    data = \(d) dplyr::filter(d, n_study > 1),
    aes(label = "\u2605"),
    hjust = -0.3,
    size = 4
  ) +
  theme_custom() +
  facet_wrap(
    ~model_label,
    ncol = 1,
    scales = "free_y",
    space = "free_y"
  ) +
  tidytext::scale_y_reordered(
    labels = \(x) {
      list(
        "TD"              = "TD",
        "ASD_16p11_2_del" = expression("ASD 16p11.2"[del])[[1]],
        "ASD_16p11_2_dup" = expression("ASD 16p11.2"[dup])[[1]],
        "ASD"             = expression("ASD")[[1]],
        "ASD_15q11_13"    = expression("ASD 15q11-13"[dup])[[1]]
      )[sub("___.+$", "", x)] |>
        as.expression()
    }
  ) +
  scale_x_continuous(
    expand = expansion(mult = c(0, 0.08))
  ) +
  scale_fill_gradientn(colors = palettes$mako |> rev()) +
  theme(
    legend.position = "bottom",
    legend.title.position = "top"
  )+
  labs(caption = "\u2605 = more than one study",x="No. of Samples",
       y="",
       fill="No. of Samples")

## No. of DEGs/DEIs ----------------
bind_rows(
  deg_df |> filter(pvalue < 0.05 & abs(log2FoldChange) > log2(1.5)) |> mutate(type = "No. of DEGs"),
  dei_df |> filter(pvalue < 0.05 & abs(log2FoldChange) > log2(1.5)) |> mutate(type = "No. of DEIs")
) |>
  mutate(direction = ifelse(log2FoldChange > 0, "Up", "Down")) |>
  dplyr::count(tissue, diagnosis, type) |>
  group_by(tissue, type) |>
  mutate(total = sum(n)) |>
  ungroup() |>
  mutate(
    tissue = factor(tissue, levels = c(
      "iPSCs",
      "iPSC-Derived NPC",
      "iPSC-Derived Neuron",
      "Organoid"
    )),
    type = factor(type, levels = c("No. of DEGs", "No. of DEIs"))
  ) |>
  ggplot(aes(x = n, y = diagnosis, fill = diagnosis)) +
  geom_col() +
  facet_grid(
    tissue ~ type,
    scales = "free",
    space = "free_y"
  ) +
  
  coord_cartesian(clip = "off") +
  scale_fill_manual(
    values = c(
      "ASD_16p11_2_del" = "#A8CDECFF",
      "ASD_16p11_2_dup" = "#9B6981FF",
      "ASD"             = "#e19894",
      "ASD_15q11_13"    = "#7887A4FF"
    ),
    labels = c(
      "ASD_16p11_2_del" = expression("ASD 16p11.2"[del]),
      "ASD_16p11_2_dup" = expression("ASD 16p11.2"[dup]),
      "ASD"             = expression("ASD"),
      "ASD_15q11_13"    = expression("ASD 15q11-13")
    )
  ) +
  theme_custom() +
  theme(
    legend.position = "bottom",
    #strip.text.y.right = element_text(angle = 0, hjust = 0),
    #strip.background = element_blank(),
    strip.placement = "outside",
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank()
  ) +
  labs(y = "", x = "No. of DEGs/DEIs", fill = "") +
  guides(fill = guide_legend(nrow = 1))

## DEG/DEI Gene Overlap -----
deg_df |> 
  filter(pvalue<0.05 & abs(log2FoldChange) > log2(1.5)) |> 
  mutate(combo=paste(tissue,diagnosis,"Gene",sep= ":")) |> 
  distinct(combo,gene_name) |> 
  (\(df) split(df$gene_name,df$combo))() |> 
  c(
    dei_df |> 
      filter(pvalue<0.05 & abs(log2FoldChange) > log2(1.5)) |> 
      mutate(combo=paste(tissue,diagnosis,"Isoform",sep= ":")) |> 
      distinct(combo,gene_name) |> 
      (\(df) split(df$gene_name,df$combo))()
  ) |> 
  get_pairwise_overlaps() |> 
  separate(source,into=c(
    "source_tissue",
    "source_diagnosis",
    "source_level"
  ),
  sep=":") |> 
  separate(target,into=c(
    "target_tissue",
    "target_diagnosis",
    "target_level"
  ),
  sep=":") |> 
  filter(source_tissue ==  target_tissue) |> 
  filter(source_diagnosis ==  target_diagnosis) |> 
  ggplot(
    aes(
      y = source_diagnosis,
      x = jaccard,
      fill = jaccard
    )
  ) +
  geom_col() +
  theme_custom() +
  facet_wrap(
    ~source_tissue,
    ncol = 1,
    scales = "free_y",
    space = "free_y"
  ) +
  tidytext::scale_y_reordered(
    labels = \(x) {
      list(
        "TD"              = "TD",
        "ASD_16p11_2_del" = expression("ASD 16p11.2"[del])[[1]],
        "ASD_16p11_2_dup" = expression("ASD 16p11.2"[dup])[[1]],
        "ASD"             = expression("ASD")[[1]],
        "ASD_15q11_13"    = expression("ASD 15q11-13"[dup])[[1]]
      )[sub("___.+$", "", x)] |>
        as.expression()
    }
  ) +
  scale_x_continuous(
    expand = expansion(mult = c(0, 0.08))
  ) +
  scale_fill_gradientn(colors = palettes$magma |> rev(),
                       breaks=c(0,.25,0.5),
                       limits=c(0,0.5),
                       oob=scales::squish) +
  theme(
    legend.position = "bottom",
    legend.title.position = "top"
  )+
  labs(y="",
       x = "Jaccard Coef.",
       fill="Jaccard Coef.",
       title="Gene")

## DEG/DEI Gene Overlap -----
gene_gsea_res |> 
  mutate(combo=paste(tissue,diagnosis,"Gene",sep= ":")) |> 
  distinct(combo,term_name) |> 
  (\(df) split(df$term_name,df$combo))() |> 
  c(
    isoform_enr |> 
      mutate(combo=paste(tissue,diagnosis,"Isoform",sep= ":")) |> 
      distinct(combo,term_name) |> 
      (\(df) split(df$term_name,df$combo))()
  ) |> 
  get_pairwise_overlaps() |> 
  separate(source,into=c(
    "source_tissue",
    "source_diagnosis",
    "source_level"
  ),
  sep=":") |> 
  separate(target,into=c(
    "target_tissue",
    "target_diagnosis",
    "target_level"
  ),
  sep=":") |> 
  filter(source_tissue ==  target_tissue) |> 
  filter(source_diagnosis ==  target_diagnosis) |> 
  ggplot(
    aes(
      y = source_diagnosis,
      x = jaccard,
      fill = jaccard
    )
  ) +
  geom_col() +
  theme_custom() +
  facet_wrap(
    ~source_tissue,
    ncol = 1,
    scales = "free_y",
    space = "free_y"
  ) +
  tidytext::scale_y_reordered(
    labels = \(x) {
      list(
        "TD"              = "TD",
        "ASD_16p11_2_del" = expression("ASD 16p11.2"[del])[[1]],
        "ASD_16p11_2_dup" = expression("ASD 16p11.2"[dup])[[1]],
        "ASD"             = expression("ASD")[[1]],
        "ASD_15q11_13"    = expression("ASD 15q11-13"[dup])[[1]]
      )[sub("___.+$", "", x)] |>
        as.expression()
    }
  ) +
  scale_x_continuous(
    expand = expansion(mult = c(0, 0.08))
  ) +
  scale_fill_gradientn(colors = palettes$magma |> rev(),
                       breaks=c(0,.25,0.5),
                       limits=c(0,0.5),
                       oob=scales::squish) +
  theme(
    legend.position = "bottom",
    legend.title.position = "top"
  )+
  labs(y="",
       x = "Jaccard Coef.",
       fill="Jaccard Coef.",
       title="Pathways")

## Gene-level terms ---------

gene_p <- gene_gsea_res |>
  mutate(combo = paste(tissue, diagnosis, sep = ":")) |>
  dplyr::select(combo, term_name, gene_padj = padj)

iso_p <- isoform_enr |>
  mutate(combo = paste(tissue, diagnosis, sep = ":")) |>
  dplyr::select(combo, term_name, iso_padj = p_adjust)

# terms in gene only
x <- gene_p |>
  anti_join(iso_p, by = c("combo", "term_name")) |>
  group_by(term_name) |>
  reframe(
    n = n(),
    median_gene_padj = median(gene_padj)
  )|> 
  filter(n>1)

# terms in isoform only
y <- iso_p |>
  anti_join(gene_p, by = c("combo", "term_name")) |>
  group_by(term_name) |>
  reframe(
    n = n(),
    median_iso_padj = median(iso_padj)
  )|> 
  filter(n>1)

# terms in both
z <- gene_p |>
  inner_join(iso_p, by = c("combo", "term_name")) |>
  group_by(term_name) |>
  reframe(
    n = n(),
    median_gene_padj = median(gene_padj),
    median_iso_padj = median(iso_padj)
  ) |> 
  rowwise() |> 
  mutate(med_across=median(
    c(median_gene_padj,
    median_iso_padj
  ))) |> 
  ungroup() |> 
  filter(n>1)

gene_pathway_overlaps <- gene_gsea_res |> 
  separate_rows(leadingEdge,sep=",") |> 
  (\(df) split(df$leadingEdge,df$term_name))() |> 
  map(~.x |> unique()) |> 
  get_pairwise_overlaps() 


isoform_pathway_overlaps <- isoform_enr |> 
  separate_rows(ids,sep=", ") |> 
  (\(df) split(df$ids,df$term_name))() |> 
  map(~.x |> unique()) |> 
  get_pairwise_overlaps() 

gene_pathway_clusters <- gene_pathway_overlaps |>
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
  as_data_frame() |> 
  group_by(cluster) |> 
  mutate(n_terms = n()) |> 
  ungroup() |> 
  filter(n_terms>5) |> 
  arrange(cluster,desc(degree)) 
  # group_by(cluster) |> 
  # arrange(cluster,desc(degree)) |> 
  # slice_head(n=3)

gene_pathway_clusters <- gene_pathway_clusters |> 
  mutate(cluster_label = case_when(
    cluster == 1 ~ "Spliceosome",
    cluster == 2 ~ "Proteasome",
    cluster == 3 ~ "Ribosomal function",
    cluster == 4 ~ "ESCRT complex and autophagosome",
    cluster == 5 ~ "RNA polymerase activity",
    cluster == 6 ~ "Glutamatergic signaling",
    cluster == 7 ~ "Vesicle acidification",
    cluster == 8 ~ "Translation initiation",
    cluster == 9 ~ "Anaphase-promoting complex",
    cluster == 10 ~ "Axon Guidance",
    cluster == 11 ~ "Integrator Complex",
    cluster == 12 ~ "DNA repair and chromatin remodelers"
  ))

isoform_pathway_clusters <- isoform_pathway_overlaps |>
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
  as_data_frame() |> 
  group_by(cluster) |> 
  mutate(n_terms = n()) |> 
  ungroup() |> 
  filter(n_terms>5) |>
  arrange(cluster,desc(degree)) 

isoform_pathway_clusters <- isoform_pathway_clusters |> 
  mutate(cluster_label = case_when(
    cluster == 1 ~ "Spliceosome",
    cluster == 2 ~ "Proteasome",
    cluster == 3 ~ "Ion transport",
    cluster == 4 ~ "DNA repair and chromatin remodelers",
    cluster == 5 ~ "Vesicle acidification",
    cluster == 6 ~ "RNA polymerase activity",
    cluster == 7 ~ "Ribosomal subunits",
    cluster == 8 ~ "cAMP-dependent kinase activity",
    cluster == 9 ~ "Exosomes",
    cluster == 10 ~ "Calcium transport",
    cluster == 11 ~ "Cilia",
    cluster == 12 ~ "Neuronal adhesion",
    cluster == 13 ~ "Amino acid transport",
    cluster == 14 ~ "Transcription initiation",
    cluster == 15 ~ "Translation initiation",
    cluster == 16 ~ "Glutamate signaling",
    cluster == 17 ~ "Semaphorin signaling",
    cluster == 18 ~ "ESCRT complex",
    cluster == 19 ~ "Calcium-dependent vesicle activity",
    cluster == 20 ~ "Cadherin",
    cluster == 21 ~ "Complex I",
    cluster == 22 ~ "Anaphase-promoting complex",
    cluster == 23 ~ "Cul4-RING E3 ubiquitin ligase complex",
    cluster == 24 ~ "Telomere binding",
    cluster == 25 ~ "Histone H3K14 acetyltransferase activity",
    cluster == 26 ~ "miRNA processing",
    cluster == 27 ~ "Pseudouridine synthesis"
  ))
## Save point! ------
saveRDS(adjusted_se,file="./results/early_neurodev/adjusted_se.rds")

saveRDS(gsva_df,file="./results/early_neurodev/gsva_df.rds")

saveRDS(gene_pathway_overlaps,file="./results/early_neurodev/gene_pathway_overlaps.rds")
saveRDS(isoform_pathway_overlaps,file="./results/early_neurodev/isoform_pathway_overlaps.rds")

saveRDS(gene_pathway_clusters,file="./results/early_neurodev/gene_pathway_clusters.rds")
saveRDS(isoform_pathway_clusters,file="./results/early_neurodev/isoform_pathway_clusters.rds")


## Which path is first? ----------------
gene_path_ranked <- gene_gsea_res |> 
  inner_join(gene_pathway_clusters,
             by=c("term_name"="name")) |> 
  mutate(
    tissue      = factor(tissue, levels = c(
      "iPSCs",
      "iPSC-Derived NPC",
      "iPSC-Derived Neuron",
      "Organoid"
    )),
    model_rank = as.numeric(tissue)) |> 
  group_by(cluster_label) |> 
  reframe(
    n_diag=n_distinct(diagnosis),
    n_tissue=n_distinct(tissue),
    n_dir=n_distinct(sign(NES)),
    med_logp=median(-log10(padj)),
    med_rank = mean(model_rank),
    early = weighted.mean(-log10(padj+1e-10),1/model_rank),
    n_terms=n_distinct(term_name))


isoform_path_ranked <- isoform_enr |> 
  inner_join(isoform_pathway_clusters,
             by=c("term_name"="name")) |> 
  mutate(
    tissue      = factor(tissue, levels = c(
      "iPSCs",
      "iPSC-Derived NPC",
      "iPSC-Derived Neuron",
      "Organoid"
    )),
    model_rank = as.numeric(tissue)) |> 
  group_by(cluster_label) |> 
  reframe(
    n_diag=n_distinct(diagnosis),
    n_tissue=n_distinct(tissue),
    med_logp=median(-log10(p_adjust)),
    med_rank = mean(model_rank),
    early = weighted.mean(-log10(p_adjust+1e-10),1/model_rank),
    n_terms=n_distinct(term_name)) 



gene_path_ranked |>
  ggplot(
    aes(
      x = reorder(cluster_label, med_rank),
      y = 1,
      fill = med_rank
    )
  ) +
  geom_tile() +
  scale_fill_gradientn(
    colors = palettes$dream |> rev()
    #colors = palettes$mako |> rev()
  ) +
  theme_custom() +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    plot.margin = margin(
      t = 5,
      r = 5,
      b = 5,
      l = 150
    )
  ) +
  labs(
    x = "",
    y = "",
    fill = "Median rank",
    title="Gene"
  )


isoform_path_ranked |>
  ggplot(
    aes(
      x = reorder(cluster_label, med_rank),
      y = 1,
      fill = med_rank
    )
  ) +
  geom_tile() +
  scale_fill_gradientn(
    colors = palettes$dream |> rev()
    #colors = palettes$mako |> rev()
  ) +
  theme_custom() +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    plot.margin = margin(
      t = 5,
      r = 5,
      b = 5,
      l = 150
    )
  ) +
  labs(
    x = "",
    y = "",
    fill = "Median rank",
    title="Isoform"
  )

## GSVA Plots --------

#### iPSCs Chromatin State -------------
ipsc_chrom_plot <- gsva_df |> 
  mutate(ei = glutamatergic_synapse_transmission - gabaergic_synapse_transmission) |> 
  mutate(eu_het = euchromatin - heterochromatin) |> 
  filter(model_label=="iPSCs") |> 
  ggplot(aes(
    x = diagnosis,
    y = eu_het,
    fill = diagnosis,
    color = diagnosis
  )) +
  geom_jitter(alpha=.1)+
  geom_boxplot(color="black") +
  ggpubr::stat_compare_means(
    ref.group = "TD",
    method = "t.test",
    label = "p.signif",
    hide.ns = F  
  ) +
  scale_y_continuous(expand = c(0,.02))+
  scale_x_discrete(labels = c(
    "TD"              = "TD",
    "ASD_16p11_2_del" = expression("ASD 16p11.2"[del]),
    "ASD_16p11_2_dup" = expression("ASD 16p11.2"[dup]),
    "ASD"             = expression("ASD"),
    "ASD_15q11_13"    = expression("ASD 15q11-13")
  ))+
  facet_wrap(~ model_label, scales = "free_x", nrow = 1)+
  scale_fill_manual(values = c(
    "TD"              = "#5399b0",
    "ASD_16p11_2_del" = "#A8CDECFF",
    "ASD_16p11_2_dup" = "#9B6981FF",
    "ASD"             = "#e19894",
    "ASD_15q11_13"    = "#7887A4FF"
  ),
  labels = c(
    "ASD_16p11_2_del" = expression("ASD 16p11.2"[del]),
    "ASD_16p11_2_dup" = expression("ASD 16p11.2"[dup]),
    "ASD"             = expression("ASD"),
    "ASD_15q11_13"    = expression("ASD 15q11-13")
  )) +
  scale_color_manual(values = c(
    "TD"              = "#5399b0",
    "ASD_16p11_2_del" = "#A8CDECFF",
    "ASD_16p11_2_dup" = "#9B6981FF",
    "ASD"             = "#e19894",
    "ASD_15q11_13"    = "#7887A4FF"
  ),
  labels = c(
    "ASD_16p11_2_del" = expression("ASD 16p11.2"[del]),
    "ASD_16p11_2_dup" = expression("ASD 16p11.2"[dup]),
    "ASD"             = expression("ASD"),
    "ASD_15q11_13"    = expression("ASD 15q11-13")
  )) +
  theme_custom() +
  guides(color="none")+
  labs(x = "", y = "Euchromatin Ratio", fill = "")
ipsc_chrom_plot

#### iPSC master regulator Tfs ----------
master_tfs <- c("PAX6","SOX1","SOX2","SOX3","OXT2","GPX2","ZIC1","ZIC3")


ipsc_tf_plot <- adjusted_se[rowData(adjusted_se)$gene_name %in% master_tfs,] |> 
  pivot_se() |>
  group_by(.sample) |> 
  reframe(goi=median(vst),
          model_label,
          diagnosis) |> 
  filter(model_label=="iPSCs") |> 
  ggplot(aes(
    x = diagnosis,
    y = goi,
    fill = diagnosis,
    color = diagnosis
  )) +
  geom_jitter(alpha=.1)+
  geom_boxplot(color="black") +
  ggpubr::stat_compare_means(
    ref.group = "TD",
    method = "t.test",
    label = "p.signif",
    hide.ns = F  
  ) +
  scale_y_continuous(expand = c(0,1))+
  scale_x_discrete(labels = c(
    "TD"              = "TD",
    "ASD_16p11_2_del" = expression("ASD 16p11.2"[del]),
    "ASD_16p11_2_dup" = expression("ASD 16p11.2"[dup]),
    "ASD"             = expression("ASD"),
    "ASD_15q11_13"    = expression("ASD 15q11-13")
  ))+
  facet_wrap(~ model_label, scales = "free_x", nrow = 1)+
  scale_fill_manual(values = c(
    "TD"              = "#5399b0",
    "ASD_16p11_2_del" = "#A8CDECFF",
    "ASD_16p11_2_dup" = "#9B6981FF",
    "ASD"             = "#e19894",
    "ASD_15q11_13"    = "#7887A4FF"
  ),
  labels = c(
    "ASD_16p11_2_del" = expression("ASD 16p11.2"[del]),
    "ASD_16p11_2_dup" = expression("ASD 16p11.2"[dup]),
    "ASD"             = expression("ASD"),
    "ASD_15q11_13"    = expression("ASD 15q11-13")
  )) +
  scale_color_manual(values = c(
    "TD"              = "#5399b0",
    "ASD_16p11_2_del" = "#A8CDECFF",
    "ASD_16p11_2_dup" = "#9B6981FF",
    "ASD"             = "#e19894",
    "ASD_15q11_13"    = "#7887A4FF"
  ),
  labels = c(
    "ASD_16p11_2_del" = expression("ASD 16p11.2"[del]),
    "ASD_16p11_2_dup" = expression("ASD 16p11.2"[dup]),
    "ASD"             = expression("ASD"),
    "ASD_15q11_13"    = expression("ASD 15q11-13")
  )) +
  theme_custom() +
  guides(color="none")+
  labs(x = "",
       y = expression("Master TFs"),
       fill = "")

ipsc_tf_plot

#### iPSCs Apical/Basal -------------
ipsc_apical_basal_plot <- gsva_df |> 
  mutate(ei = glutamatergic_synapse_transmission - gabaergic_synapse_transmission) |> 
  mutate(eu_het = euchromatin - heterochromatin) |> 
  filter(model_label=="iPSCs") |> 
  ggplot(aes(
    x = diagnosis,
    y = apical_basal,
    fill = diagnosis,
    color = diagnosis
  )) +
  geom_jitter(alpha=.1)+
  geom_boxplot(color="black") +
  ggpubr::stat_compare_means(
    ref.group = "TD",
    method = "t.test",
    label = "p.signif",
    hide.ns = F  
  ) +
  scale_y_continuous(expand = c(0,.1))+
  scale_x_discrete(labels = c(
    "TD"              = "TD",
    "ASD_16p11_2_del" = expression("ASD 16p11.2"[del]),
    "ASD_16p11_2_dup" = expression("ASD 16p11.2"[dup]),
    "ASD"             = expression("ASD"),
    "ASD_15q11_13"    = expression("ASD 15q11-13")
  ))+
  facet_wrap(~ model_label, scales = "free_x", nrow = 1)+
  scale_fill_manual(values = c(
    "TD"              = "#5399b0",
    "ASD_16p11_2_del" = "#A8CDECFF",
    "ASD_16p11_2_dup" = "#9B6981FF",
    "ASD"             = "#e19894",
    "ASD_15q11_13"    = "#7887A4FF"
  ),
  labels = c(
    "ASD_16p11_2_del" = expression("ASD 16p11.2"[del]),
    "ASD_16p11_2_dup" = expression("ASD 16p11.2"[dup]),
    "ASD"             = expression("ASD"),
    "ASD_15q11_13"    = expression("ASD 15q11-13")
  )) +
  scale_color_manual(values = c(
    "TD"              = "#5399b0",
    "ASD_16p11_2_del" = "#A8CDECFF",
    "ASD_16p11_2_dup" = "#9B6981FF",
    "ASD"             = "#e19894",
    "ASD_15q11_13"    = "#7887A4FF"
  ),
  labels = c(
    "ASD_16p11_2_del" = expression("ASD 16p11.2"[del]),
    "ASD_16p11_2_dup" = expression("ASD 16p11.2"[dup]),
    "ASD"             = expression("ASD"),
    "ASD_15q11_13"    = expression("ASD 15q11-13")
  )) +
  theme_custom() +
  guides(color="none")+
  labs(x = "", y = "Apical Basal Polarity", fill = "")

ipsc_apical_basal_plot

#### NPC/Neuron Mitosis -------
pathways <- c(
  # "gabaergic_neuron_differentiation",
  # "glutamatergic_neuron_differentiation",
  #"g1s",
  #"g2m",
  "mitotic"
  #"mitotic_exit"
  #"neuronal_apoptosis"
)

pathway_labels <- c(
  # "gabaergic_neuron_differentiation"    = "bold(GABAergic)",
  # "glutamatergic_neuron_differentiation" = "bold(Glutamatergic)",
  #"g1s"         = "bold(G[1]*S)",
  #"g2m"         = "bold(G[2]*M)",
  "mitotic"     = "bold(Mitotic)"
  #"mitotic_exit" = "bold(Mitotic~Exit)"
  #"neuronal_apoptosis" = "bold(Neu.~Apoptosis)"
)

cell_cycle_plot <- gsva_df |>
  filter(model_label %in% c("iPSC-Derived NPC", "iPSC-Derived Neuron")) |>
  pivot_longer(all_of(pathways), names_to = "pathway", values_to = "score") |>
  mutate(pathway = factor(pathway, levels = pathways)) |>
  mutate(model_label_clean = case_when(
    grepl("NPC",model_label) ~ "NPC",
    grepl("Neuron",model_label) ~ "Neuron",
  )) |> 
  mutate(model_label_clean = factor(
    model_label_clean,
    levels = c(
      "NPC","Neuron"
    )
  )) |> 
  ggplot(aes(
    x = model_label_clean,
    y = score,
    fill = diagnosis,
    color = diagnosis
  )) +
  geom_jitter(alpha=.1)+
  geom_boxplot(color="black") +
  ggpubr::stat_compare_means(
    method = "t.test",
    label = "p.signif",
    hide.ns = T
  ) +
  scale_y_continuous(expand=c(0,.1))+
  scale_fill_manual(values = c(
    "TD"  = "#5399b0",
    "ASD" = "#e19894"
  ) ) +
  scale_color_manual(values = c(
    "TD"  = "#5399b0",
    "ASD" = "#e19894"
  )) +
  guides(color="none")+
  facet_wrap(
    ~ pathway,scales="free_y",
    nrow = 1,
    labeller = as_labeller(pathway_labels,label_parsed)
  ) +
  theme_custom() +
  theme(legend.position = "bottom")+
  labs(x = "", y = "GSVA score", fill = "")

cell_cycle_plot
#### NPC/Neuron Diff. -------
pathways <- c(
  "gabaergic_neuron_differentiation",
  "glutamatergic_neuron_differentiation"
)

pathway_labels <- c(
  "gabaergic_neuron_differentiation"    = "bold(GABA~Diff.)",
  "glutamatergic_neuron_differentiation" = "bold(Glut.~Diff)"
)

neuro_diff_plot <- gsva_df |>
  filter(model_label %in% c("iPSC-Derived NPC", "iPSC-Derived Neuron")) |>
  pivot_longer(all_of(pathways), names_to = "pathway", values_to = "score") |>
  mutate(pathway = factor(pathway, levels = pathways)) |>
  mutate(model_label_clean = case_when(
    grepl("NPC",model_label) ~ "NPC",
    grepl("Neuron",model_label) ~ "Neuron",
  )) |> 
  mutate(model_label_clean = factor(
    model_label_clean,
    levels = c(
      "NPC","Neuron"
    )
  )) |> 
  ggplot(aes(
    x = model_label_clean,
    y = score,
    fill = diagnosis,
    color = diagnosis
  )) +
  geom_jitter(alpha=.1)+
  geom_boxplot(color="black") +
  ggpubr::stat_compare_means(
    method = "t.test",
    label = "p.signif",
    hide.ns = T
  ) +
  scale_y_continuous(expand=c(0,.1))+
  scale_fill_manual(values = c(
    "TD"  = "#5399b0",
    "ASD" = "#e19894"
  ) ) +
  scale_color_manual(values = c(
    "TD"  = "#5399b0",
    "ASD" = "#e19894"
  )) +
  guides(color="none")+
  facet_wrap(
    ~ pathway,
    scales="free_y",
    nrow = 1,
    labeller = as_labeller(pathway_labels,label_parsed)
  ) +
  theme_custom() +
  theme(legend.position = "bottom")+
  labs(x = "", y = "", fill = "")

neuro_diff_plot

#### E/I Data------
excit_markers <- read_tsv("./data/cell_markers/cell_type_category_rna_Excitatory.tsv") |> 
  pull(Gene)

inhib_markers <- read_tsv("./data/cell_markers/cell_type_category_rna_Inhibitory.tsv") |> 
  pull(Gene)

excit_expr <- adjusted_se[rowData(adjusted_se)$gene_name %in% excit_markers, ] |>
  pivot_se() |>
  group_by(.sample, diagnosis, model_label) |>
  summarise(excit = median(vst), .groups = "drop")

inhib_expr <- adjusted_se[rowData(adjusted_se)$gene_name %in% inhib_markers, ] |>
  pivot_se() |>
  group_by(.sample, diagnosis, model_label) |>
  summarise(inhib = median(vst), .groups = "drop")

#### E/I w Markers -----------
glut_gaba_marker_plot <- inner_join(excit_expr, inhib_expr, by = c(".sample", "diagnosis", "model_label")) |>
  mutate(ei_ratio = excit - inhib) |>
  filter(model_label == "Organoid" & !is.na(ei_ratio)) |>
  ggplot(aes(
    x    = diagnosis,
    y    = ei_ratio,
    fill = diagnosis,
    color = diagnosis
  )) +
  geom_jitter(alpha=.1)+
  geom_boxplot(color="black") +
  ggpubr::stat_compare_means(
    ref.group = "TD",
    method    = "t.test",
    label     = "p.signif",
    tip_length       = 0.01
  ) +
  scale_x_discrete(labels = c(
    "TD"              = "TD",
    "ASD_16p11_2_del" = expression("ASD 16p11.2"[del]),
    "ASD_16p11_2_dup" = expression("ASD 16p11.2"[dup]),
    "ASD"             = expression("ASD"),
    "ASD_15q11_13"    = expression("ASD 15q11-13")
  ))+
  scale_y_continuous(expand=c(0,.5))+
  scale_fill_manual(values = c(
    "TD"              = "#5399b0",
    "ASD_16p11_2_del" = "#A8CDECFF",
    "ASD_16p11_2_dup" = "#9B6981FF",
    "ASD"             = "#e19894",
    "ASD_15q11_13"    = "#7887A4FF"
  ),
  labels = c(
    "ASD_16p11_2_del" = expression("ASD 16p11.2"[del]),
    "ASD_16p11_2_dup" = expression("ASD 16p11.2"[dup]),
    "ASD"             = expression("ASD"),
    "ASD_15q11_13"    = expression("ASD 15q11-13")
  )) +
  scale_color_manual(values = c(
    "TD"              = "#5399b0",
    "ASD_16p11_2_del" = "#A8CDECFF",
    "ASD_16p11_2_dup" = "#9B6981FF",
    "ASD"             = "#e19894",
    "ASD_15q11_13"    = "#7887A4FF"
  ),
  labels = c(
    "ASD_16p11_2_del" = expression("ASD 16p11.2"[del]),
    "ASD_16p11_2_dup" = expression("ASD 16p11.2"[dup]),
    "ASD"             = expression("ASD"),
    "ASD_15q11_13"    = expression("ASD 15q11-13")
  )) +
  theme_custom() +
  facet_wrap(~ model_label, scales = "free_x", nrow = 1) +
  theme(
    axis.text.x  = element_text(angle = 60, hjust = 1),
    axis.ticks.x = element_blank()
  ) +
  guides(color = "none")+
  labs(x = "", y = "Glut./GABA Marker Gene Ratio", fill = "")

glut_gaba_marker_plot

#### E/I with Pathways -------------------
glut_gaba_act_plot <- gsva_df |> 
  mutate(ei = glutamatergic_synapse_transmission - gabaergic_synapse_transmission) |> 
  mutate(eu_het = euchromatin - heterochromatin) |> 
  mutate(gaba_glut_diff = glutamatergic_synapse_transmission - gabaergic_synapse_transmission  ) |> 
  filter(model_label=="Organoid") |> 
  ggplot(aes(
    x = diagnosis,
    y = gaba_glut_diff,
    fill = diagnosis,
    color = diagnosis
  )) +
  geom_jitter(alpha=.1)+
  geom_boxplot(color = "black") +
  ggpubr::stat_compare_means(
    ref.group = "TD",
    method = "t.test",
    label = "p.signif",
    hide.ns = F,label.y = 0.14
  ) +
  scale_y_continuous(expand = c(0,.1))+
  scale_x_discrete(labels = c(
    "TD"              = "TD",
    "ASD_16p11_2_del" = expression("ASD 16p11.2"[del]),
    "ASD_16p11_2_dup" = expression("ASD 16p11.2"[dup]),
    "ASD"             = expression("ASD"),
    "ASD_15q11_13"    = expression("ASD 15q11-13")
  ))+
  facet_wrap(~ model_label, scales = "free_x", nrow = 1)+
  scale_fill_manual(values = c(
    "TD"              = "#5399b0",
    "ASD_16p11_2_del" = "#A8CDECFF",
    "ASD_16p11_2_dup" = "#9B6981FF",
    "ASD"             = "#e19894",
    "ASD_15q11_13"    = "#7887A4FF"
  ),
  labels = c(
    "ASD_16p11_2_del" = expression("ASD 16p11.2"[del]),
    "ASD_16p11_2_dup" = expression("ASD 16p11.2"[dup]),
    "ASD"             = expression("ASD"),
    "ASD_15q11_13"    = expression("ASD 15q11-13")
  )) +
  scale_color_manual(values = c(
    "TD"              = "#5399b0",
    "ASD_16p11_2_del" = "#A8CDECFF",
    "ASD_16p11_2_dup" = "#9B6981FF",
    "ASD"             = "#e19894",
    "ASD_15q11_13"    = "#7887A4FF"
  ),
  labels = c(
    "ASD_16p11_2_del" = expression("ASD 16p11.2"[del]),
    "ASD_16p11_2_dup" = expression("ASD 16p11.2"[dup]),
    "ASD"             = expression("ASD"),
    "ASD_15q11_13"    = expression("ASD 15q11-13")
  )) +
  theme_custom() +
  guides(color ="none")+
  labs(x = "", y = "Glut./GABA Activity", fill = "")

glut_gaba_act_plot

#### iPSC Combined Plot ----------------

(ipsc_chrom_plot | ipsc_tf_plot | ipsc_apical_basal_plot)+plot_layout(guides = "collect")&theme(legend.position = "bottom")

#### NPC-Neuro Combined ---------------
(cell_cycle_plot|neuro_diff_plot)+plot_layout(guides = "collect",widths = c(1,2.3))&theme(legend.position = "bottom")


#### Organoid Glut./GABA Combined Plot ----------

(glut_gaba_marker_plot | glut_gaba_act_plot) + plot_layout(guides = "collect")&theme(legend.position = "bottom")
