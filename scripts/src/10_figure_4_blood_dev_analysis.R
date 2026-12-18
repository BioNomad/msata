# Blood Analysis - Figures -----------

## Libraries ------------------
library(tidyverse)
library(tidybulk)
library(fenr)
library(SummarizedExperiment)
library(patchwork)
library(ggpubr)

invisible(lapply(
  list.files(path = "./scripts/bin/",
             pattern = "*.R", full.names = TRUE),
  source))

## Load Data ------------
# degs
child_degs  <- readRDS("./results/blood_dev/child_degs.rds")
mother_degs <- readRDS("./results/blood_dev/mother_degs.rds")

# deconvolution res
asd_res   <- readRDS("./results/blood_dev/asd_res.rds")
asdmo_res <- readRDS("./results/blood_dev/asdmo_res.rds")

# gsea
blood_gsea_res     <- readRDS("./results/blood_dev/blood_gsea_res.rds")
blood_gsea_res_sig <- readRDS("./results/blood_dev/blood_gsea_res_sig.rds")

# adjusted objects
child_se_adjusted  <- readRDS("./results/blood_dev/child_se_adjusted.rds")
mother_se_adjusted <- readRDS("./results/blood_dev/mother_se_adjusted.rds")

# blood pathway clusters
blood_pathway_overlaps <- readRDS("./results/blood_dev/blood_pathway_overlaps.rds")
blood_pathway_clusters <- readRDS("./results/blood_dev/blood_pathway_clusters.rds")

## No. of Samples ------------
mother_se_adjusted |>
  pivot_sample() |> 
  dplyr::count(diagnosis,trimester) |> 
  dplyr::select(diagnosis, group=trimester, n) |> 
  mutate(cat="Mother") |> 
  bind_rows(
    child_se_adjusted |>
      pivot_sample() |> 
      filter(dev_stage %in% c(
        "Neonatal",
        "Early Childhood",
        "Late Childhood",
        "Adolescence" )) |> 
      dplyr::count(diagnosis,dev_stage) |> 
      dplyr::select(diagnosis, group=dev_stage, n) |> 
      mutate(cat="Child")
  ) |> 
  ggplot(
    aes(
      x = group,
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
    facet_grid(~cat,space="free",scales="free")+
  scale_color_manual(
    values = c("TRUE" = "white", "FALSE" = "black"),
    guide = "none"
  ) +
  scale_fill_gradientn(
    colors = palettes$ember_rose |> rev()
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

## PCA ---------
child_pca <- child_se_adjusted |>
  reduce_dimensions(method = "pca",
                    top=5000,
                    .abundance = log) |>
  pivot_sample()

child_pca |> 
  ggplot(aes(
    x=PC1,
    y=PC2,
    color=diagnosis
  ))+
  geom_point()+
  theme_custom()+
  scale_color_manual(values=blood_diag_cols)

mother_pca <- mother_se_adjusted |>
  reduce_dimensions(method = "pca",
                    top=5000,
                    .abundance = log) |>
  pivot_sample()

## DEG Bar plot ----------
mother_degs |> 
  mutate(group=trimester) |> 
  bind_rows(
    child_degs |> 
      mutate(group=dev_stage)
  ) |> 
  filter(P.Value<0.05) |> 
  mutate(direction=ifelse(sign(logFC)>0,
                          "Up",
                          "Down")) |> 
  dplyr::count(group,direction) |>
  mutate(group = factor(group, levels=c(
    "First Trimester",
    "Second Trimester",
    "Third Trimester",
    "Neonatal",
    "Early Childhood",
    "Late Childhood",
    "Adolescence"
  ) |> rev())) |> 
  group_by(group) |> 
  mutate(total=sum(n)) |> 
  ungroup() |> 
  ggplot(
    aes(
      x=n,
      y=group,
      fill=direction))+
  geom_col()+
  theme_custom()+
  scale_fill_manual(values=c(
    "#101563","#6b0e20") |> scales::alpha(.7))+
  labs(
    x="No. of DEGs",
    y="",
    fill=""
  )

## Blood Deconvolution Tile Plot ----------------------

### not clustered -------------
dplyr::bind_rows(
  asd_res,
  asdmo_res
) |>
  dplyr::filter(
    (term == "diagnosisASDMO") |
      (term == "diagnosisASD" & !dev_stage == "Young Adulthood")
  ) |>
  dplyr::mutate(
    x_var = dplyr::case_when(
      term == "diagnosisASDMO" ~ trimester,
      term == "diagnosisASD"   ~ dev_stage
    ),
    panel = dplyr::case_when(
      term == "diagnosisASDMO" ~ "ASDMO",
      term == "diagnosisASD"   ~ "ASD"
    ) |> factor(levels = c("ASDMO", "ASD")),
    cell_type = gsub("\\.", " ", cell_type),
    cell_type = gsub(" Tregs ", "Tregs", cell_type),
    p_cat     = ifelse(p.value < 0.1, "P < 0.1", NA)
  ) |>
  ggplot(aes(
    x    = x_var,
    y    = cell_type,
    fill = statistic
  )) +
  geom_tile(
    color     = "black",
    linewidth = 0.005
  ) +
  geom_point(
    aes(shape = p_cat),
    size  = 3,
    fill  = "grey90",
    color = "black",
    data  = ~ dplyr::filter(.x, !is.na(p_cat))
  ) +
  scale_shape_manual(
    values = c("P < 0.1" = 22)
  ) +
  facet_grid(
    ~ panel,
    scales = "free", space = "free"
  ) +
  scale_fill_gradient2(
    low      = "#101563",
    mid      = "white",
    high     = "#6b0e20",
    oob      = scales::squish,
    limits   = c(-3.5,3.5),
    midpoint = 0
  ) +
  theme_pubr(legend = "right") +
  rotate_x_text(angle = 45) +
  labs(
    x     = "",
    y     = "",
    fill  = "Statistic",
    shape = "",
    title = "ASD Immune Trends"
  ) +
  theme(
    plot.title       = element_text(face = "bold"),
    strip.text       = element_text(face = "bold"),
    strip.background = element_rect(fill = "white", 
                                    color = "grey30"),
    legend.position = "bottom",
    legend.title.position = "top",
    axis.text.x      = element_text(angle = 90, vjust = 0.3)
  )
### Flipped - not clustered ------------
dplyr::bind_rows(
  asd_res,
  asdmo_res
) |>
  dplyr::filter(
    (term == "diagnosisASDMO") |
      (term == "diagnosisASD" & !dev_stage == "Young Adulthood")
  ) |>
  mutate(x_var = dplyr::case_when(
    term == "diagnosisASDMO" ~ as.character(trimester),
    term == "diagnosisASD"   ~ as.character(dev_stage)
  ) |>
    factor(
      levels = c(
        "Third Trimester", "Second Trimester", "First Trimester",
        "Adolescence","Late Childhood", "Early Childhood","Neonatal"
      )
    )) |> 
  dplyr::mutate(
    panel = dplyr::case_when(
      term == "diagnosisASDMO" ~ "ASDMO",
      term == "diagnosisASD"   ~ "ASD"
    ) |> factor(levels = c("ASDMO", "ASD")),
    cell_type = gsub("\\.", " ", cell_type),
    cell_type = gsub(" Tregs ", "Tregs", cell_type),
    p_cat     = ifelse(p.value < 0.1, "P < 0.1", NA)
  ) |>
  ggplot(aes(
    x    = cell_type,
    y    = x_var,
    fill = statistic
  )) +
  geom_tile(
    color     = "black",
    linewidth = 0.005
  ) +
  geom_point(
    aes(shape = p_cat),
    size  = 3,
    fill  = "grey90",
    color = "black",
    data  = ~ dplyr::filter(.x, !is.na(p_cat))
  ) +
  scale_shape_manual(
    values = c("P < 0.1" = 22)
  ) +
  facet_grid(
    panel~.,
    scales = "free",
    space  = "free"
  ) +
  scale_fill_gradient2(
    low      = "#101563",
    mid      = "white",
    high     = "#6b0e20",
    oob      = scales::squish,
    midpoint = 0
  ) +
  theme_pubr(legend = "right") +
  labs(
    x     = "",
    y     = "",
    fill  = "Statistic",
    shape = "",
    title = "ASD Immune Trends"
  ) +
  theme(
    plot.title       = element_text(face = "bold"),
    strip.text.y     = element_text(face = "bold",angle = 0),
    strip.background = element_rect(fill = "white", color = "grey30"),
    legend.title.position = "top",
    legend.position = "top",
    axis.text.x      = element_text(angle = 45, 
                                    hjust = 1, 
                                    vjust = 1)
  )

### Clustered - Flipped ---------
dplyr::bind_rows(
  asd_res,
  asdmo_res
) |>
  dplyr::filter(
    (term == "diagnosisASDMO") |
      (term == "diagnosisASD" & !dev_stage == "Young Adulthood")
  ) |>
  dplyr::mutate(
    x_var = dplyr::case_when(
      term == "diagnosisASDMO" ~ trimester,
      term == "diagnosisASD"   ~ dev_stage
    ),
    panel = dplyr::case_when(
      term == "diagnosisASDMO" ~ "ASDMO",
      term == "diagnosisASD"   ~ "ASD"
    ) |> factor(levels = c("ASDMO", "ASD")),
    cell_type = gsub("\\.", " ", cell_type),
    cell_type = gsub(" Tregs ", "Tregs", cell_type),
    p_cat     = ifelse(p.value < 0.05, "P < 0.05", NA)
  ) |>
  dplyr::mutate(
    cell_type = factor(
      cell_type,
      levels = dplyr::pick(cell_type, panel, x_var, estimate) |>
        tidyr::pivot_wider(
          names_from  = c(panel, x_var),
          values_from = estimate,
          values_fill = 0
        ) |>
        tibble::column_to_rownames("cell_type") |>
        dist() |>
        hclust(method = "ward.D2") |>
        (\(h) rev(h$labels[h$order]))()
    )
  ) |>
  ggplot(aes(
    x    = x_var,
    y    = cell_type,
    fill = estimate
  )) +
  geom_tile(
    color     = "black",
    linewidth = 0.005
  ) +
  geom_point(
    aes(shape = p_cat),
    size  = 3,
    fill  = "grey90",
    color = "black",
    data  = ~ dplyr::filter(.x, !is.na(p_cat))
  ) +
  scale_shape_manual(
    values = c("P < 0.05" = 22)
  ) +
  facet_grid(
    panel ~ .,
    scales = "free", space = "free"
  ) +
  scale_fill_gradient2(
    low      = "#101563",
    mid      = "white",
    high     = "#6b0e20",
    oob      = scales::squish,
    midpoint = 0
  ) +
  theme_pubr(legend = "right") +
  rotate_x_text(angle = 45) +
  labs(
    x     = "",
    y     = "",
    fill  = "Estimate",
    shape = "",
    title = "ASD Immune Trends"
  ) +
  theme(
    plot.title       = element_text(face = "bold"),
    strip.text       = element_text(face = "bold"),
    strip.background = element_rect(fill = "white", color = "grey30"),
    axis.text.x      = element_text(angle = 45, hjust = 1)
  )+coord_flip()

### Just moms -----------
asdmo_res|>
  filter(term == "diagnosisASDMO") |> 
  mutate(
    cell_type = gsub("\\.", " ", cell_type),
    cell_type = gsub(" Tregs ", "Tregs", cell_type),
    p_cat     = ifelse(p.value < 0.05, "P < 0.05", NA),
    panel = "ASDMO"
  ) |> 
  ggplot(aes(
    x    = trimester,
    y    = reorder(cell_type,estimate),
    fill = estimate
  )) +
  geom_tile(
    color     = "black",
    linewidth = 0.005
  ) +
  geom_point(
    aes(shape = p_cat),
    size  = 3,
    fill  = "grey90",
    color = "black",
    data  = ~ dplyr::filter(.x, !is.na(p_cat))
  ) +
  scale_shape_manual(
    values = c("P < 0.05" = 22)
  ) +
  facet_grid(
    ~panel,
    scales = "free", space = "free"
  ) +
  scale_fill_gradient2(
    low      = "#101563",
    mid      = "white",
    high     = "#6b0e20",
    oob      = scales::squish,
    limits =c(-.7,.7),
    midpoint = 0
  ) +
  theme_pubr(legend = "right") +
  rotate_x_text(angle = 45) +
  labs(
    x     = "",
    y     = "",
    fill  = "Estimate",
    shape = "",
    title = "ASD Immune Trends"
  ) +
  theme(
    plot.title       = element_text(face = "bold"),
    strip.text       = element_text(face = "bold"),
    strip.background = element_rect(fill = "white", color = "grey30"),
    axis.text.x      = element_text(angle = 45, hjust = 1)
  )

### Just Children ------------
asd_res|>
  filter(term == "diagnosisASD") |> 
  filter(dev_stage != "Young Adulthood") |> 
  mutate(
    cell_type = gsub("\\.", " ", cell_type),
    cell_type = gsub(" Tregs ", "Tregs", cell_type),
    p_cat     = ifelse(p.value < 0.05, "P < 0.05", NA),
    panel = "ASD"
  ) |> 
  ggplot(aes(
    x    = dev_stage,
    y    = reorder(cell_type,estimate),
    fill = estimate
  )) +
  geom_tile(
    color     = "black",
    linewidth = 0.005
  ) +
  geom_point(
    aes(shape = p_cat),
    size  = 3,
    fill  = "grey90",
    color = "black",
    data  = ~ dplyr::filter(.x, !is.na(p_cat))
  ) +
  scale_shape_manual(
    values = c("P < 0.05" = 22)
  ) +
  facet_grid(
    ~panel,
    scales = "free", space = "free"
  ) +
  scale_fill_gradient2(
    low      = "#101563",
    mid      = "white",
    high     = "#6b0e20",
    oob      = scales::squish,
    limits =c(-.7,.7),
    midpoint = 0
  ) +
  theme_pubr(legend = "right") +
  rotate_x_text(angle = 45) +
  labs(
    x     = "",
    y     = "",
    fill  = "Estimate",
    shape = "",
    title = "ASD Immune Trends"
  ) +
  theme(
    plot.title       = element_text(face = "bold"),
    strip.text       = element_text(face = "bold"),
    strip.background = element_rect(fill = "white", color = "grey30"),
    axis.text.x      = element_text(angle = 45, hjust = 1)
  )


### Tile Plots -----------
dplyr::bind_rows(
  pivot_sample(mother_se_adjusted) |>
    add_fracs() |>
    dplyr::mutate(
      cohort = "Mother",
      x_var = as.character(trimester)
    ),
  pivot_sample(child_se_adjusted) |>
    dplyr::filter(dev_stage != "Young Adulthood") |>
    add_fracs() |>
    dplyr::mutate(
      cohort = "Child",
      x_var = as.character(dev_stage)
    )
) |>
  dplyr::select(cohort, x_var, diagnosis, dplyr::ends_with("_frac")) |>
  tidyr::pivot_longer(
    cols = dplyr::ends_with("_frac"),
    names_to = "ratio",
    values_to = "value"
  ) |>
  tidyr::drop_na(value, x_var) |>
  dplyr::filter(
    diagnosis %in% c("ASD", "ASDMO", "TD", "TDMO")
  ) |>
  dplyr::mutate(
    diagnosis = factor(
      diagnosis,
      levels = c("ASD", "ASDMO", "TD", "TDMO")
    ),
    value = as.numeric(scale(value)),
    .by = c(cohort, ratio)
  ) |>
  dplyr::group_by(cohort, ratio, x_var) |>
  dplyr::reframe(
    purrr::possibly(
      \(d) broom::tidy(t.test(value ~ diagnosis, data = d)),
      otherwise = dplyr::tibble()
    )(dplyr::pick(value, diagnosis))
  ) |>
  dplyr::mutate(
    cohort = factor(
      cohort,
      levels = c("Mother", "Child")
    ),
    x_var = factor(
      x_var,
      levels = c(
        "First Trimester", "Second Trimester", "Third Trimester",
        "Neonatal", "Early Childhood", "Late Childhood", "Adolescence"
      ) 
    ),
    p_cat = ifelse(p.value < 0.1, "P < 0.1", NA)
  ) |>
  dplyr::mutate(
    ratio = factor(
      ratio,
      levels = dplyr::pick(ratio, cohort, x_var, estimate) |>
        tidyr::pivot_wider(
          names_from = c(cohort, x_var),
          values_from = estimate,
          values_fill = 0
        ) |>
        tibble::column_to_rownames("ratio") |>
        dist() |>
        hclust(method = "ward.D2") |>
        (\(h) rev(h$labels[h$order]))()
    )
  ) |>
  ggplot(aes(
    x = x_var,
    y = ratio,
    fill = estimate
  )) +
  geom_tile(
    color = "black",
    linewidth = 0.005
  ) +
  geom_point(
    aes(shape = p_cat),
    size = 3,
    fill = "grey90",
    color = "black",
    data = ~ dplyr::filter(.x, !is.na(p_cat))
  ) +
  scale_shape_manual(
    values = c("P < 0.1" = 22)
  ) +
  facet_grid(
    ~ cohort,
    scales = "free_x",
    space = "free_x"
  ) +
  scale_fill_gradient2(
    low = "#101563",
    mid = "white",
    high = "#6b0e20",
    oob = scales::squish,
    midpoint = 0
  ) +
  scale_y_discrete(
    labels = c(
      cd4_naive_frac      = "CD4 naive / (naive + memory)",
      cd8_naive_frac      = "CD8 naive / (naive + memory)",
      b_naive_frac        = "B naive / (naive + memory)",
      cd4_t_frac          = "CD4 T / (CD4 + CD8 T)",
      classical_mono_frac = "Classical / all monocytes",
      mono_leuk_frac      = "Monocytes / (monocytes + lymphoid)",
      nk_lymph_frac       = "NK / lymphoid",
      b_lymph_frac        = "B cells / lymphoid",
      treg_cd4_frac = "Treg / CD4 T"
    )
  ) +
  theme_custom() +
  labs(
    x = "",
    y = "",
    fill = "ASD - TD, SD units",
    shape = ""
  )

### Line Plots -----------------
#### mothers --------------
purrr::map(mother_se_adjusted |>
             pivot_sample() |> 
             dplyr::select(B.memory:pDC) |>
             colnames(), ~ {
  immune_ratios |>
    dplyr::filter(
      ratio == .x,
      diagnosis %in% c("ASDMO", "TDMO")
    ) |>
    dplyr::group_by(ratio, diagnosis, x_var) |>
    dplyr::summarise(
      mean_lr = mean(value),
      se      = sd(value) / sqrt(dplyr::n()),
      .groups = "drop"
    ) |>
    mutate(ratio = case_when(
      ratio == "cd4_naive_frac"      ~ "CD4 naive / (naive + memory)",
      ratio == "cd8_naive_frac"      ~ "CD8 naive / (naive + memory)",
      ratio == "b_naive_frac"        ~ "B naive / (naive + memory)",
      ratio == "cd4_t_frac"          ~ "CD4 T / (CD4 + CD8 T)",
      ratio == "classical_mono_frac" ~ "Classical / all monocytes",
      ratio == "mono_leuk_frac"      ~ "Monocytes / (monocytes + lymphoid)",
      ratio == "nk_lymph_frac"       ~ "NK / lymphoid",
      ratio == "b_lymph_frac"        ~ "B cells / lymphoid",
      ratio == "treg_cd4_frac"       ~ "Treg /CD4 T",
      .default = ratio
    )) |>
    mutate(ratio = gsub("\\."," ",ratio),
           ratio = str_wrap(ratio,width = 15)) |> 
    ggplot(aes(
      x      = x_var,
      y      = mean_lr,
      color  = diagnosis,
      group  = diagnosis
    )) +
    # geom_hline(
    #   yintercept = 0,
    #   linetype   = "dashed",
    #   color      = "grey60"
    # ) +
    geom_errorbar(
      aes(
        ymin = mean_lr - se,
        ymax = mean_lr + se
      ),
      width = 0.15
    ) +
    geom_path(linewidth = 1) +
    geom_point(size = 2.5) +
    facet_wrap(
      ~ ratio,
      scales = "free_y"
    ) +
    scale_color_manual(values = blood_diag_cols) +
    theme_custom() +
    labs(
      x     = "",
      y     = "Signature",
      color = ""
    )
}) |>
  patchwork::wrap_plots(nrow = 5) +
  patchwork::plot_layout(guides = "collect")

#### children ----------
purrr::map(child_se_adjusted |>
             pivot_sample() |> 
             dplyr::select(B.memory:pDC) |>
             colnames(), ~ {
               immune_ratios |>
                 dplyr::filter(
                   ratio == .x,
                   diagnosis %in% c("ASD", "TD")
                 ) |>
                 dplyr::group_by(ratio, diagnosis, x_var) |>
                 dplyr::summarise(
                   mean_lr = mean(value),
                   se      = sd(value) / sqrt(dplyr::n()),
                   .groups = "drop"
                 ) |>
                 mutate(ratio = case_when(
                   ratio == "cd4_naive_frac"      ~ "CD4 naive / (naive + memory)",
                   ratio == "cd8_naive_frac"      ~ "CD8 naive / (naive + memory)",
                   ratio == "b_naive_frac"        ~ "B naive / (naive + memory)",
                   ratio == "cd4_t_frac"          ~ "CD4 T / (CD4 + CD8 T)",
                   ratio == "classical_mono_frac" ~ "Classical / all monocytes",
                   ratio == "mono_leuk_frac"      ~ "Monocytes / (monocytes + lymphoid)",
                   ratio == "nk_lymph_frac"       ~ "NK / lymphoid",
                   ratio == "b_lymph_frac"        ~ "B cells / lymphoid",
                   ratio == "treg_cd4_frac"       ~ "Treg /CD4 T",
                   .default = ratio
                 )) |>
                 mutate(ratio = gsub("\\."," ",ratio),
                        ratio = str_wrap(ratio,width = 15)) |> 
                 ggplot(aes(
                   x      = x_var,
                   y      = mean_lr,
                   color  = diagnosis,
                   group  = diagnosis
                 )) +
                 # geom_hline(
                 #   yintercept = 0,
                 #   linetype   = "dashed",
                 #   color      = "grey60"
                 # ) +
                 geom_errorbar(
                   aes(
                     ymin = mean_lr - se,
                     ymax = mean_lr + se
                   ),
                   width = 0.15
                 ) +
                 geom_path(linewidth = 1) +
                 geom_point(size = 2.5) +
                 facet_wrap(
                   ~ ratio,
                   scales = "free_y"
                 ) +
                 scale_color_manual(values = blood_diag_cols) +
                 theme_custom() +
                 labs(
                   x     = "",
                   y     = "Signature",
                   color = ""
                 )
             }) |>
  patchwork::wrap_plots(nrow = 5) +
  patchwork::plot_layout(guides = "collect")
### Monocytes - children ------------
immune_ratios |>
  dplyr::filter(
    ratio == "NK",
    diagnosis %in% c("ASDMO", "TDMO")
  ) |>
  dplyr::group_by(ratio, diagnosis, x_var) |>
  dplyr::reframe(
    mean_lr = mean(value),
    se      = sd(value) / sqrt(dplyr::n())
  ) |>
  dplyr::mutate(
    x_var = factor(
      x_var,
      levels = c(
        "First Trimester",
        "Second Trimester",
        "Third Trimester"
        # "Neonatal",
        # "Early Childhood",
        # "Late Childhood",
        # "Adolescence"
      )
    ),
    ratio = gsub("\\.", " ", ratio) |> stringr::str_wrap(width = 15)
  ) |>
  ggplot(aes(
    x     = x_var,
    y     = mean_lr,
    color = diagnosis,
    group = diagnosis
  )) +
  geom_errorbar(
    aes(
      ymin = mean_lr - se,
      ymax = mean_lr + se
    ),
    width = 0.15
  ) +
  geom_line(linewidth = 1) +
  geom_point(size = 2.5) +
  facet_wrap(
    ~ ratio,
    scales = "free_y"
  ) +
  scale_color_manual(values = blood_diag_cols) +
  theme_custom() +
  labs(
    x     = "",
    y     = "Signature",
    color = ""
  )

### Monocytes - children ------------
immune_ratios |>
  dplyr::filter(
    ratio == "Classical.monocyte",
    diagnosis %in% c("ASD", "TD")
  ) |>
  dplyr::group_by(ratio, diagnosis, x_var) |>
  dplyr::reframe(
    mean_lr = mean(value),
    se      = sd(value) / sqrt(dplyr::n())
  ) |>
  dplyr::mutate(
    x_var = factor(
      x_var,
      levels = c(
        # "First Trimester",
        # "Second Trimester",
        # "Third Trimester",
        "Neonatal",
        "Early Childhood",
        "Late Childhood",
        "Adolescence"
      )
    ),
    ratio = gsub("\\.", " ", ratio) |> stringr::str_wrap(width = 15)
  ) |>
  ggplot(aes(
    x     = x_var,
    y     = mean_lr,
    color = diagnosis,
    group = diagnosis
  )) +
  geom_errorbar(
    aes(
      ymin = mean_lr - se,
      ymax = mean_lr + se
    ),
    width = 0.15
  ) +
  geom_line(linewidth = 1) +
  geom_point(size = 2.5) +
  facet_wrap(
    ~ ratio,
    scales = "free_y"
  ) +
  scale_color_manual(values = blood_diag_cols) +
  theme_custom() +
  labs(
    x     = "",
    y     = "Signature",
    color = ""
  )

## GSEA -----------
### Heatmap ------------
blood_gsea_res |>
  inner_join(
    blood_pathway_clusters,
    by = c("term_name" = "name")
  ) |>
  summarise(
    med_nes = median(NES),
    .by = c(group, cluster_label)
  ) |>
  pivot_wider(
    names_from = cluster_label,
    values_from = med_nes
  ) |>
  column_to_rownames("group") |>
  cor(
    method = "spearman",
    use = "pairwise.complete.obs"
  ) |>
  (\(m) {
    h <- hclust(as.dist(1 - m))
    cl <- cutree(h, k = 2)[h$order]
    mod <- setNames(
      paste("Module", match(cl, unique(cl))),
      names(cl)
    )
    
    m[h$order, h$order] |>
      as.data.frame() |>
      rownames_to_column("x") |>
      pivot_longer(
        cols = -x,
        names_to = "y",
        values_to = "rho"
      ) |>
      mutate(
        module_x = mod[x],
        module_y = mod[y]
      )
  })() |>
  mutate(
    x = factor(x, levels = unique(x)),
    y = factor(y, levels = levels(x))
  ) |>
  ggplot(
    aes(
      x = x,
      y = y,
      fill = rho
    )
  ) +
  geom_tile() +
  facet_grid(
    module_y ~ module_x,
    scales = "free",
    space = "free"
  ) +
  scale_y_discrete(limits = rev) +
  scale_fill_gradient2(
    low = "#1d2671",
    mid = "white",
    high = "#c33764",
    midpoint = 0,
    limits = c(-1, 1)
  ) +
  coord_fixed() +
  theme_custom() +
  labs(
    fill = expression(~rho)
  ) +
  theme(
    axis.text.x = element_text(angle = 90, vjust = .3),
    axis.title = element_blank(),
    panel.spacing = unit(2, "pt"),
    legend.position = "bottom",
    legend.title.position = "top"
  )
### Trend Plot ---------
blood_gsea_res |> 
  inner_join(blood_pathway_clusters,
             by=c("term_name"="name")) |> 
  group_by(group,cluster_label) |> 
  reframe(med_nes = median(NES)) |>
  mutate(group = factor(group, levels=c(
    "First Trimester",
    "Second Trimester",
    "Third Trimester",
    "Neonatal",
    "Early Childhood",
    "Late Childhood",
    "Adolescence"
  ) )) |> 
  ggplot(aes(
    x = group,
    y = med_nes,
    group = 1,
    fill=med_nes,
    color=med_nes
  )) +
  geom_point(shape=21,color="black",size=3) +
  geom_line() +
  theme_custom() +
  scale_fill_gradient2(
    high = "#9B6981FF",
    mid = "white",
    low = "#5399b0",
    midpoint = 0
  ) +
  scale_color_gradient2(
    high = "#9B6981FF",
    mid = "white",
    low = "#5399b0",
    midpoint = 0
  ) +
  geom_hline(yintercept = 0,linetype="dashed")+
  facet_wrap(~cluster_label,nrow=3)+
  guides(color="none")+
  theme(axis.text.x = element_text(angle=90,vjust=.3))+
  labs(
    x="",
    y="Median NES",
    fill="Median NES"
  )

### Focused Trend Plot -----------
blood_gsea_res |> 
  inner_join(blood_pathway_clusters,
             by=c("term_name"="name")) |> 
  group_by(group,cluster_label) |> 
  reframe(med_nes = median(NES)) |>
  mutate(group = factor(group, levels=c(
    "First Trimester",
    "Second Trimester",
    "Third Trimester",
    "Neonatal",
    "Early Childhood",
    "Late Childhood",
    "Adolescence"
  ) )) |> 
  filter(cluster_label %in% c(
    "Voltage-gated potassium channels",
    "Proteasome"
  )) |> 
  ggplot(aes(
    x = group,
    y = med_nes,
    group = 1,
    fill=med_nes,
    color=med_nes
  )) +
  geom_point(shape=21,color="black",size=3) +
  geom_line() +
  theme_custom() +
  scale_fill_gradient2(
    high = "#9B6981FF",
    mid = "white",
    low = "#5399b0",
    midpoint = 0
  ) +
  scale_color_gradient2(
    high = "#9B6981FF",
    mid = "white",
    low = "#5399b0",
    midpoint = 0
  ) +
  geom_hline(yintercept = 0,linetype="dashed")+
  facet_wrap(~cluster_label,nrow=3)+
  guides(color="none")+
  theme(axis.text.x = element_text(angle=50,hjust=1),
        legend.position = "bottom",
        legend.title.position = "top")+
  labs(
    x="",
    y="Median NES",
    fill="Median NES"
  )

## Leading Edge Expression vs Immune Profiles -----------
### Leading edge genes per cluster ------------
ledge_genes <- blood_gsea_res |>
  inner_join(
    blood_pathway_clusters,
    by = c("term_name" = "name")
  ) |>
  separate_rows(leadingEdge,sep=",") |> 
  (\(df) split(df$leadingEdge,df$cluster_label))() |> 
  map(~.x |> unique())
  

### Module lookup ----
cluster_modules <- blood_gsea_res |>
  inner_join(
    blood_pathway_clusters,
    by = c("term_name" = "name")
  ) |>
  summarise(
    med_nes = median(NES),
    .by = c(group, cluster_label)
  ) |>
  pivot_wider(
    names_from = cluster_label,
    values_from = med_nes
  ) |>
  column_to_rownames("group") |>
  cor(
    method = "spearman",
    use = "pairwise.complete.obs"
  ) |>
  (\(m) {
    h <- hclust(as.dist(1 - m))
    cl <- cutree(h, k = 2)[h$order]
    
    tibble(
      pathway = names(cl),
      module = paste("Module", match(cl, unique(cl)))
    )
  })()


### Leading edge * diagnosis int. ------

child_ledge_immune_cor <- map(ledge_genes, ~{
  child_se_adjusted[.x[.x %in% rownames(child_se_adjusted)], ] |>
    assay("log") |>
    as.matrix() |>
    colMedians() |>
    as.data.frame() |>
    setNames("path") |>
    rownames_to_column(".sample") |>
    inner_join(
      pivot_sample(child_se_adjusted) |> 
        dplyr::select(c(
          .sample,dev_stage,diagnosis,B.memory:pDC
        )) |> 
        pivot_longer(
          cols = B.memory:pDC,
          names_to = "cell_type",
          values_to = "proportion"
        ),
      by = ".sample"
    ) |>
    dplyr::reframe(
      broom::tidy(
        lm(
          path ~ proportion * diagnosis,
          data = pick(path, proportion, diagnosis)
        )
      ),
      .by = c(cell_type, dev_stage)
    )
}) |>
  bind_rows(.id = "pathway") |>
  filter(dev_stage != "Young Adulthood") |> 
  filter(grepl(":",term))

mother_ledge_immune_cor <- map(ledge_genes, ~{
  mother_se_adjusted[.x[.x %in% rownames(mother_se_adjusted)], ] |>
    assay("log") |>
    as.matrix() |>
    colMedians() |>
    as.data.frame() |>
    setNames("path") |>
    rownames_to_column(".sample") |>
    inner_join(
      pivot_sample(mother_se_adjusted) |> 
        dplyr::select(c(
          .sample,trimester,diagnosis,B.memory:pDC
        )) |> 
        pivot_longer(
          cols = B.memory:pDC,
          names_to = "cell_type",
          values_to = "proportion"
        ),
      by = ".sample"
    ) |>
    dplyr::reframe(
      broom::tidy(
        lm(
          path ~ proportion * diagnosis,
          data = pick(path, proportion, diagnosis)
        )
      ),
      .by = c(cell_type, trimester)
    )
}) |>
  bind_rows(.id = "pathway") |> 
  filter(grepl(":",term))

### What cell types? ---------
ledge_child_plot <- child_ledge_immune_cor |>
  dplyr::inner_join(
    cluster_modules,
    by = "pathway"
  ) |> 
  dplyr::reframe(
    n_tests  = dplyr::n(),
    n_sig    = sum(p.value < 0.05),
    prop_sig = n_sig / n_tests,
    enrich   = prop_sig / 0.05,
    .by      = cell_type
  ) |>
  mutate(cat="ASD") |> 
  mutate(cell_type=gsub("\\.", " ", cell_type)) |> 
  dplyr::arrange(dplyr::desc(enrich)) |> 
  slice_head(n=10) |>
  ggplot(aes(
    x=n_sig,
    y=reorder(cell_type,n_sig),
    fill=n_sig
  ))+
  geom_col()+
  theme_custom()+
  facet_grid(~cat)+
  scale_fill_gradientn(
    colours = palettes$cosmic_dawn |> rev(),
    limits = c(0,15),
    oob = scales::squish)+
  labs(
    x="No. of Significant\nAssociations",
    y="",
    fill="No. of Significant\nAssociations"
  )+
  theme(
    axis.text.x = element_text(angle=0,hjust =.3)
  )

ledge_mother_plot <- mother_ledge_immune_cor |>
  dplyr::inner_join(
    cluster_modules,
    by = "pathway"
  ) |> 
  dplyr::reframe(
    n_tests  = dplyr::n(),
    n_sig    = sum(p.value < 0.05),
    prop_sig = n_sig / n_tests,
    enrich   = prop_sig / 0.05,
    .by      = cell_type
  ) |>
  mutate(cat="ASDMO") |> 
  filter(!is.na(enrich)) |> 
  mutate(cell_type=gsub("\\.", " ", cell_type)) |> 
  dplyr::arrange(dplyr::desc(enrich)) |> 
  slice_head(n=10) |> 
  ggplot(aes(
    x=n_sig,
    y=reorder(cell_type,n_sig),
    fill=n_sig
  ))+
  geom_col()+
  theme_custom()+
  facet_grid(~cat)+
  scale_fill_gradientn(
    colours = palettes$cosmic_dawn |> rev(),
    limits = c(0,15),
    oob = scales::squish)+
  xlim(c(0,15))+
  labs(
    x="No. of Significant\nAssociations",
    y="",
    fill="No. of Significant\nAssociations"
  )+
  theme(
    axis.text.x = element_text(angle=0,hjust =.3)
  )

(ledge_child_plot/ledge_mother_plot)+plot_layout(guides = "collect")


### END of Used Code ---------------

### Heatmap ----
### Module lookup ----
cluster_modules <- blood_gsea_res |>
  inner_join(
    blood_pathway_clusters,
    by = c("term_name" = "name")
  ) |>
  summarise(
    med_nes = median(NES),
    .by = c(group, cluster_label)
  ) |>
  pivot_wider(
    names_from = cluster_label,
    values_from = med_nes
  ) |>
  column_to_rownames("group") |>
  cor(
    method = "spearman",
    use = "pairwise.complete.obs"
  ) |>
  (\(m) {
    h <- hclust(as.dist(1 - m))
    cl <- cutree(h, k = 2)[h$order]
    
    tibble(
      pathway = names(cl),
      module = paste("Module", match(cl, unique(cl)))
    )
  })()

### Heatmap ----
immune_cor_sum_df <- child_ledge_immune_cor |>
  group_by(pathway, cell_type) |>
  reframe(med_r = median(estimate)) |>
  mutate(cohort = "Child") |>
  bind_rows(
    mother_ledge_immune_cor |>
      group_by(pathway, cell_type) |>
      reframe(med_r = median(estimate)) |>
      mutate(cohort = "Mother")
  ) |>
  inner_join(
    cluster_modules,
    by = "pathway"
  ) |> 
  mutate(cell_type = gsub("\\."," ",cell_type)) |> 
  mutate(cell_type = gsub("  "," ",cell_type)) |> 
  filter(!is.na(med_r)) |> 
  (\(d) {
    hc_order <- \(m) {
      if (nrow(m) < 3) return(rownames(m))
      h <- hclust(dist(m), method = "ward.D2")
      h$labels[h$order]
    }
    
    ct_levels <- d |>
      unite("col", pathway, cohort) |>
      pivot_wider(
        id_cols = cell_type,
        names_from = col,
        values_from = med_r,
        values_fill = 0
      ) |>
      column_to_rownames("cell_type") |>
      as.matrix() |>
      hc_order()
    
    path_levels <- d |>
      unite("col", cohort, cell_type) |>
      pivot_wider(
        id_cols = c(module, pathway),
        names_from = col,
        values_from = med_r,
        values_fill = 0
      ) |>
      split(~module) |>
      map(\(m) {
        m |>
          dplyr::select(-module) |>
          column_to_rownames("pathway") |>
          as.matrix() |>
          hc_order()
      }) |>
      unlist(use.names = FALSE)
    
    d |>
      mutate(
        pathway = factor(pathway, levels = path_levels),
        cell_type = factor(cell_type, levels = rev(ct_levels))
      )
  })() 

# not considering: dendritic cells, Tfh for children
# not considering: denditic, mast, nk, tfh, tgd cells for mothers
immune_cor_sum_df |> 
  filter((cohort == "Mother") & 
           !grepl("Dendritic|Mast|NK|Tfh|gamma",cell_type) |
           (cohort == "Child") & 
           !grepl("Dendritic|Tfh",cell_type)) |> 
  ggplot(
    aes(
      x = pathway,
      y = cell_type,
      fill = med_r
    )
  ) +
  geom_tile(
    color = "black",
    linewidth = 0.005
  ) +
  facet_grid(
    cohort ~ module,
    scales = "free",
    space = "free"
  ) +
  scale_fill_gradient2(
    low = "#1d2671",
    mid = "white",
    high = "#c33764",
    midpoint = 0,
    na.value = "grey90",
    limits = c(-0.3, 0.3),
    oob = scales::squish
  ) +
  theme_custom() +
  theme(
    axis.text.x = element_text(angle = 90, vjust=.3)
  ) +
  labs(
    x = "",
    y = "",
    fill = expression("Spearman " * rho)
  )

### Test ---------

child_ledge_immune_cor |> 
  inner_join(cluster_modules,
             by="pathway") |> 
  filter(!grepl("Dendritic|Tfh",cell_type)) |> 
  filter(module == "Module 1") |> 
  group_by(cell_type) |>
  reframe(med_r = median(estimate),
          max_r = max(estimate)) |>
  arrange(desc(med_r))
  

mother_ledge_immune_cor |> 
  inner_join(cluster_modules,
             by="pathway") |> 
  filter(!grepl("Dendritic|Mast|NK|follicular|gamma",cell_type)) |>
  filter(module == "Module 2") |> 
  group_by(cell_type) |>
  reframe(med_r = median(estimate),
          max_r = max(estimate)) |>
  arrange(desc(med_r))


#### Example Plot --------------
child_ledge_immune_cor |> 
  mutate(
    
    cell_type = gsub("\\.", " ", cell_type),
    cell_type = gsub(" Tregs ", "Tregs", cell_type),
    cell_type = str_wrap(cell_type,width = 20)
  ) |> 
  inner_join(cluster_modules,
             by="pathway") |> 
  filter(!grepl("Dendritic|follicular",cell_type)) |> 
  filter(module == "Module 1") |>
  filter(grepl("reg",cell_type)) |> 
  ggplot(aes(
    x=dev_stage,
    y=estimate,
    group = cell_type,
    color=estimate
  ))+
  geom_path(linewidth = 1)+
  geom_point(size=2)+
  geom_hline(yintercept = 0,
             linetype ="dashed",
             color = "grey30")+
  facet_wrap(~cell_type,nrow=3)+
  scale_color_gradient2(
    low = "#1d2671",
    mid = "grey90",
    high = "#c33764",
    midpoint = 0,
    na.value = "grey90",
    limits = c(-0.3, 0.3),
    oob = scales::squish
  ) +
  theme_custom()+
  labs(
    x="",
    y=expression("Module 1 "*~rho),
    color=expression("Module 1 "*~rho)
  )
  
#### Child Module 1 ---------
child_ledge_immune_cor |> 
  mutate(
    
    cell_type = gsub("\\.", " ", cell_type),
    cell_type = gsub(" Tregs ", "Tregs", cell_type),
    cell_type = str_wrap(cell_type,width = 20)
  ) |> 
  inner_join(cluster_modules,
             by="pathway") |> 
  filter(!grepl("Dendritic|follicular",cell_type)) |> 
  filter(module == "Module 1") |>
  ggplot(aes(
    x=dev_stage,
    y=estimate,
    group = cell_type,
    color=estimate
  ))+
  geom_path(linewidth = 1)+
  geom_point(size=2)+
  geom_hline(yintercept = 0,
             linetype ="dashed",
             color = "grey30")+
  facet_wrap(~cell_type,nrow=3)+
  scale_color_gradient2(
    low = "#1d2671",
    mid = "grey90",
    high = "#c33764",
    midpoint = 0,
    na.value = "grey90",
    limits = c(-0.3, 0.3),
    oob = scales::squish
  ) +
  theme_custom()+
  labs(
    x="",
    y=expression(~rho),
    color=expression(~rho),
    title = "Child Module 1 Pathway Correlations"
  )

#### Child Module 2 -------------
child_ledge_immune_cor |> 
  mutate(
    
    cell_type = gsub("\\.", " ", cell_type),
    cell_type = gsub(" Tregs ", "Tregs", cell_type),
    cell_type = str_wrap(cell_type,width = 20)
  ) |> 
  inner_join(cluster_modules,
             by="pathway") |> 
  filter(!grepl("Dendritic|follicular",cell_type)) |> 
  filter(module == "Module 2") |>
  ggplot(aes(
    x=dev_stage,
    y=estimate,
    group = cell_type,
    color=estimate
  ))+
  geom_path(linewidth = 1)+
  geom_point(size=2)+
  geom_hline(yintercept = 0,
             linetype ="dashed",
             color = "grey30")+
  facet_wrap(~cell_type,nrow=3)+
  scale_color_gradient2(
    low = "#1d2671",
    mid = "grey90",
    high = "#c33764",
    midpoint = 0,
    na.value = "grey90",
    limits = c(-0.3, 0.3),
    oob = scales::squish
  ) +
  theme_custom()+
  labs(
    x="",
    y=expression(~rho),
    color=expression(~rho),
    title = "Child Module 2 Pathway Correlations"
  )
#### Mother Module 1 ---------
mother_ledge_immune_cor |> 
  mutate(
    
    cell_type = gsub("\\.", " ", cell_type),
    cell_type = gsub(" Tregs ", "Tregs", cell_type),
    cell_type = str_wrap(cell_type,width = 20)
  ) |> 
  inner_join(cluster_modules,
             by="pathway") |>  
  filter(
    !grepl("Dendritic|Mast|NK|follicular|gamma",cell_type)) |>
  filter(module == "Module 1") |>
  ggplot(aes(
    x=trimester,
    y=estimate,
    group = cell_type,
    color=estimate
  ))+
  geom_path(linewidth = 1)+
  geom_point(size=2)+
  geom_hline(yintercept = 0,
             linetype ="dashed",
             color = "grey30")+
  facet_wrap(~cell_type,nrow=3)+
  scale_color_gradient2(
    low = "#1d2671",
    mid = "grey90",
    high = "#c33764",
    midpoint = 0,
    na.value = "grey90",
    limits = c(-0.3, 0.3),
    oob = scales::squish
  ) +
  theme_custom()+
  labs(
    x="",
    y=expression(~rho),
    color=expression(~rho),
    title = "Mother Module 1 Pathway Correlations"
  )

#### Mother Module 2 -------------
mother_ledge_immune_cor |> 
  mutate(
    
    cell_type = gsub("\\.", " ", cell_type),
    cell_type = gsub(" Tregs ", "Tregs", cell_type),
    cell_type = str_wrap(cell_type,width = 20)
  ) |> 
  inner_join(cluster_modules,
             by="pathway") |>  
  filter(
    !grepl("Dendritic|Mast|NK|follicular|gamma",cell_type)) |>
  filter(module == "Module 2") |>
  ggplot(aes(
    x=trimester,
    y=estimate,
    group = cell_type,
    color=estimate
  ))+
  geom_path(linewidth = 1)+
  geom_point(size=2)+
  geom_hline(yintercept = 0,
             linetype ="dashed",
             color = "grey30")+
  facet_wrap(~cell_type,nrow=3)+
  scale_color_gradient2(
    low = "#1d2671",
    mid = "grey90",
    high = "#c33764",
    midpoint = 0,
    na.value = "grey90",
    limits = c(-0.3, 0.3),
    oob = scales::squish
  ) +
  theme_custom()+
  labs(
    x="",
    y=expression(~rho),
    color=expression(~rho),
    title = "Mother Module 2 Pathway Correlations"
  )
