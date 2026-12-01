## max. code width ============================================================


## Libraries ==================================================================
suppressPackageStartupMessages({
  library(CrossAncestryGenPhen)
  library(data.table)
  library(ggnewscale)
  library(ggplot2)
  library(scales)
  library(patchwork)
  library(openxlsx)
})

## utils.R ====================================================================
source("R/utils.R")

## Parameters =================================================================
n_iter       <- 10
target_alpha <- 0.05

formats <- c("svg", "png")

# Data.table threads
setDTthreads(threads = 0)



## Paper ======================================================================
message("\nCreating paper figures...")
### save directories ----------------------------------------------------------
fig_dir <- file.path("results_major_review", "sims", "figures", paste0("sim_permutation", "_nsubsets_", n_iter))
tab_dir <- file.path("results_major_review", "sims", "tables", paste0("sim_permutation", "_nsubsets_", n_iter))

# Figures
fig_dir_main <- file.path(fig_dir, "main")
fig_dir_supp <- file.path(fig_dir, "supp")
if (!dir.exists(fig_dir_main)) dir.create(fig_dir_main, recursive = TRUE)
if (!dir.exists(fig_dir_supp)) dir.create(fig_dir_supp, recursive = TRUE)

# Tables
tab_dir_supp <- file.path(tab_dir, "supp")
tab_dir_fig  <- file.path(tab_dir, "fig")
if (!dir.exists(tab_dir_fig)) dir.create(tab_dir_fig, recursive = TRUE)
if (!dir.exists(tab_dir_supp)) dir.create(tab_dir_supp, recursive = TRUE)


## Results ====================================================================
### res directories  ----------------------------------------------------------
res_dirs <- list(
  BRCA = file.path("results_major_review", "sims", "analysis", "TCGA_BRCA"),
  UCEC = file.path("results_major_review", "sims", "analysis", "TCGA_UCEC"),
  THCA = file.path("results_major_review", "sims", "analysis", "TCGA_THCA")
)
sum_dir <- file.path("results_major_review", "sims", "analysis", "summary", paste0("sim_permutation", "_nsubsets_", n_iter))
stopifnot(length(unique(dirname(c(unlist(res_dirs), dirname(sum_dir))))) == 1)
# Create dir
if (!dir.exists(sum_dir)) dir.create(sum_dir, recursive = TRUE)

cfg_dirs <- list(
  BRCA = file.path("configs", "sims", "TCGA_BRCA"),
  UCEC = file.path("configs", "sims", "TCGA_UCEC"),
  THCA = file.path("configs", "sims", "TCGA_THCA")
)

### permutations --------------------------------------------------------------
if (!file.exists(file = file.path(sum_dir, "perm_res.rds"))) {

  message("Preparing 'perm_res' from individual results.")
  perm_res <- rbindlist(lapply(names(res_dirs), function(study) {

    fp    <- file.path(res_dirs[[study]], paste0("sim_permutation", "_nsubsets_", n_iter))
    files <- list.files(fp, "dge_res\\.rds$", recursive = TRUE, full.names = TRUE)
    techs <- sub("_.*$", "", basename(dirname(files)))

    cfg   <- list.files(cfg_dirs[[study]])
    message(sprintf("%s found %d/%d files at: %s", study, length(files), length(cfg), fp))

    # List of files + tech
    dts <- Map(function(f, t) {
      dt <- as.data.table(readRDS(f))
      dt[, tech := t]
    }, files, techs)

    out <- rbindlist(dts)
    out[, study := study] 
    out
  }), use.names = TRUE, fill = TRUE)

  # Save
  saveRDS(
    object = perm_res,
    file = file.path(
      sum_dir,
      "perm_res.rds"
    )
  )

} else {
  message("Loading 'perm_res' from: ", sum_dir)
  perm_res <- readRDS(file = file.path(sum_dir, "perm_res.rds"))
}


## Paper ======================================================================
message("\nCreating paper figures...")
### save directories ----------------------------------------------------------
fig_dir <- file.path("results_major_review", "sims", "figures", paste0("sim_permutation", "_nsubsets_", n_iter))
tab_dir <- file.path("results_major_review", "sims", "tables", paste0("sim_permutation", "_nsubsets_", n_iter))

# Figures
fig_dir_main <- file.path(fig_dir, "main")
fig_dir_supp <- file.path(fig_dir, "supp")
if (!dir.exists(fig_dir_main)) dir.create(fig_dir_main, recursive = TRUE)
if (!dir.exists(fig_dir_supp)) dir.create(fig_dir_supp, recursive = TRUE)

# Tables
tab_dir_supp <- file.path(tab_dir, "supp")
tab_dir_fig  <- file.path(tab_dir, "fig")
if (!dir.exists(tab_dir_fig)) dir.create(tab_dir_fig, recursive = TRUE)
if (!dir.exists(tab_dir_supp)) dir.create(tab_dir_supp, recursive = TRUE)


## Main Figure 2 ==============================================================
### panel F -------------------------------------------------------------------
configs <- c(
  "configs/sims/TCGA_BRCA/mrna_Basal_non-Basal_EUR_vs_EAS.json",
  "configs/sims/TCGA_THCA/mrna_Classical_vs_Follicular_EUR_vs_EAS.json"
)

p_imb_list  <- list()
p_perm_list <- list()
for (config_file in configs) {
  cfg   <- jsonlite::read_json(config_file)

  # Imbalance
  data <- readRDS(cfg$file)[[cfg$tech]]
  data <- filter_phenotype_ancestry(
    X = data$matr,
    M = data$meta,
    g_col = cfg$g_col,
    a_col = cfg$a_col,
    g_levels = c(cfg$g1, cfg$g2),
    a_levels = c(cfg$a1, cfg$a2),
    plot = FALSE,
    verbose = FALSE
  )

  # Rename g_col
  rename_group <- function(meta, g_col) {
    x <- as.character(meta[[g_col]])
    x[x == "non_Basal"] <- "non-Basal"
    
    if ("non-Basal" %in% x) {
      meta[[g_col]] <- factor(x, levels = c("non-Basal", "Basal"))
    } else {
      # Preserve original factor level order if it was already a factor
      orig_levs <- levels(meta[[g_col]])
      if (!is.null(orig_levs)) {
        meta[[g_col]] <- factor(x, levels = orig_levs)
      } else {
        meta[[g_col]] <- factor(x)
      }
    }
    meta
  }

  set_eur_first <- function(meta, a_col) {
    x <- as.character(meta[[a_col]])
    lev <- unique(c(levels(meta[[a_col]]), x))
    meta[[a_col]] <- factor(x, levels = c("EUR", setdiff(lev, "EUR")))
    meta
  }

  meta_X <- rename_group(data$X$meta, cfg$g_col)
  meta_Y <- rename_group(data$Y$meta, cfg$g_col)
  meta_X <- set_eur_first(meta_X, cfg$a_col)
  meta_Y <- set_eur_first(meta_Y, cfg$a_col)

  p_imb <- ggplot(
    data = rbind(meta_X, meta_Y),
    mapping = aes(
      x = !!sym(cfg$a_col),
      fill = !!sym(cfg$g_col)
    )
  ) +
  geom_bar(
    position = "dodge"
  ) +
  scale_fill_manual(
    name = NULL,
    values = cancer_cols
  ) +
  labs(
    title = cfg$study,
    x = "Ancestry",
    y = "Number patients"
  ) +
  theme_CrossAncestryGenPhen(
    legend_key = 1, 
    rotate = 45
  ) +
  theme(
    legend.position = "top", 
    legend.title.position = "left"
  )

  # Permutation
  d_panel_F <- perm_res[
    coef_type == "interaction" & 
    study == cfg$study & 
    a_2 == cfg$a2, 
  ]
  if (nrow(d_panel_F) == 0) next
  
  d_panel_F <- d_panel_F[strata %in% c("Imbalanced", "Ancestry balanced")][,
    .(P = sum(!is.na(p_adj) & p_adj < target_alpha)),
    by = .(study, method, strata, kind, perm_id)
  ]

  p_perm <- ggplot2::ggplot(
    mapping = ggplot2::aes(
      x = method,
      y = log10(P + 1)
    )
  ) +
  ggplot2::stat_summary(
    data = d_panel_F[d_panel_F$kind == "real", ],
    mapping = ggplot2::aes(
      fill = "Potential true positives (TP)"
    ),
    fun = "mean",
    geom = "col",
    color = "black",
    linewidth = 0.1,
    width = 0.8,
    position = ggplot2::position_dodge(
      width = 0.8
    )
  ) +
  ggplot2::stat_summary(
    data = d_panel_F[d_panel_F$kind == "perm", ],
    mapping = ggplot2::aes(
      fill = "DEGs in permuted data (FP)"
    ),
    fun = "mean",
    geom = "col",
    color = "black",
    linewidth = 0.1,
    width = 0.8,
    position = ggplot2::position_dodge(
      width = 0.8
    )
  ) +
  ggplot2::stat_summary(
    data = d_panel_F[d_panel_F$kind == "perm", ],
    mapping = ggplot2::aes(
    ),
    fun.data = "mean_sdl",
    fun.args = list(mult = 1),
    geom = "errorbar",
    color = "black",
    width = 0.2,
    linewidth = 0.2,
    position = ggplot2::position_dodge(
      width = 0.6
    )
  ) +
  ggplot2::stat_summary(
    data = d_panel_F[d_panel_F$kind == "real", ],
    fun = "mean",
    geom = "point",
    size = 0.25,
    stroke = 0.2,
    position = ggplot2::position_dodge(
      width = 0.6
    )
  ) +
  ggplot2::stat_summary(
    data = d_panel_F[d_panel_F$kind == "real", ],
    mapping = ggplot2::aes(
      fill  = "DEGs in original data (TP + FP)"
    ),
    fun = "mean",
    geom = "point",
    shape = 23,
    size = 1,
    color = "black",
    stroke = 0.1,
    position = ggplot2::position_dodge(
      width = 0.6
    )
  ) +
  ggplot2::scale_fill_manual(
    name = NULL,
    values = c(
      "DEGs in original data (TP + FP)" = "#008cdd",
      "Potential true positives (TP)"   = "#fc8d62",
      "DEGs in permuted data (FP)"      = "grey80"
    ),
    breaks = c(
      "DEGs in original data (TP + FP)",
      "Potential true positives (TP)", 
      "DEGs in permuted data (FP)"
    )
  ) +
  ggplot2::guides(
    color = ggplot2::guide_legend(
      ncol = 2,
      override.aes = list(
        size = 0.5, 
        stroke = 0.5
      )
    ),
    shape = ggplot2::guide_legend(
      ncol = 2,
      override.aes = list(
        size = 0.5,
        stroke = 0.5
      )
    ),
    fill = ggplot2::guide_legend(
      override.aes = list(
        size = c(1.5, NA, NA)
      )
    )
  ) +
  ggplot2::labs(
    x = "Method", 
    y = "Log10 # of identified DEGs"
  ) +
  theme_CrossAncestryGenPhen(
    legend_key = 1, 
    rotate = 45, 
    show_facets = TRUE,
    show_borders = FALSE
  ) +
  theme(
    panel.spacing.x = unit(0.15, "lines"),
    panel.spacing.y = unit(0.15, "lines"),
    legend.spacing.y = unit(10, "pt"),
    legend.margin = margin(0, 0, 0, 0)
  )

  # Add
  p_imb_list[[config_file]]  <- p_imb
  p_perm_list[[config_file]] <- p_perm
}

# Patchwork
p_imb_grid <- wrap_plots(
  p_imb_list,
  ncol = 2
)

p_perm_grid <- wrap_plots(
  p_perm_list,
  ncol = 2
) +
plot_layout(guides = "collect") &
theme(
  legend.position = "bottom",
  legend.direction = "vertical"
)

# Combine
main2_panel_F <- p_imb_grid / p_perm_grid +
  plot_layout(heights = c(0.5, 1))

# Save
for (ext in formats) {
  ggsaveDK(
    plot = main2_panel_F,
    file = file.path(
      fig_dir_main, 
      paste0("main2_panel_F.", ext)
    ),
    width = 20,
    height = 11,
    trimmed = FALSE,
    bg = "transparent"
  )
}

saveRDS(
  object = main2_panel_F,
  file = file.path(
    fig_dir_main, 
    "main2_panel_F.rds"
  )
)



## Review =====================================================================
message("\nCreating review figures...")
### save directories ----------------------------------------------------------
fig_dir <- file.path("results_major_review", "sims", "figures", paste0("sim_permutation", "_nsubsets_", n_iter), "review")
tab_dir <- file.path("results_major_review", "sims", "figures", paste0("sim_permutation", "_nsubsets_", n_iter), "review")
if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive = TRUE)
if (!dir.exists(tab_dir)) dir.create(tab_dir, recursive = TRUE)


## Reviewer 1 =================================================================
### R1.09 ---------------------------------------------------------------------
#### fig 1. -------------------------------------------------------------------
configs <- c(
  "configs/sims/TCGA_BRCA/mrna_Basal_non-Basal_EUR_vs_EAS.json",
  "configs/sims/TCGA_THCA/mrna_Classical_vs_Follicular_EUR_vs_EAS.json"
)

p_imb_list  <- list()
p_perm_list <- list()
for (config_file in configs) {
  cfg   <- jsonlite::read_json(config_file)

  # Imbalance
  data <- readRDS(cfg$file)[[cfg$tech]]
  data <- filter_phenotype_ancestry(
    X = data$matr,
    M = data$meta,
    g_col = cfg$g_col,
    a_col = cfg$a_col,
    g_levels = c(cfg$g1, cfg$g2),
    a_levels = c(cfg$a1, cfg$a2),
    plot = FALSE,
    verbose = FALSE
  )

  # Rename g_col
  rename_group <- function(meta, g_col) {
    x <- as.character(meta[[g_col]])
    x[x == "non_Basal"] <- "non-Basal"
    
    if ("non-Basal" %in% x) {
      meta[[g_col]] <- factor(x, levels = c("non-Basal", "Basal"))
    } else {
      # Preserve original factor level order if it was already a factor
      orig_levs <- levels(meta[[g_col]])
      if (!is.null(orig_levs)) {
        meta[[g_col]] <- factor(x, levels = orig_levs)
      } else {
        meta[[g_col]] <- factor(x)
      }
    }
    meta
  }

  set_eur_first <- function(meta, a_col) {
    x <- as.character(meta[[a_col]])
    lev <- unique(c(levels(meta[[a_col]]), x))
    meta[[a_col]] <- factor(x, levels = c("EUR", setdiff(lev, "EUR")))
    meta
  }

  meta_X <- rename_group(data$X$meta, cfg$g_col)
  meta_Y <- rename_group(data$Y$meta, cfg$g_col)
  meta_X <- set_eur_first(meta_X, cfg$a_col)
  meta_Y <- set_eur_first(meta_Y, cfg$a_col)

  p_imb <- ggplot(
    data = rbind(meta_X, meta_Y),
    mapping = aes(
      x = !!sym(cfg$a_col),
      fill = !!sym(cfg$g_col)
    )
  ) +
  geom_bar(
    position = "dodge"
  ) +
  scale_fill_manual(
    name = NULL,
    values = cancer_cols
  ) +
  labs(
    title = cfg$study,
    x = "Ancestry",
    y = "Number patients"
  ) +
  theme_CrossAncestryGenPhen(
    legend_key = 1, 
    rotate = 45
  ) +
  theme(
    legend.position = "top", 
    legend.title.position = "left"
  )

  # Permutation
  d_panel_F <- perm_res[
    coef_type == "interaction" & 
    study == cfg$study & 
    a_2 == cfg$a2, 
  ]
  if (nrow(d_panel_F) == 0) next
  
  d_panel_F <- d_panel_F[,
    .(P = sum(!is.na(p_adj) & p_adj < target_alpha)),
    by = .(study, method, strata, kind, perm_id)
  ][, strata := factor(strata, levels = c("Imbalanced", "Ancestry balanced", "Ancestry + cancer balanced"))]

  p_perm <- ggplot2::ggplot(
    mapping = ggplot2::aes(
      x = method,
      y = log10(P + 1)
    )
  ) +
  ggplot2::stat_summary(
    data = d_panel_F[d_panel_F$kind == "real", ],
    mapping = ggplot2::aes(
      fill = "Potential true positives (TP)"
    ),
    fun = "mean",
    geom = "col",
    color = "black",
    linewidth = 0.1,
    width = 0.6,
    position = ggplot2::position_dodge(
      width = 0.6
    )
  ) +
  ggplot2::stat_summary(
    data = d_panel_F[d_panel_F$kind == "perm", ],
    mapping = ggplot2::aes(
      fill = "DEGs in permuted data (FP)"
    ),
    fun = "mean",
    geom = "col",
    color = "black",
    linewidth = 0.1,
    width = 0.6,
    position = ggplot2::position_dodge(
      width = 0.6
    )
  ) +
  ggplot2::stat_summary(
    data = d_panel_F[d_panel_F$kind == "perm", ],
    mapping = ggplot2::aes(
    ),
    fun.data = "mean_sdl",
    fun.args = list(mult = 1),
    geom = "errorbar",
    color = "black",
    width = 0.2,
    linewidth = 0.2,
    position = ggplot2::position_dodge(
      width = 0.6
    )
  ) +
  ggplot2::stat_summary(
    data = d_panel_F[d_panel_F$kind == "real", ],
    fun = "mean",
    geom = "point",
    size = 0.25,
    stroke = 0.2,
    position = ggplot2::position_dodge(
      width = 0.6
    )
  ) +
  ggplot2::stat_summary(
    data = d_panel_F[d_panel_F$kind == "real", ],
    mapping = ggplot2::aes(
      fill  = "DEGs in original data (TP + FP)"
    ),
    fun = "mean",
    geom = "point",
    shape = 23,
    size = 1,
    color = "black",
    stroke = 0.1,
    position = ggplot2::position_dodge(
      width = 0.6
    )
  ) +
  ggplot2::scale_fill_manual(
    name = NULL,
    values = c(
      "DEGs in original data (TP + FP)" = "#008cdd",
      "Potential true positives (TP)"   = "#fc8d62",
      "DEGs in permuted data (FP)"      = "grey80"
    ),
    breaks = c(
      "DEGs in original data (TP + FP)",
      "Potential true positives (TP)", 
      "DEGs in permuted data (FP)"
    )
  ) +
  ggplot2::guides(
    color = ggplot2::guide_legend(
      ncol = 2,
      override.aes = list(
        size = 0.5, 
        stroke = 0.5
      )
    ),
    shape = ggplot2::guide_legend(
      ncol = 2,
      override.aes = list(
        size = 0.5,
        stroke = 0.5
      )
    ),
    fill = ggplot2::guide_legend(
      override.aes = list(
        size = c(1.5, NA, NA)
      )
    )
  ) +
  ggplot2::facet_grid(
    cols = ggplot2::vars(strata),
    labeller = labeller(
      strata = function(label) {
        label <- gsub(" balanced", "\nbalanced", label)
        label <- gsub("\\+ ", "+\n", label)
        label
      }
    ),
    scales = "free_x"
  ) +
  ggplot2::labs(
    x = "Method", 
    y = "Log10 # of identified DEGs"
  ) +
  theme_CrossAncestryGenPhen(
    legend_key = 1, 
    rotate = 45, 
    show_facets = TRUE,
    show_borders = TRUE
  ) +
  theme(
    panel.spacing.x = unit(0.15, "lines"),
    panel.spacing.y = unit(0.15, "lines"),
    legend.spacing.y = unit(10, "pt"),
    legend.margin = margin(0, 0, 0, 0)
  )

  # Add
  p_imb_list[[config_file]]  <- p_imb
  p_perm_list[[config_file]] <- p_perm
}

# Patchwork
p_imb_grid <- wrap_plots(
  p_imb_list,
  ncol = 2
)

p_perm_grid <- wrap_plots(
  p_perm_list,
  ncol = 2
) +
plot_layout(guides = "collect") &
theme(
  legend.position = "bottom",
  legend.direction = "vertical"
)

# Combine
r1.09.1 <- p_imb_grid / p_perm_grid +
  plot_layout(heights = c(0.5, 1))

# Save
for (ext in formats) {
  ggsaveDK(
    plot = r1.09.1,
    file = file.path(
      fig_dir, 
      paste0("r1.09.1.", ext)
    ),
    width = 20,
    height = 11,
    trimmed = FALSE,
    bg = "transparent"
  )
}

saveRDS(
  object = r1.09.1,
  file = file.path(
    fig_dir, 
    "r1.09.1.rds"
  )
)
