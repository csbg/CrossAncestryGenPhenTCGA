## max. code width ============================================================


## Libraries ==================================================================
suppressPackageStartupMessages({
  library(CrossAncestryGenPhen)
  library(ComplexHeatmap)
  library(data.table)
  library(ggnewscale)
  library(openxlsx)
  library(patchwork)
  library(yardstick)
  library(circlize)
  library(ggplot2)
  library(msigdbr)
  library(fgsea)
  library(ggh4x)
})

## utils.R ====================================================================
source("R/utils.R")

## Parameters =================================================================
n_iter       <- 10
target_alpha <- 0.1

formats  <- c("svg", "png")
settings <- list(
  title_gp    = gpar(fontsize = 6),
  labels_gp   = gpar(fontsize = 6),
  grid_width  = unit(0.2, "cm"), 
  grid_height = unit(0.2, "cm")
)

# Data.table threads
setDTthreads(threads = 0)



## Paper ======================================================================
message("\nCreating paper figures...")
### save directories ----------------------------------------------------------
fig_dir <- file.path("results_major_review", "tcga", "figures", paste0("subset_logistic_regression_prediction", "_nsubsets_", n_iter))
tab_dir <- file.path("results_major_review", "tcga", "tables", paste0("subset_logistic_regression_prediction", "_nsubsets_", n_iter))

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
### res directories -----------------------------------------------------------
res_dirs <- list(
  BRCA = file.path("results", "tcga", "analysis", "TCGA_BRCA"),
  UCEC = file.path("results", "tcga", "analysis", "TCGA_UCEC"),
  THCA = file.path("results", "tcga", "analysis", "TCGA_THCA")
)
sum_dir <- file.path("results", "tcga", "analysis", "summary", paste0("subset_logistic_regression_prediction", "_nsubsets_", n_iter))
stopifnot(length(unique(dirname(c(unlist(res_dirs), dirname(sum_dir))))) == 1)
# Create dir
if (!dir.exists(sum_dir)) dir.create(sum_dir, recursive = TRUE)

cfg_dirs <- list(
  BRCA = file.path("configs", "tcga", "TCGA_BRCA"),
  UCEC = file.path("configs", "tcga", "TCGA_UCEC"),
  THCA = file.path("configs", "tcga", "TCGA_THCA")
)

### prediction loss fraction --------------------------------------------------
if (!file.exists(file = file.path(sum_dir, "pred_loss.rds"))) {

  message("Preparing 'pred_loss' from individual results.")
  pred_loss <- rbindlist(lapply(names(res_dirs), function(study) {

    fp    <- file.path(res_dirs[[study]], paste0("subset_logistic_regression_prediction", "_nsubsets_", n_iter))
    files <- list.files(fp, "dge_res\\.rds$", recursive = TRUE, full.names = TRUE)
    techs <- sub("_.*$", "", basename(dirname(files)))

    cfg   <- list.files(cfg_dirs[[study]])
    message(sprintf("%s found %d/%d files at: %s", study, length(files), length(cfg), fp))

    # List of subset stats + tech
    dts <- Map(function(f,t) {
      dt <- as.data.table(readRDS(f)$subsets_stats)
      dt[, tech := t]
    }, files, techs)

    # Compute log losses → fractional summaries → bind
    ll <- lapply(dts, function(dt)
      dt[, .(logloss = mn_log_loss_vec(
        truth = droplevels(true), estimate = prob, event_level = "second")),
        by = .(iteration, coef_id, g_1, g_2, a_1, a_2, tech)]
    )

    # Summaries
    fr <- lapply(ll, function(dt) {
      meta <- unique(dt[, .(g_1, g_2, a_1, a_2, tech)])
      w <- dcast(dt, iteration ~ coef_id, value.var = "logloss")
      w[, frac := relationship_Y / relationship_X]

      # Add p-values
      B <- nrow(w)                                    # nr. of EUR-subsets
      p_left  <- (1 + sum(w$frac <= 1)) / (B + 1)     # tests frac > 1
      p_right <- (1 + sum(w$frac >= 1)) / (B + 1)     # tests frac < 1
      p_two_sided <- min(1, 2 * min(p_left, p_right)) # symmetric test

      sm <- w[, .(
          frac_mean = mean(frac),
          frac_q025 = quantile(frac, 0.025),
          frac_q975 = quantile(frac, 0.975),
          p_value   = p_two_sided
      )]

      cbind(meta, sm)
    })

    # Add phenotype and study
    out <- rbindlist(fr)
    out[, phenotype := gsub("_", "-", paste(g_1, "vs", g_2))]
    out[, study := study] 
    out
  }), use.names = TRUE, fill = TRUE)

  # Save
  saveRDS(
    object = pred_loss,
    file = file.path(
      sum_dir,
      "pred_loss.rds"
    )
  )

} else {
  message("Loading 'pred_loss' from: ", sum_dir)
  pred_loss <- readRDS(file = file.path(sum_dir, "pred_loss.rds"))
}

### prediction probabilities --------------------------------------------------
if (!file.exists(file = file.path(sum_dir, "pred_prob.rds"))) {

  message("Preparing 'pred_prob' from individual results.")
  pred_prob <- rbindlist(lapply(names(res_dirs), function(study) {
      ## Files 
      fp    <- file.path(res_dirs[[study]], paste0("subset_logistic_regression_prediction", "_nsubsets_", n_iter))
      files <- list.files(fp, "dge_res\\.rds$", recursive = TRUE, full.names = TRUE)
      techs <- sub("_.*$", "", basename(dirname(files)))

      cfg   <- list.files(cfg_dirs[[study]])
      message(sprintf("%s found %d/%d files at: %s", study, length(files), length(cfg), fp))

      # List of subset stats + tech
      dts <- Map(function(f,t) {
        dt <- as.data.table(readRDS(f)$subsets_stats)
        dt[, tech := t]
      }, files, techs)

      # Output
      out <- rbindlist(dts)
      out[, phenotype := gsub("_", "-", paste(g_1, "vs", g_2))]
      out[, study := study] 
      out
  }), use.names = TRUE, fill = TRUE)

  # Save
  saveRDS(
    object = pred_prob,
    file = file.path(
      sum_dir,
      "pred_prob.rds"
    )
  )

} else {
  message("Loading 'pred_prob' from: ", sum_dir)
  pred_prob <- readRDS(file = file.path(sum_dir, "pred_prob.rds"))
}

### prediction features -------------------------------------------------------
if (!file.exists(file = file.path(sum_dir, "pred_feat.rds"))) {

  message("Preparing 'pred_feat' from individual results.")
  pred_feat <- rbindlist(lapply(names(res_dirs), function(study) {

    fp    <- file.path(res_dirs[[study]], paste0("subset_logistic_regression_prediction", "_nsubsets_", n_iter))
    files <- list.files(fp, "dge_res\\.rds$", recursive = TRUE, full.names = TRUE)
    techs <- sub("_.*$", "", basename(dirname(files)))

    cfg   <- list.files(cfg_dirs[[study]])
    message(sprintf("%s found %d/%d files at: %s", study, length(files), length(cfg), fp))

    # List of subset stats + tech
    dts <- Map(function(f,t) {
      dt <- as.data.table(readRDS(f)$feature_stats)
      dt[, tech := t]
      dt[, l1_norm := estimate / sum(abs(estimate)), by = .(iteration)]
      dt
    }, files, techs)

    # Add phenotype and study
    out <- rbindlist(dts)
    out[, phenotype := gsub("_", "-", paste(g_1, "vs", g_2))]
    out[, study := study] 
    out
  }), use.names = TRUE, fill = TRUE)

  # Save
  saveRDS(
    object = pred_feat,
    file = file.path(
      sum_dir,
      "pred_feat.rds"
    )
  )

} else {
  message("Loading 'pred_feat' from: ", sum_dir)
  pred_feat <- readRDS(file = file.path(sum_dir, "pred_feat.rds"))
}

### ancestry-specific effects -------------------------------------------------
if (!file.exists(file = file.path(sum_dir, "limma_res.rds"))) {

  message("Preparing 'limma_res' from individual results.")
  limma_res <- rbindlist(lapply(names(res_dirs), function(study) {
    fp <- file.path(res_dirs[[study]], paste0("subset_limma_interaction_effect", "_nsubsets_", n_iter))
    files <- list.files(fp, pattern = "dge_res\\.rds$", recursive = TRUE, full.names = TRUE)

    cfg <- list.files(cfg_dirs[[study]])
    message(sprintf("%s found %d/%d files at: %s", study, length(files), length(cfg), fp))

    # Load all files
    all_files <- lapply(files, readRDS)
    dt <- rbindlist(lapply(all_files, \(x) x$summary_stats), use.names = TRUE, fill = TRUE)

    # Set phenotype
    dt[, phenotype := fcase(
      coef_id == "baseline_1", paste0(g_1),
      coef_id == "baseline_2", paste0(g_2),
      coef_id == "relationship_1", paste(g_1, "vs", g_2),
      coef_id == "relationship_2", paste(g_1, "vs", g_2),
      coef_id == "interaction", paste(g_1, "vs", g_2)
    )]
    dt[, phenotype := gsub("_", "-", phenotype)]
    dt
  }), fill = TRUE)

  # Save
  saveRDS(
    object = limma_res,
    file = file.path(
      sum_dir,
      "limma_res.rds"
    )
  )

} else {
  message("Loading 'limma_res' from: ", sum_dir)
  limma_res <- readRDS(file = file.path(sum_dir, "limma_res.rds"))
}

### prediction roc auc ---------------------------------------------------------
if (!file.exists(file = file.path(sum_dir, "pred_auc.rds"))) {

  message("Preparing 'pred_auc' from individual results.")
  pred_auc <- rbindlist(lapply(names(res_dirs), function(study) {

    fp    <- file.path(res_dirs[[study]], paste0("subset_logistic_regression_prediction", "_nsubsets_", n_iter))
    files <- list.files(fp, "dge_res\\.rds$", recursive = TRUE, full.names = TRUE)
    techs <- sub("_.*$", "", basename(dirname(files)))

    cfg   <- list.files(cfg_dirs[[study]])
    message(sprintf("%s found %d/%d files at: %s", study, length(files), length(cfg), fp))

    # List of subset stats + tech
    dts <- Map(function(f,t) {
      dt <- as.data.table(readRDS(f)$summary_stats)
      dt[, tech := t]
    }, files, techs)

    # Add phenotype and study
    out <- rbindlist(dts)
    out[, phenotype := gsub("_", "-", paste(g_1, "vs", g_2))]
    out[, study := study] 
    out
  }), use.names = TRUE, fill = TRUE)

  # Save
  saveRDS(
    object = pred_auc,
    file = file.path(
      sum_dir,
      "pred_auc.rds"
    )
  )

} else {
  message("Loading 'pred_auc' from: ", sum_dir)
  pred_auc <- readRDS(file = file.path(sum_dir, "pred_auc.rds"))
}


pred_loss_orig <- pred_loss

## Main Figure 4 ==============================================================
### panel B -------------------------------------------------------------------
main4_panel_B <- ggplot(
  data = pred_loss[, `:=`(
        T_obs = log2(frac_mean),
        p_adj = p.adjust(p_value, method = "BH")
      )
  ],
  mapping = aes(
    x = a_2,
    y = rename_phenotype(phenotype),
    color = T_obs,
    size = -log10(p_adj)
  )
) +
geom_point() +
scale_color_gradient2(
  name = expression(log[2] ~ (frac("non-EUR"["log loss"], "EUR"["log loss"]))),
  low  = "#4575b4",
  mid  = "white",
  high = "#d73027",
  midpoint = 0
) +
scale_size_continuous(
  name = expression(-log[10] * ( "adj. p-value" )),
  range = c(0.5, 2),
  breaks = scales::pretty_breaks(n = 3)
) +
facet_grid(
  cols = vars(tech),
  rows = vars(study),
  scales = "free_y",
  space  = "free_y",
  labeller = labeller(
    tech  = c(
      meth = "Methylation", 
      mrna = "Expression"
    )
  )
) +
labs(
  x = "Ancestry",
  y = "Cancer comparison"
) +
theme_CrossAncestryGenPhen(
  legend_key = 1,
  rotate = 45,
  show_borders = TRUE,
  show_grid = FALSE
) +
theme(
  panel.spacing.x = unit(0.15, "lines"),
  panel.spacing.y = unit(0.15, "lines"),
  legend.margin = margin(0, 0, 0, 0)
)

# Save
for (ext in formats){
  ggsaveDK(
    plot = main4_panel_B,
    file = file.path(
      fig_dir_main, 
      paste0("main4_panel_B.", ext)
    ),
    height = 5,
    width = 8,
    trimmed = FALSE,
    bg = "transparent"
  )
}

saveRDS(
  object = main4_panel_B,
  file = file.path(
    fig_dir_main, 
    "main4_panel_B.rds"
  )
)

### panel C -------------------------------------------------------------------
perm_auc <- pred_prob[,
  {
    # Observed AUC
    auc_obs <- roc_auc_vec(
      truth = droplevels(true),
      estimate = prob,
      event_level = "second"
    )

    # Permuted AUCs
    auc_perm <- replicate(
      100,
      roc_auc_vec(
        truth = sample(droplevels(true)),
        estimate = prob,
        event_level = "second"
      )
    )
    rbindlist(list(
      data.table(type = "Observed", AUC = auc_obs),
      data.table(type = "Permuted", AUC = auc_perm)
    ))
  },
  by = .(iteration, coef_id, coef_type, a_1, a_2, g_1, g_2, study, tech, phenotype)
][,
  .(
    AUC_mean = mean(AUC),
    CI_lower = quantile(AUC, 0.025, na.rm = TRUE),
    CI_upper = quantile(AUC, 0.975, na.rm = TRUE),
    n_iter   = uniqueN(iteration)
  ),
  by = .(type, coef_id, coef_type, a_1, a_2, g_1, g_2, study, tech, phenotype)
]

perm_auc[, ancestry := fifelse(coef_id == "relationship_X", a_1, a_2)]
perm_auc[, ancestry := fifelse(ancestry == "EUR", "subset-EUR", "non-EUR")]
perm_auc[, ancestry := factor(ancestry, levels = c("subset-EUR", "non-EUR"))]
perm_auc[, set := fifelse(ancestry == "subset-EUR", "Validation (EUR)", "Inference (non-EUR)")]
perm_auc[, set := factor(set, levels = c("Inference (non-EUR)", "Validation (EUR)"))]
perm_auc[, phenotype_p := vs_newline(rename_phenotype(phenotype))]
perm_auc[, phenotype_p := factor(phenotype_p, levels = c("Normal vs\nPrimary","Basal vs\nnon-Basal", "Luminal A vs\nLuminal B"))]

# Sample number
sample_n <- as.data.table(read.csv(file.path(sum_dir, "sample_n.csv")))
sample_n[, phenotype := sub("^[a-zA-Z0-9]+_(.*)_EUR_vs_.*$", "\\1", comp)]
sample_n[, phenotype := gsub("non_", "non-", phenotype)]
sample_n[, phenotype := gsub("_", " ", phenotype)]

sample_n[, g_col := gsub("_", "-", g_col)]
sample_n[g_col == "LumA", g_col := "Luminal A"]
sample_n[g_col == "LumB", g_col := "Luminal B"]

sample_n[, phenotype := vs_newline(rename_phenotype(phenotype))]
sample_n[, phenotype := factor(phenotype, levels = c("Normal vs\nPrimary", "Basal vs\nnon-Basal", "Luminal A vs\nLuminal B"))]

# Plots
p_list <- list()
for (t in c("meth", "mrna")) {

  # Common sample-size axis across technologies
  sample_n_max <- max(
    sample_n[study == "BRCA" & a_col %in% unique(perm_auc$a_2), n],
    na.rm = TRUE
  )
  sample_n_limits <- c(0, sample_n_max * 1.15)
  
  # Calculate performance overlaps (obs. versus perm.)
  perf_overlap <- merge(
    perm_auc[study == "BRCA" & tech == t & type == "Observed", .(a_2, set, phenotype_p, tech, AUC_mean)],
    perm_auc[study == "BRCA" & tech == t & type == "Permuted", .(a_2, set, phenotype_p, tech, CI_upper)],
    by = c("a_2", "set", "phenotype_p", "tech")
  )

  # Identify inconclusive prediction tasks
  inconclusive_tasks <- unique(perf_overlap[CI_upper >= AUC_mean, .(a_2, phenotype_p)])
  conclusive_tasks   <- unique(perf_overlap[CI_upper < AUC_mean, .(a_2, phenotype_p)])

  # Filter plotting data (comment out these lines to include all tasks)
  perm_auc_plot <- perm_auc[study == "BRCA" & tech == t][conclusive_tasks, on = .(a_2, phenotype_p), nomatch = 0]
  sample_n_plot <- sample_n[study == "BRCA" & tech == t & a_col %in% unique(perm_auc$a_2)][conclusive_tasks,on = .(a_col = a_2, phenotype = phenotype_p), nomatch = 0]

  # Inconclusive if error bar cross actual AUC perfomance
  inconclusive_c1 <- perf_overlap[CI_upper >= AUC_mean]
  inconclusive_c1[, a_2 := factor(a_2, levels = levels(factor(perm_auc$a_2)))]
  
  # Format background table for sample sizes (C.1)
  inconclusive_c2 <- copy(inconclusive_c1)
  setnames(inconclusive_c2, old = c("a_2", "phenotype_p"), new = c("a_col", "phenotype"))
  inconclusive_c2[, a_col := factor(a_col, levels = levels(factor(sample_n$a_col)))]

  # Identify observed bars that are inconclusive
  inconclusive_bars <- merge(
    perm_auc[study == "BRCA" & tech == t & type == "Observed", .(a_2, set, phenotype_p, AUC_mean)],
    inconclusive_c1[, .(a_2, phenotype_p)],
    by = c("a_2", "phenotype_p"),
    allow.cartesian = TRUE
  )
  
  inconclusive_bars[, inconclusive_fill := fifelse(
    set == "Validation (EUR)",
    "Inconclusive Validation",
    "Inconclusive Inference"
  )]

  # Plot model performance
  p_c1 <- ggplot(
    mapping = aes(x = a_2)
  ) +
  geom_col(
    data = perm_auc_plot[
      study == "BRCA" &
      tech == t &
      type == "Observed"
    ],
    mapping = aes(
      y = AUC_mean,
      fill = set
    ),
    position = position_dodge(width = 0.9),
    width = 0.9,
    linewidth = 0
  ) +
  # geom_col(
  #   data = inconclusive_bars,
  #   mapping = aes(
  #     y = AUC_mean,
  #     group = set,
  #     fill = inconclusive_fill,
  #     alpha = "Inconclusive"
  #   ),
  #   position = position_dodge(width = 0.9),
  #   width = 0.9,
  #   color = NA
  # ) +
  geom_errorbar(
    data = perm_auc_plot[
      study == "BRCA" &
      tech == t &
      type == "Permuted"
    ],
    mapping = aes(
      ymin = CI_lower,
      ymax = CI_upper,
      group = set,
      alpha = "Permuted AUC"
    ),
    position = position_dodge(width = 0.9),
    width = 0.2,
    linewidth = 0.3
  ) +
  geom_point(
    data = perm_auc_plot[
      study == "BRCA" &
      tech == t &
      type == "Permuted"
    ],
    mapping = aes(
      y = AUC_mean,
      group = set,
      alpha = "Permuted AUC"
    ),
    position = position_dodge(width = 0.9),
    shape = 18,
    size = 0.8
  ) +
  scale_fill_manual(
    name = "Model performance",
    values = c(
      "Inference (non-EUR)" = "orange",
      "Validation (EUR)" = "#0072B2",
      "Inconclusive Validation" = "grey65",
      "Inconclusive Inference" = "grey85"
    ),
    breaks = c(
      "Validation (EUR)",
      "Inference (non-EUR)"
    ),
    labels = c(
      "Validation (EUR)",
      "Inference (non-EUR)"
    ),
    guide = guide_legend(order = 1)
  ) +
  scale_alpha_manual(
    name = NULL,
    values = c(
      "Permuted AUC" = 1,
      "Inconclusive" = 1
    ),
    breaks = c(
      "Permuted AUC",
      "Inconclusive"
    ),
    guide = guide_legend(
      order = 2,
      override.aes = list(
        shape = 18,      # c(18, 22),
        fill = "black",  # c("black", "grey85"),
        color = "black", # c("black", "grey85"),
        alpha = 1
      )
    )
  ) +
  scale_y_continuous(
    breaks = scales::pretty_breaks(n = 4),
    expand = expansion(mult = c(0.1, 0.1))
  ) +
  facet_grid(
    rows = vars(phenotype_p),
    scales = "free",
    space = "free",
    labeller = labeller(
      phenotype = vs_newline,
      tech = c(
        meth = "Methylation",
        mrna = "Expression"
      )
    )
  ) +
  coord_flip() +
  labs(
    x = "Ancestry",
    y = "Mean ROC AUC"
  ) +
  theme_CrossAncestryGenPhen(
    legend_key = 1,
    show_borders = TRUE,
    show_facets = TRUE
  ) +
  theme(
    panel.spacing.x = unit(0.15, "lines"),
    panel.spacing.y = unit(0.15, "lines"),
    legend.margin = margin(0, 0, 0, 0),
    strip.text.y = element_blank()
  )
  
  # Plot sample sizes
  p_c2 <- ggplot(
    data = sample_n_plot[
      study == "BRCA" &
      tech == t &
      a_col %in% unique(perm_auc$a_2)
    ],
    mapping = aes(
      x = a_col, 
      y = n, 
      fill = g_col
    )
  ) +
  geom_col(
    linewidth = 0, 
    position = position_dodge(width = 0.9)
  ) +
  geom_text(
    mapping = aes(
      label = n
    ), 
    position = position_dodge(width = 0.9),
    hjust = -0.1,
    size = 1.5, 
    inherit.aes = TRUE
  ) +
  scale_fill_manual(
    name = "Cancer type",
    values = cancer_cols,
    breaks = c(
      "Normal", 
      "Primary", 
      "Basal", 
      "non-Basal", 
      "Luminal A", 
      "Luminal B"
    )
  ) + 
  facet_grid(
    rows = vars(phenotype), 
    scales = "free", 
    space = "free"
  ) +
  coord_flip(clip = "off") +
  scale_y_continuous(
    limits = sample_n_limits,
    breaks = c(0, 50, 125),
    expand = expansion(mult = c(0.05, 0.15))
  ) +
  labs(
    x = "Ancestry", 
    y = "Nr. samples"
  ) +
  theme_CrossAncestryGenPhen(
    legend_key = 1, 
    show_borders = FALSE
  ) +
  theme(
    panel.spacing.x = unit(0.15, "lines"), 
    panel.spacing.y = unit(0.15, "lines"),
    legend.margin = margin(0, 0, 0, 0), 
    plot.margin = margin(0, 0, 0, 0),
    axis.title.y = element_blank(), 
    axis.text.y = element_blank()
  )

  # Tech title
  p_c3 <- ggplot(
    data = sample_n_plot[
      study == "BRCA" &
      tech == t &
      a_col %in% unique(perm_auc$a_2)
    ],
    mapping = aes(
      x = a_col, 
      y = n, 
      fill = g_col
    )
  ) +
  facet_grid(
    rows = vars(tech), 
    scales = "free", 
    space = "free",
    labeller = labeller(
      tech  = c(
        meth = "Methylation", 
        mrna = "Expression"
      )
    )
  ) +
  coord_flip(clip = "off") +
  labs(
    title = NULL,
    x = NULL,
    y = NULL
  ) +
  theme_CrossAncestryGenPhen(
    show_borders = FALSE,
    show_axis = FALSE
  ) +
  theme(
    plot.margin = margin(0, 0, 0, 0),
    strip.text.y = element_text(margin = margin(0, 0, 0, 0)),
    axis.text.x = element_blank(),
    axis.text.y = element_blank()
  )
  
  # Append
  p_list[[t]] <- wrap_plots(p_c1, p_c2, p_c3, ncol = 3, widths = c(0.9, 0.75, 0.0001))
}

main4_panel_C <- wrap_plots(
  p_list[[1]] &
  theme(
    plot.margin  = margin(l = 0.1, t = 0, b = 0.1, r = 0.1, unit = "lines"),
    axis.title.x = element_blank(),
    axis.text.x  = element_blank()
  ),
  p_list[[2]] & 
  theme(
    plot.margin  = margin(l = 0.1, t = 0.1, b = 0, r = 0.1, unit = "lines")
  ),
  ncol = 1
) + plot_layout(guides = "collect")

# Save
for (ext in formats){
  ggsaveDK(
    plot = main4_panel_C,
    file = file.path(
      fig_dir_main, 
      paste0("main4_panel_C.", ext)
    ),
    height = 6,
    width = 8,
    trimmed = FALSE,
    bg = "transparent"
  )
}

saveRDS(
  object = main4_panel_C,
  file = file.path(
    fig_dir_main, 
    "main4_panel_C.rds"
  )
)

### panel D -------------------------------------------------------------------
overlap <- pred_feat[
  , .(mean_estimate = mean(estimate, na.rm = TRUE)),
  by = .(
    coef_id, coef_type, contrast, g_1, g_2, 
    a_1, a_2, study, tech, phenotype, feature
  )
][
  limma_res[coef_id == "interaction"],
  on = .(study, tech, phenotype, a_2, feature),
  nomatch = 0
][
  , .(
    n_sig     = sum(p_adj < target_alpha),
    n_nonzero = sum(mean_estimate != 0),
    n_both    = sum((p_adj < target_alpha) & (mean_estimate != 0)),
    recall    = sum((p_adj < target_alpha) & (mean_estimate != 0)) / 
                sum(mean_estimate != 0)
  ),
  by = .(study, tech, phenotype, a_2)
]

# Plot
main4_panel_D <- ggplot(
  mapping = aes(
    x = a_2,
    y = rename_phenotype(phenotype)
  )
) +
geom_tile(
  data = overlap[
    recall == 0
  ],
  mapping = aes(
    fill = "No overlap"
  ),
  color = "black",
  linewidth = 0.1,
  show.legend = TRUE
) +
scale_fill_manual(
  name = NULL,
  values = c("No overlap" = "grey90"),
  guide = guide_legend(
    override.aes = list(color = "black")
  )
) +
ggnewscale::new_scale_fill() +
geom_tile(
  data = overlap[
    recall != 0
  ],
  mapping = aes(
    fill = recall
  ),
  color = "black",
  linewidth = 0.1
) +
scale_fill_gradient(
  name  = "Recall of\nancestry-specific\ngenes",
  low   = "white",
  high  = "gold",
  guide = guide_colorbar(order = 1)
) +
facet_grid(
  rows = vars(study),
  cols = vars(tech),
  scales = "free",
  space  = "free",
     labeller = labeller(
    tech = c(meth = "Methylation", mrna = "Expression")
  )
) +
labs(
  x = "Ancestry",
  y = "Cancer comparison"
) +
theme_CrossAncestryGenPhen(
  legend_key = 1,
  rotate = 45,
  show_borders = TRUE
) +
theme(
  panel.spacing.x = unit(0.15, "lines"),
  panel.spacing.y = unit(0.15, "lines"),
  legend.spacing.y = unit(10, "pt"),
  legend.margin = margin(0, 0, 0, 0)
) 

# Save
for (ext in formats){
  ggsaveDK(
    plot = main4_panel_D,
    file = file.path(
      fig_dir_main, 
      paste0("main4_panel_D.", ext)
    ),
    height = 4,
    width = 8,
    trimmed = FALSE,
    bg = "transparent"
  )
}

saveRDS(
  object = main4_panel_D,
  file = file.path(
    fig_dir_main, 
    "main4_panel_D.rds"
  )
)

### panel E -------------------------------------------------------------------
feat <- unique(
  c(
    limma_res[
      study == "BRCA" & 
      tech == "mrna" &
      phenotype == "Basal vs non-Basal" &
      coef_id == "interaction" &
      p_adj < target_alpha
    ][
      , .(feature = head(feature, 15)), 
      by = a_2
    ][["feature"]],
    pred_feat[
      study == "BRCA" & 
      tech == "mrna" &
      phenotype == "Basal vs non-Basal",
      .(
        mean_estimate = mean(l1_norm, na.rm = TRUE),
        abs_estimate  = abs(mean(l1_norm, na.rm = TRUE))
      ),
      by = .(
        coef_id, coef_type, contrast, g_1, g_2, 
        a_1, a_2, study, tech, phenotype, feature
      )
    ][
      order(-abs_estimate),
      .(feature = head(feature, 20)),
      by = a_2
    ][["feature"]]
  )
)

# Plot
main4_panel_E <- wrap_plots(
  ggplot(
    data = pred_feat[
      study == "BRCA" & 
      tech == "mrna" &
      phenotype == "Basal vs non-Basal" &
      feature %in% feat,
      .(mean_estimate = mean(l1_norm, na.rm = TRUE)),
      by = .(
        coef_id, coef_type, contrast, g_1, g_2, 
        a_1, a_2, study, tech, phenotype, feature
      )
    ][
      , feature := factor(
        feature,
        levels = feat
      )
    ][
      , M := max(abs(mean_estimate), na.rm = TRUE)
    ][],
    mapping = aes(
      x = a_2, 
      y = feature, 
      fill = mean_estimate
    )
  ) +
  geom_tile() +
  scale_fill_gradient2(
    name = "L1 normalized\nmodel weights",
    low  = "#4575b4",
    mid  = "white",
    high = "#d73027",
    midpoint = 0,
    limits = {
      dt <- pred_feat[
        study == "BRCA" & 
        tech == "mrna" &
        phenotype == "Basal vs non-Basal" &
        feature %in% feat,
        .(mean_estimate = mean(l1_norm, na.rm = TRUE)),
        by = .(
          coef_id, coef_type, contrast, g_1, g_2, 
          a_1, a_2, study, tech, phenotype, feature
        )
      ]
      M <- max(abs(dt$mean_estimate), na.rm = TRUE)
      c(-M, M)
    }
  ) +
  labs(
    x = "Ancestry",
    y = "Feature"
  ) +
  theme_CrossAncestryGenPhen(
    legend_key = 1,
    rotate = 45, 
    show_borders = TRUE
  ) + 
  theme(
    panel.spacing.y = unit(0.15, "lines"),
    plot.margin = margin(r = 0.15, 0, 0, 0),
    legend.margin = margin(0, 0, 0, 0),
    axis.text.y = element_text(size = 4),
  ),
  ggplot(
    data = limma_res[
      study == "BRCA" & 
      tech == "mrna" &
      phenotype == "Basal vs non-Basal" &
      coef_id %in% c(
          "interaction", 
          "relationship_1" , 
          "relationship_2"
        ) &
      feature %in% feat
    ][
      , feature := factor(
        feature,
        levels = feat
      )
    ][],
    mapping = aes(
      x = a_2, 
      y = feature,
      size = -log10(p_adj),
      color = T_obs
    )
  ) +
  geom_point() +
  scale_color_gradient2(
    name = expression(log[2] *  ( "fold-change" )),
    low = "#4575b4",
    mid = "white",
    high = "#d73027",
    midpoint = 0
  ) +
  scale_size_continuous(
    name = expression(-log[10] * ( "adj. p-value" )),
    range = c(0.5, 1.8)
  ) +
  facet_grid(
    cols   = vars(coef_id),
    scales = "free_y",
    space  = "free_y",
    labeller = labeller(
      coef_id = c(
        interaction = "Ancestry-specific\neffect",
        relationship_1 = "EUR\ncancer effect",
        relationship_2 = "non-EUR\ncancer effect"
      )
    )
  ) + 
  labs(
    x = "Ancestry",
    y = "Feature"
  ) +
  theme_CrossAncestryGenPhen(
    rotate = 45, 
    legend_key = 1, 
    show_borders = TRUE
  ) + 
  theme(
    panel.spacing.x = unit(0.15, "lines"),
    plot.margin = margin(0, 0, 0, 0),
    legend.margin = margin(0, 0, 0, 0),
    axis.title.y = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank()
  ),
  ncol = 2
) + 
plot_layout(
  guides = "collect",
  widths = c(0.22, 1)
) 

# Save
ggsaveDK(
  plot = main4_panel_E,
  file = file.path(
    fig_dir_main, 
    "main4_panel_E.svg"
  ),
  height = 12,
  width = 10,
  trimmed = FALSE,
  bg = "transparent"
)

saveRDS(
  object = main4_panel_E,
  file = file.path(
    fig_dir_main, 
    "main4_panel_E.rds"
  )
)


## Supplementary Figure 4 =====================================================
### supp. 1 -------------------------------------------------------------------
nr_degs <- limma_res[
  coef_id == "interaction",
  .(nr_degs = uniqueN(feature[p_adj <= target_alpha])),
  by = .(study, phenotype, tech, a_2)
][
  , degs_val := log10(nr_degs + 1)
][
  pred_loss[
    , .(study, phenotype, tech, a_2, loss_val = T_obs)
  ],
  on = .(study, phenotype, tech, a_2)
]

# Correlation
nr_degs_cor <- nr_degs[
  , `:=`(
    ancestry_n = .N,
    ancestry_cor = cor_safe(degs_val, loss_val, .N)
  ),
  by = .(tech, a_2)
][
  , `:=`(
    across_n = .N,
    across_cor = cor_safe(degs_val, loss_val, .N)
  ),
  by = tech
][
  , rbindlist(list(
      unique(.SD[, .(
        tech,
        cor_type  = "Across",
        cor_value = across_cor,
        n         = across_n
      )]),
      unique(.SD[, .(
        tech,
        cor_type  = a_2,
        cor_value = ancestry_cor,
        n         = ancestry_n
      )])
    ))
][
  , cor_type := factor(
      cor_type,
      levels = c("Across", setdiff(unique(cor_type), "Across"))
    )
][
  , cor_group := fifelse(cor_type == "Across", "Across", "Ancestry")
][
  , cor_group := factor(
    cor_group, 
    levels = c("Across", "Ancestry")
  )
]

# Plot
main4_supp1 <- wrap_plots(
  ggplot(
    data = nr_degs,
    mapping = aes(
      x = degs_val,
      y = loss_val,
      color = a_2
    )
  ) +
  geom_polygon(
    data = {

      x <- nr_degs$degs_val
      y <- nr_degs$loss_val
      
      lims <- range(c(x, y))
      
      data.frame(
        x = c(lims[1], lims[1], lims[2]),
        y = c(lims[2], lims[1], lims[2])
      )
    },
    mapping = aes(
      x = x, 
      y = y
    ),
    inherit.aes = FALSE,
    fill = "grey80",
    alpha = 0.2
  ) +
  geom_point(
    size = 0.5,
    show.legend = FALSE
  ) +
  geom_smooth(
    mapping = aes(
      x = degs_val,
      y = loss_val
    ),
    linewidth = 0.7,
    formula = y ~ x,
    method = "lm",
    se = FALSE,
    color = "blue",
    inherit.aes = FALSE
  ) +
  scale_y_continuous(
    breaks = scales::pretty_breaks(n = 3),
    labels = scales::math_format(10^.x),
    expand = expansion(mult = 0.1)
  ) +
  scale_x_continuous(
    breaks = scales::pretty_breaks(n = 3),
    labels = scales::math_format(10^.x),
    expand = expansion(mult = 0.1)
  ) +
  facet_grid(
    rows = vars(tech),
    labeller = labeller(
      tech = c(meth = "Methylation", mrna = "Expression"),
    )
  ) +
  scale_color_manual(
    values = ancestry_cols
  ) +
  labs(
    color = "Ancestry",
    x = "# ancestry-specific effects",
    y = "log2FC of log loss (non-EUR/EUR)",
  ) +
  theme_CrossAncestryGenPhen(
    legend_key = 1,
    show_grid = FALSE,
    show_borders = TRUE
  ) +
  theme(
    panel.spacing.x = unit(0.15, "lines"),
    panel.spacing.y = unit(0.15, "lines"),
    legend.margin = margin(0, 0, 0, 0)
  ),
  ggplot(
    data = nr_degs_cor,
    mapping = aes(
      x = cor_type,
      y = cor_value,
      fill = cor_type
    )
  ) +
  geom_col(
    na.rm = TRUE
  ) +
  facet_grid(
    cols = vars(tech),
    labeller = labeller(
      tech = c(
        meth = "Methylation", 
        mrna = "Expression"
      ),
    )
  ) +
  scale_fill_manual(
    values = c(
      ancestry_cols,
      Across = "blue"
    )
  ) +
  labs(
    fill = "Ancestry",
    x = "Ancestry",
    y = "Correlation (Pearson)"
  ) +
  theme_CrossAncestryGenPhen(
    legend_key = 1,
    rotate = 45
  ) +
  theme(
    panel.spacing.x = unit(0.15, "lines"),
    panel.spacing.y = unit(0.15, "lines"),
    legend.margin = margin(0, 0, 0, 0)
  ),
  ncol = 2
) + plot_annotation(
  tag_levels = "a"
) &
theme(
  plot.tag = element_text(
    face = "bold",
    size = 10
  ),
  plot.tag.position = c(0, 1)
)

# Save
for (ext in formats) {
  ggsaveDK(
    plot = main4_supp1,
    file = file.path(
      fig_dir_supp, 
      paste0(
        "main4_supp1.", 
        ext
      )
    ),
    height = 7,
    width = 16,
    trimmed = FALSE,
    bg = "transparent"
  )
}

saveRDS(
  object = main4_supp1,
  file = file.path(
    fig_dir_supp, 
    "main4_supp1.rds"
  )
)


## Supplementary Table 4 ======================================================
### sample number -------------------------------------------------------------
sample_nr <- read.csv(file.path(sum_dir, "sample_n.csv"))
names(sample_nr)[names(sample_nr) == "a_col"] <- "ancestry"
names(sample_nr)[names(sample_nr) == "g_col"] <- "cancer"

write.xlsx(sample_nr, file = file.path(tab_dir_supp, "sample_nr.xlsx"))



## Review =====================================================================
message("\nCreating review figures...")
### save directories ----------------------------------------------------------
fig_dir <- file.path("results_major_review", "tcga", "figures", paste0("subset_logistic_regression_prediction", "_nsubsets_", n_iter), "review")
tab_dir <- file.path("results_major_review", "tcga", "tables", paste0("subset_logistic_regression_prediction", "_nsubsets_", n_iter), "review")
if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive = TRUE)
if (!dir.exists(tab_dir)) dir.create(tab_dir, recursive = TRUE)


## Reviewer 1 =================================================================
### R1.11 ---------------------------------------------------------------------
#### fig. 1 -------------------------------------------------------------------
r1.11.1 <- wrap_plots(
  ggplot(
    data = pred_feat, 
    mapping = aes(
      y = estimate, 
      x = rename_phenotype(phenotype),
      color = a_2
    )
  ) +
  geom_boxplot(
    linewidth = 0.1,
    outlier.size = 0.1
  ) +
  scale_color_manual(
    name = "Ancestry",
    values = ancestry_cols
  ) +
  scale_y_continuous(
    breaks = scales::pretty_breaks(n = 3)
  ) +
  ggh4x::facet_grid2(
    rows = vars(tech),
    cols = vars(study),
    scales = "free",
    independent = "y",
    labeller = labeller(
      tech = c(
        meth = "Methylation",
        mrna = "Expression"
      )
    )
  ) +
  labs(
    y = "Raw model weights", 
    x = "Comparison"
  ) +
  theme_CrossAncestryGenPhen(
    legend_key = 1,
    rotate = 45,
    show_borders = TRUE
  ) +
  theme(
    plot.margin = margin(0, 0, 0, 0),
    axis.title.x = element_blank(),
    axis.text.x = element_blank()
  ),
  ggplot(
    data = pred_feat, 
    mapping = aes(
      y = l1_norm, 
      x = rename_phenotype(phenotype),
      color = a_2
    )
  ) +
  geom_boxplot(
    linewidth = 0.1,
    outlier.size = 0.1
  ) +
  scale_color_manual(
    name = "Ancestry",
    values = ancestry_cols
  ) +
  scale_y_continuous(
    breaks = scales::pretty_breaks(n = 3)
  ) +
  ggh4x::facet_grid2(
    rows = vars(tech),
    cols = vars(study),
    scales = "free",
    independent = "y",
    labeller = labeller(
      tech = c(
        meth = "Methylation",
        mrna = "Expression"
      )
    )
  ) +
  labs(
    y = "L1 norm. model weights", 
    x = "Comparison"
  ) +
  theme_CrossAncestryGenPhen(
    legend_key = 1,
    rotate = 45,
    show_borders = TRUE
  ) +
  theme(
    plot.margin = margin(0, 0, 0, 0),
    strip.text.x = element_blank()
  ),
  ncol = 1
) + 
plot_layout(guides = "collect") +
plot_annotation(tag_levels = "a") &
theme(plot.tag = element_text(face = "bold", size = 10))

# Save
for (ext in formats){
  ggsaveDK(
    plot = r1.11.1,
    file = file.path(
      fig_dir, 
      paste0("r1.11.1.", ext)
    ),
    height = 10,
    width = 16,
    trimmed = FALSE,
    bg = "transparent"
  )
}

saveRDS(
  object = r1.11.1,
  file = file.path(
    fig_dir, 
    "r1.11.1.rds"
  )
)

#### fig. 2 -------------------------------------------------------------------
ht_list <- list()
for (t in c("mrna", "meth")) {

  calc_ccc_mat <- function(m) {
    mu  <- colMeans(m)
    cv  <- crossprod(sweep(m, 2, mu)) / nrow(m)
    v   <- diag(cv)
    den <- outer(v, v, "+") + outer(mu, mu, "-")^2
    ccc <- 2 * cv / den
    ccc[den == 0] <- 1
    ccc
  }

  # Long format
  dt <- pred_feat[study == "THCA" & tech == t]
  dt[, model_id := paste(study, tech, phenotype, a_2, paste0("Iter", iteration), sep = ":")]
  
  # Wide format
  dt_wide <- dcast(data = dt, formula = feature ~ model_id, value.var = c("estimate", "l1_norm"), sep = ":")
  dt_wide <- na.omit(dt_wide)
  
  # Matrix
  mat     <- as.matrix(dt_wide[, -1])
  cor_mat <- calc_ccc_mat(mat)
  diag(cor_mat) <- NA

  # Meta
  meta <- data.frame(model_id = colnames(cor_mat), stringsAsFactors = FALSE)
  meta$metric    <- sapply(strsplit(meta$model_id, ":"), function(x) x[1])
  meta$metric    <- ifelse(meta$metric == "estimate", "Raw", "L1 norm.")
  meta$study     <- sapply(strsplit(meta$model_id, ":"), function(x) x[2])
  meta$tech      <- sapply(strsplit(meta$model_id, ":"), function(x) x[3])
  meta$phenotype <- sapply(strsplit(meta$model_id, ":"), function(x) x[4])
  meta$ancestry  <- sapply(strsplit(meta$model_id, ":"), function(x) x[5])
  meta$iteration <- sapply(strsplit(meta$model_id, ":"), function(x) x[6])

  # Top annotation 
  anno_col_top <- HeatmapAnnotation(
    `Model weight` = meta$metric,
    `Comparison`   = meta$phenotype,
    `Ancetsry`     = meta$ancestry,
    col = list(`Model weight` = weight_cols, `Ancetsry` = ancestry_cols, `Comparison`  = phenotype_cols),
    annotation_name_side = "left",
    show_annotation_name = TRUE,
    annotation_name_gp   = gpar(fontsize = 6),
    simple_anno_size     = unit(0.2, "cm"), 
    show_legend = TRUE,
    annotation_legend_param = list(`Model weight` = settings, `Comparison` = settings, `Ancetsry` = settings)
  )

  # Left annotation
  anno_row_left <- rowAnnotation(
    `Model weight` = meta$metric,
    `Comparison`   = meta$phenotype,
    `Ancetsry`     = meta$ancestry,
    col = list(`Model weight` = weight_cols, `Ancetsry` = ancestry_cols, `Comparison` = phenotype_cols),
    annotation_name_side = "bottom",
    show_annotation_name = FALSE,
    annotation_name_gp   = gpar(fontsize = 6),
    simple_anno_size = unit(0.2, "cm"), 
    show_legend = FALSE,
    annotation_legend_param = list(`Model weight` = settings, `Comparison` = settings, `Ancetsry` = settings)
  )
  
  # Heatmap 
  ht_list[[t]] <- Heatmap(
    matrix = cor_mat,
    name   = "CCC",
    col    = colorRamp2(c(0, 0.5, 1), c("white", "orange", "red")),
    na_col = "gray90",

    column_title      = if (t == "mrna") {"THCA Expression"} else if (t == "meth") {"THCA Methylation"},
    column_title_side = "top",

    row_title         = NULL,
    row_title_side    = "right",
    
    cluster_rows    = FALSE,
    cluster_columns = FALSE,
    
    top_annotation  = anno_col_top,
    left_annotation = anno_row_left,
    
    show_row_names    = FALSE,
    show_column_names = FALSE,
    
    heatmap_legend_param = list(
      at = c(0, 0.5, 1),
      labels = c("0", "0.5", "1"),
      labels_gp = gpar(fontsize = 6),
      title_gp = gpar(fontsize = 6),
      legend_height = unit(1, "cm"),
      grid_width = unit(0.2, "cm")
    ),
    
    column_names_gp = gpar(fontsize = 6),
    row_names_gp    = gpar(fontsize = 6),
    column_title_gp = gpar(fontsize = 6),
    row_title_gp    = gpar(fontsize = 6),

    # Dimensions
    width  = unit(4.0, "cm"),
    height = unit(4.0, "cm")
  )
}

# Save
for (ext in formats) {
  save_heatmapsDK(
    plot = ht_list,
    file = file.path(
      fig_dir, 
      paste0("r1.11.2.", ext)
    ),
    height = 7.5,
    width = 16,
    ncol = 2,
    bg = "transparent"
  )
}

saveRDS(
  object = ht_list,
  file = file.path(
    fig_dir, 
    "r1.11.2.rds"
  )
)

### R1.14 ---------------------------------------------------------------------
#### fig. 1 -------------------------------------------------------------------
ht_list <- list()
for (s in c("BRCA", "THCA", "UCEC")) {

  ht_t <- list()
  for (t in c("meth", "mrna")) {

    # Long format
    dt <- pred_feat[study == s & tech == t]
    dt[, phenotype := rename_phenotype(phenotype)]
    dt[, model_id := paste(study, tech, phenotype, a_2, paste0("Iter", iteration), sep = "_")]
    
    # Wide format
    dt_wide <- dcast(data = dt, formula = feature ~ model_id, value.var = "l1_norm")
    dt_wide <- na.omit(dt_wide)

    # Matrix
    mat     <- as.matrix(dt_wide[, -1])
    cor_mat <- cor(mat, method = "spearman")
    diag(cor_mat) <- NA
    
    # Meta
    meta <- data.frame(model_id = colnames(cor_mat))
    meta$phenotype <- sapply(strsplit(meta$model_id, "_"), function(x) x[3])
    meta$ancestry  <- sapply(strsplit(meta$model_id, "_"), function(x) x[4])
    
    # Top annotation 
    if (t == c("meth", "mrna")[1]) {
      anno_col_top <- HeatmapAnnotation(
        `Comparison` = meta$phenotype,
        Ancestry     = meta$ancestry,
        col = list(Ancestry = ancestry_cols, `Comparison` = phenotype_cols),
        annotation_name_side = "left",
        show_annotation_name = TRUE,
        annotation_name_gp   = gpar(fontsize = 6),
        simple_anno_size     = unit(0.2, "cm"), 
        show_legend = TRUE,
        annotation_legend_param = list(`Comparison` = settings, Ancestry = settings)
      )
    } else {
      anno_col_top <- NULL
    }
    
    # Left annotation
    anno_row_left <- rowAnnotation(
      `Comparison` = meta$phenotype,
      Ancestry            = meta$ancestry,
      col = list(Ancestry = ancestry_cols, `Comparison` = phenotype_cols),
      annotation_name_side = "bottom",
      show_annotation_name = FALSE,
      annotation_name_gp   = gpar(fontsize = 6),
      simple_anno_size     = unit(0.2, "cm"), 
      show_legend = FALSE,
      annotation_legend_param = list(`Comparison` = settings, Ancestry = settings)
    )
    
    # Heatmap
    ht_t[[t]] <- ComplexHeatmap::Heatmap(
      matrix = cor_mat,
      name   = "Spearman\ncorrelation",

      col    = colorRamp2(c(-1, 0, 1), c("blue", "white", "red")),
      na_col = "gray90",

      column_title = s,
      row_title    = if (t == "mrna") {"Expression"} else if (t == "meth") {"Methylation"},

      column_title_side = "top",
      row_title_side    = "right",
      
      cluster_rows    = FALSE,
      cluster_columns = FALSE,
      
      top_annotation  = anno_col_top,
      left_annotation = anno_row_left,
      
      show_row_names    = FALSE,
      show_column_names = FALSE,
      
      heatmap_legend_param = list(
        at = c(-1, 0 ,1),
        labels = c("-1", "0", "1"),
        labels_gp = gpar(fontsize = 6),
        title_gp = gpar(fontsize = 6),
        legend_height = unit(1, "cm"),
        grid_width = unit(0.2, "cm")
      ),
      
      column_names_gp = gpar(fontsize = 6),
      row_names_gp    = gpar(fontsize = 6),
      column_title_gp = gpar(fontsize = 6),
      row_title_gp    = gpar(fontsize = 6),

      # Dimensions
      width  = unit(2.0, "cm"),
      height = unit(2.0, "cm")
    )
  }
  
  ht_list[[s]] <- Reduce(`%v%`, ht_t)
}

# Save
for (ext in formats) {
  save_heatmapsDK(
    plot = ht_list,
    file = file.path(
      fig_dir, 
      paste0("r1.14.1.", ext)
    ),
    height = 9,
    width = 16,
    ncol = 3,
    bg = "transparent"
  )
}

saveRDS(
  object = ht_list,
  file = file.path(
    fig_dir, 
    "r1.14.1.rds"
  )
)

#### fig. 2 -------------------------------------------------------------------
ht_list <- list()
for (s in c("BRCA", "THCA", "UCEC")) {

  ht_t <- list()
  for (t in c("meth", "mrna")) {

    # Long format
    dt <- pred_feat[study == s & tech == t]
    dt[, phenotype := rename_phenotype(phenotype)]
    dt[, model_id := paste(study, tech, phenotype, a_2, paste0("Iter", iteration), sep = "_")]
    
    # Wide format
    dt_wide <- dcast(data = dt, formula = feature ~ model_id, value.var = "l1_norm")
    dt_wide <- na.omit(dt_wide)

    # Matrix
    mat     <- as.matrix(dt_wide[, -1])
    cor_mat <- cor(mat, method = "pearson")
    diag(cor_mat) <- NA
    
    # Meta
    meta <- data.frame(model_id = colnames(cor_mat))
    meta$phenotype <- sapply(strsplit(meta$model_id, "_"), function(x) x[3])
    meta$ancestry  <- sapply(strsplit(meta$model_id, "_"), function(x) x[4])
    
    # Top annotation 
    if (t == c("meth", "mrna")[1]) {
      anno_col_top <- HeatmapAnnotation(
        `Comparison`   = meta$phenotype,
        Ancestry              = meta$ancestry,
        col = list(Ancestry = ancestry_cols, `Comparison` = phenotype_cols),
        annotation_name_side = "left",
        show_annotation_name = TRUE,
        annotation_name_gp   = gpar(fontsize = 6),
        simple_anno_size     = unit(0.2, "cm"), 
        show_legend = TRUE,
        annotation_legend_param = list(`Comparison` = settings, Ancestry = settings)
      )
    } else {
      anno_col_top <- NULL
    }
    
    # Left annotation
    anno_row_left <- rowAnnotation(
      `Comparison` = meta$phenotype,
      Ancestry            = meta$ancestry,
      col = list(Ancestry = ancestry_cols, `Comparison` = phenotype_cols),
      annotation_name_side = "bottom",
      show_annotation_name = FALSE,
      annotation_name_gp   = gpar(fontsize = 6),
      simple_anno_size     = unit(0.2, "cm"), 
      show_legend = FALSE,
      annotation_legend_param = list(`Comparison` = settings, Ancestry = settings)
    )
    
    # Heatmap
    ht_t[[t]] <- ComplexHeatmap::Heatmap(
      matrix = cor_mat,
      name   = "Spearman\ncorrealtion",

      col    = colorRamp2(c(-1, 0, 1), c("blue", "white", "red")),
      na_col = "gray90",

      column_title = s,
      row_title    = if (t == "mrna") {"Expression"} else if (t == "meth") {"Methylation"},

      column_title_side = "top",
      row_title_side    = "right",
      
      cluster_rows    = FALSE,
      cluster_columns = FALSE,
      
      top_annotation  = anno_col_top,
      left_annotation = anno_row_left,
      
      show_row_names    = FALSE,
      show_column_names = FALSE,
      
      heatmap_legend_param = list(
        at = c(-1, 0 ,1),
        labels = c("-1", "0", "1"),
        labels_gp = gpar(fontsize = 6),
        title_gp = gpar(fontsize = 6),
        legend_height = unit(1, "cm"),
        grid_width = unit(0.2, "cm")
      ),
      
      column_names_gp = gpar(fontsize = 6),
      row_names_gp    = gpar(fontsize = 6),
      column_title_gp = gpar(fontsize = 6),
      row_title_gp    = gpar(fontsize = 6),

      # Dimensions
      width  = unit(2.0, "cm"),
      height = unit(2.0, "cm")
    )
  }
  
  ht_list[[s]] <- Reduce(`%v%`, ht_t)
}

# Save
for (ext in formats) {
  save_heatmapsDK(
    plot = ht_list,
    file = file.path(
      fig_dir, 
      paste0("r1.14.2.", ext)
    ),
    height = 9,
    width = 16,
    ncol = 3,
    bg = "transparent"
  )
}

saveRDS(
  object = ht_list,
  file = file.path(
    fig_dir, 
    "r1.14.2.rds"
  )
)

#### fig. 3 -------------------------------------------------------------------
ht_list <- list()
for (s in c("BRCA", "THCA", "UCEC")) {

  ht_t <- list()
  for (t in c("meth", "mrna")) {
    
    # Long format
    dt <- pred_feat[study == s & tech == t]
    dt[, phenotype := rename_phenotype(phenotype)]
    dt[, model_id := paste(study, tech, phenotype, a_2, paste0("Iter", iteration), sep = "_")]
    
    # Top 100 features per model
    model_names  <- unique(dt$model_id)
    top_100_list <- list()
    
    for (mod in model_names) {
      mod_data            <- dt[model_id == mod][order(-abs(l1_norm))]
      top_features        <- mod_data[l1_norm != 0, feature][1:100]
      top_100_list[[mod]] <- na.omit(top_features)
    }
    
    # Jaccard matrix
    n_models <- length(model_names)
    jaccard_mat <- matrix(NA, nrow = n_models, ncol = n_models, dimnames = list(model_names, model_names))
    
    for (i in 1:n_models) {
      for (j in 1:n_models) {
        if (i == j) {
          jaccard_mat[i, j] <- NA 
        } else {
          set_A <- top_100_list[[model_names[i]]]
          set_B <- top_100_list[[model_names[j]]]
          
          intersection <- length(intersect(set_A, set_B))
          union_set    <- length(union(set_A, set_B))
          
          jaccard_mat[i, j] <- if (union_set > 0) intersection / union_set else 0
        }
      }
    }
    
    # Meta
    meta <- data.frame(model_id = colnames(jaccard_mat))
    meta$phenotype <- sapply(strsplit(meta$model_id, "_"), function(x) x[3])
    meta$ancestry  <- sapply(strsplit(meta$model_id, "_"), function(x) x[4])
    
    # Top annotation 
    if (t == c("meth", "mrna")[1]) {
      anno_col_top <- HeatmapAnnotation(
        `Comparison`   = meta$phenotype,
        Ancestry              = meta$ancestry,
        col = list(Ancestry = ancestry_cols, `Comparison` = phenotype_cols),
        annotation_name_side = "left",
        show_annotation_name = TRUE,
        annotation_name_gp   = gpar(fontsize = 6),
        simple_anno_size     = unit(0.2, "cm"), 
        show_legend = TRUE,
        annotation_legend_param = list(`Comparison` = settings, Ancestry = settings)
      )
    } else {
      anno_col_top <- NULL
    }
    
    # Left annotation
    anno_row_left <- rowAnnotation(
      `Comparison` = meta$phenotype,
      Ancestry            = meta$ancestry,
      col = list(Ancestry = ancestry_cols, `Comparison` = phenotype_cols),
      annotation_name_side = "bottom",
      show_annotation_name = FALSE,
      annotation_name_gp   = gpar(fontsize = 6),
      simple_anno_size     = unit(0.2, "cm"), 
      show_legend = FALSE,
      annotation_legend_param = list(`Comparison` = settings, Ancestry = settings)
    )
    
    # Heatmap
    ht_t[[t]] <- ComplexHeatmap::Heatmap(
      jaccard_mat,
      name = "Jaccard\ntop 100",
      
      col    = colorRamp2(c(0, 0.5, 1), c("white", "orange", "red")),
      na_col = "gray90",

      column_title = s,
      row_title    = if (t == "mrna") {"Expression"} else if (t == "meth") {"Methylation"},

      column_title_side = "top",
      row_title_side    = "right",
      
      cluster_rows    = FALSE,
      cluster_columns = FALSE,
      
      top_annotation  = anno_col_top,
      left_annotation = anno_row_left,
      
      show_row_names    = FALSE,
      show_column_names = FALSE,
      
      heatmap_legend_param = list(
        at = c(-1, 0 ,1),
        labels = c("-1", "0", "1"),
        labels_gp = gpar(fontsize = 6),
        title_gp = gpar(fontsize = 6),
        legend_height = unit(1, "cm"),
        grid_width = unit(0.2, "cm")
      ),
      
      column_names_gp = gpar(fontsize = 6),
      row_names_gp    = gpar(fontsize = 6),
      column_title_gp = gpar(fontsize = 6),
      row_title_gp    = gpar(fontsize = 6),

      # Dimensions
      width  = unit(2.0, "cm"),
      height = unit(2.0, "cm")
    )
  }

  ht_list[[s]] <- Reduce(`%v%`, ht_t)
}

# Save
for (ext in formats) {
  save_heatmapsDK(
    plot = ht_list,
    file = file.path(
      fig_dir, 
      paste0("r1.14.3.", ext)
    ),
    height = 9,
    width = 16,
    ncol = 3,
    bg = "transparent"
  )
}

saveRDS(
  object = ht_list,
  file = file.path(
    fig_dir, 
    "r1.14.3.rds"
  )
)

#### fig. 4 -------------------------------------------------------------------
ht_list <- list()
for (s in c("BRCA", "THCA", "UCEC")) {

  ht_t <- list()
  for (t in c("meth", "mrna")) {
    
    # Long format
    dt <- pred_feat[study == s & tech == t]
    dt[, phenotype := rename_phenotype(phenotype)]
    dt[, model_id := paste(study, tech, phenotype, a_2, paste0("Iter", iteration), sep = "_")]
    
    # Top 100 features per model
    model_names  <- unique(dt$model_id)
    top_50_list <- list()
    
    for (mod in model_names) {
      mod_data            <- dt[model_id == mod][order(-abs(l1_norm))]
      top_features        <- mod_data[l1_norm != 0, feature][1:50]
      top_50_list[[mod]] <- na.omit(top_features)
    }
    
    # Jaccard matrix
    n_models <- length(model_names)
    jaccard_mat <- matrix(NA, nrow = n_models, ncol = n_models, dimnames = list(model_names, model_names))
    
    for (i in 1:n_models) {
      for (j in 1:n_models) {
        if (i == j) {
          jaccard_mat[i, j] <- NA 
        } else {
          set_A <- top_50_list[[model_names[i]]]
          set_B <- top_50_list[[model_names[j]]]
          
          intersection <- length(intersect(set_A, set_B))
          union_set    <- length(union(set_A, set_B))
          
          jaccard_mat[i, j] <- if (union_set > 0) intersection / union_set else 0
        }
      }
    }
    
    # Meta
    meta <- data.frame(model_id = colnames(jaccard_mat))
    meta$phenotype <- sapply(strsplit(meta$model_id, "_"), function(x) x[3])
    meta$ancestry  <- sapply(strsplit(meta$model_id, "_"), function(x) x[4])
    
    # Top annotation 
    if (t == c("meth", "mrna")[1]) {
      anno_col_top <- HeatmapAnnotation(
        `Comparison`   = meta$phenotype,
        Ancestry              = meta$ancestry,
        col = list(Ancestry = ancestry_cols, `Comparison` = phenotype_cols),
        annotation_name_side = "left",
        show_annotation_name = TRUE,
        annotation_name_gp   = gpar(fontsize = 6),
        simple_anno_size     = unit(0.2, "cm"), 
        show_legend = TRUE,
        annotation_legend_param = list(`Comparison` = settings, Ancestry = settings)
      )
    } else {
      anno_col_top <- NULL
    }
    
    # Left annotation
    anno_row_left <- rowAnnotation(
      `Comparison` = meta$phenotype,
      Ancestry            = meta$ancestry,
      col = list(Ancestry = ancestry_cols, `Comparison` = phenotype_cols),
      annotation_name_side = "bottom",
      show_annotation_name = FALSE,
      annotation_name_gp   = gpar(fontsize = 6),
      simple_anno_size     = unit(0.2, "cm"), 
      show_legend = FALSE,
      annotation_legend_param = list(`Comparison` = settings, Ancestry = settings)
    )
    
    # Heatmap
    ht_t[[t]] <- ComplexHeatmap::Heatmap(
      jaccard_mat,
      name = "Jaccard\ntop 50",
      
      col    = colorRamp2(c(0, 0.5, 1), c("white", "orange", "red")),
      na_col = "gray90",

      column_title = s,
      row_title    = if (t == "mrna") {"Expression"} else if (t == "meth") {"Methylation"},

      column_title_side = "top",
      row_title_side    = "right",
      
      cluster_rows    = FALSE,
      cluster_columns = FALSE,
      
      top_annotation  = anno_col_top,
      left_annotation = anno_row_left,
      
      show_row_names    = FALSE,
      show_column_names = FALSE,
      
      heatmap_legend_param = list(
        at = c(-1, 0 ,1),
        labels = c("-1", "0", "1"),
        labels_gp = gpar(fontsize = 6),
        title_gp = gpar(fontsize = 6),
        legend_height = unit(1, "cm"),
        grid_width = unit(0.2, "cm")
      ),
      
      column_names_gp = gpar(fontsize = 6),
      row_names_gp    = gpar(fontsize = 6),
      column_title_gp = gpar(fontsize = 6),
      row_title_gp    = gpar(fontsize = 6),

      # Dimensions
      width  = unit(2.0, "cm"),
      height = unit(2.0, "cm")
    )
  }

  ht_list[[s]] <- Reduce(`%v%`, ht_t)
}

# Save
for (ext in formats) {
  save_heatmapsDK(
    plot = ht_list,
    file = file.path(
      fig_dir, 
      paste0("r1.14.4.", ext)
    ),
    height = 9,
    width = 16,
    ncol = 3,
    bg = "transparent"
  )
}

saveRDS(
  object = ht_list,
  file = file.path(
    fig_dir, 
    "r1.14.4.rds"
  )
)

#### fig. 5 -------------------------------------------------------------------
r1.14.5 <- ggplot(
  data = merge(
    pred_feat, 
    limma_res[
      coef_id == "interaction" & p_adj < target_alpha, 
      .(study, tech, phenotype, a_2, feature)
    ], 
    by = c("study", "tech", "phenotype", "a_2", "feature")
  ), 
  mapping = aes(
    x = l1_norm,
    y = after_stat(count / tapply(count, PANEL, sum)[PANEL]),
    fill = phenotype
  )
) +
geom_histogram(
  bins = 30
) +
scale_fill_manual(
  values = phenotype_cols
) +
scale_x_continuous(
  breaks = scales::pretty_breaks(n = 3)
) +
scale_y_continuous(
  limits = c(0, 1),
  breaks = scales::pretty_breaks(n = 3),
  labels = scales::label_percent()
) +
facet_grid(
  cols = vars(tech),
  rows = vars(a_2),
  labeller = labeller(
    tech = c(
      meth = "Methylation",
      mrna = "Expression"
    )
  )
) +
labs(
  x = "L1 normalized weights", 
  y = "Pct. ancestry-specific features",
  fill = "Cancer comparison"
) + 
theme_CrossAncestryGenPhen(
  legend_key = 1,
  show_border = TRUE,
  rotate = 45
) +
theme(
  panel.spacing.x = unit(0.15, "lines"),
  panel.spacing.y = unit(0.15, "lines")
)

# Save
for (ext in formats) {
  ggsaveDK(
    plot = r1.14.5,
    file = file.path(
      fig_dir, 
      paste0("r1.14.5.", ext)
    ),
    height = 9,
    width = 16,
    trimmed = FALSE,
    bg = "transparent"
  )
}

saveRDS(
  object = r1.14.5,
  file = file.path(
    fig_dir, 
    "r1.14.5.rds"
  )
)

#### fig. 6 -------------------------------------------------------------------
p_list <- list()
for (t in c("mrna", "meth")) {
  
  features <- limma_res[
      study == "BRCA" & 
      tech == t &
      phenotype == "Basal vs non-Basal" &
      coef_id == "interaction" &
      p_adj < target_alpha
    ][order(p_adj), unique(head(feature, 10)), by = .(a_2)]$V1

  
  dt_bg <- limma_res[
    study == "BRCA" & 
    tech == t &
    phenotype == "Basal vs non-Basal" &
    coef_id == "interaction" &
    feature %in% features
    , .(is_significant = any(p_adj < target_alpha))
    , by = .(a_2, feature)
  ][is_significant == TRUE]
  
  dt_bx <- pred_feat[
    study == "BRCA" & 
    tech == t &
    phenotype == "Basal vs non-Basal" &
    feature %in% features
  ]

  dt_bx[, feature := factor(feature, levels = features)]
  dt_bg[, feature := factor(feature, levels = features)]
  
  # Plot
  p_list[[t]] <- ggplot() +
    geom_rect(
      data = dt_bg,
      mapping = aes(
        xmin = as.numeric(feature) - 0.5, 
        xmax = as.numeric(feature) + 0.5, 
        ymin = -Inf, 
        ymax = Inf,
        fill = "Ancestry-specific (FDR < 0.1)"
      ),
      alpha = 0.8,
      inherit.aes = FALSE  
    ) +
    geom_boxplot(
      data = dt_bx,
      mapping = aes(
        x = feature,
        y = l1_norm
      ),
      color = "black",
      linewidth = 0.1,
      outlier.shape = NA
    ) +
    facet_grid(
      rows = vars(a_2)
    ) +
    scale_fill_manual(
      name = NULL,
      values = c("Ancestry-specific (FDR < 0.1)" = "#FFECEC")
    ) +
    labs(
      title = paste("BRCA", ifelse(t == "mrna", "Expression", "Methylation"), "Basal vs non-Basal"),
      x = if (t == "mrna") {"Genes"} else if (t == "meth") {"Methylation sites"},
      y = "L1 normalized weights"
    ) +
    theme_CrossAncestryGenPhen(
      legend_key = 1,
      show_border = TRUE,
      rotate = 45
    )
}

r1.14.6 <- wrap_plots(p_list, ncol = 2) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "a") &
  theme(
    legend.position = "bottom",
    plot.tag = element_text(size = 10, face = "bold")
  )

# Save
for (ext in formats) {
  ggsaveDK(
    plot = r1.14.6,
    file = file.path(
      fig_dir, 
      paste0("r1.14.6.", ext)
    ),
    height = 9,
    width = 16,
    trimmed = FALSE,
    bg = "transparent"
  )
}

saveRDS(
  object = r1.14.6,
  file = file.path(
    fig_dir, 
    "r1.14.6.rds"
  )
)

## Reviewer 2 =================================================================
### R2.13 ---------------------------------------------------------------------
#### fig. 1 -------------------------------------------------------------------
r2.13.1 <- ggplot(
  data = pred_loss,
  mapping = aes(
    x = frac_mean,
    fill = a_2
  )
) +
geom_histogram(
  binwidth = 1,
  color = "black",
  linewidth = 0.1
) +
scale_fill_manual(
  values = ancestry_cols
) +
facet_grid(
  cols = vars(tech),
  labeller = ggplot2::labeller(
    tech = c(
      meth = "Methylation",
      mrna = "Expression"
    )
  )
) +
labs(
  x = "Fold-change log loss (non-EUR/EUR)",
  y = "Count (cancer comparisons)",
  fill = "Ancestry"
) +
theme_CrossAncestryGenPhen(
  legend_key = 1
)

# Save
for (ext in formats) {
  ggsaveDK(
    plot = r2.13.1,
    file = file.path(
      fig_dir, 
      paste0("r2.13.1.", ext)
    ),
    height = 9,
    width = 16,
    trimmed = FALSE,
    bg = "transparent"
  )
}

saveRDS(
  object = r2.13.1,
  file = file.path(
    fig_dir, 
    "r2.13.1.rds"
  )
)

#### fig. 2 -------------------------------------------------------------------
dt <- pred_loss[, .(study, phenotype, tech, a_2, frac_mean)
][pred_auc[, .(study, phenotype, tech, a_2, delta_mean)],
  on = .(study, phenotype, tech, a_2)
]

dt_corr <- dt[,
  `:=`(
    ancestry_n = .N,
    ancestry_cor = cor_safe(log2(frac_mean), delta_mean, .N)
  ),
  by = .(tech, a_2)
][,
  `:=`(
    across_n = .N,
    across_cor = cor_safe(log2(frac_mean), delta_mean, .N)
  ),
  by = tech
][,
  rbindlist(list(
    unique(.SD[, .(
      tech,
      cor_type  = "Across",
      cor_value = across_cor,
      n         = across_n
    )]),
    unique(.SD[, .(
      tech,
      cor_type  = a_2,
      cor_value = ancestry_cor,
      n         = ancestry_n
    )])
  ))
]

dt_corr[, cor_type := factor(cor_type, levels = c("Across", setdiff(unique(cor_type), "Across")))]
dt_corr[, cor_group := fifelse( cor_type == "Across", "Across", "Ancestry")]
dt_corr[, cor_group := factor(cor_group, levels = c("Across", "Ancestry"))]

# Plot
r2.13.2 <- wrap_plots(
  ggplot(
    data = dt,
    mapping = aes(
      x = log2(frac_mean),
      y = delta_mean,
      color = a_2
    )
  ) +
  geom_polygon(
    data = {
      x <- log2(dt$frac_mean)
      y <- dt$delta_mean
      
      x_lims <- range(x, na.rm = TRUE)
      y_lims <- range(y, na.rm = TRUE)
      
      data.frame(
        x = c(x_lims[1], x_lims[1], x_lims[2]),
        y = c(y_lims[2], y_lims[1], y_lims[2])
      )
    },
    mapping = aes(
      x = x,
      y = y
    ),
    inherit.aes = FALSE,
    fill = "grey80",
    alpha = 0.2
  ) +
  geom_point(
    size = 0.5,
    show.legend = FALSE
  ) +
  geom_smooth(
    mapping = aes(
      x = log2(frac_mean),
      y = delta_mean
    ),
    linewidth = 0.7,
    formula = y ~ x,
    method = "lm",
    se = FALSE,
    color = "blue",
    inherit.aes = FALSE
  ) +
  facet_grid(
    rows = vars(tech),
    labeller = ggplot2::labeller(
      tech = c(
        meth = "Methylation",
        mrna = "Expression"
      )
    )
  ) +
  scale_color_manual(
    values = ancestry_cols
  ) +
  labs(
    color = "Ancestry",
    x = "Log2FC of log loss (non-EUR/ EUR)",
    y = "Delta ROC AUC (EUR - non-EUR)"
  ) +
  theme_CrossAncestryGenPhen(
    legend_key = 1,
    show_grid = FALSE,
    show_borders = TRUE
  ) +
  theme(
    panel.spacing.x = unit(0.15, "lines"),
    panel.spacing.y = unit(0.15, "lines"),
    legend.margin = margin(0, 0, 0, 0)
  ),
  ggplot(
    data = dt_corr,
    mapping = aes(
      x = cor_type,
      y = cor_value,
      fill = cor_type
    )
  ) +
  geom_col(
    na.rm = TRUE
  ) +
  scale_y_continuous(
    limits = c(0, 1)
  ) +
  facet_grid(
    cols = vars(tech),
    labeller = ggplot2::labeller(
      tech = c(
        meth = "Methylation", 
        mrna = "Expression"
      )
    )
  ) +
  scale_fill_manual(
    values = c(
      ancestry_cols,
      Across = "blue"
    )
  ) +
  labs(
    fill = "Ancestry",
    x = "Ancestry",
    y = "Correlation (Pearson)"
  ) +
  theme_CrossAncestryGenPhen(
    legend_key = 1,
    rotate = 45
  ) +
  theme(
    panel.spacing.x = unit(0.15, "lines"),
    panel.spacing.y = unit(0.15, "lines"),
    legend.margin = margin(0, 0, 0, 0)
  ),
  ncol = 2
) +
plot_annotation(tag_levels = "a") &
theme(plot.tag = element_text(face = "bold", size = 10))

# Save
for (ext in formats) {
  ggsaveDK(
    plot = r2.13.2,
    file = file.path(
      fig_dir, 
      paste0("r2.13.2.", ext)
    ),
    height = 7,
    width = 16,
    trimmed = FALSE,
    bg = "transparent"
  )
}

saveRDS(
  object = r2.13.2,
  file = file.path(
    fig_dir, 
    "r2.13.2.rds"
  )
)


## Rerun results ==============================================================
### res directories -----------------------------------------------------------
res_dirs <- list(
  BRCA = file.path("results_major_review", "tcga", "analysis", "TCGA_BRCA"),
  UCEC = file.path("results_major_review", "tcga", "analysis", "TCGA_UCEC"),
  THCA = file.path("results_major_review", "tcga", "analysis", "TCGA_THCA")
)
sum_dir <- file.path("results_major_review", "tcga", "analysis", "summary", paste0("subset_logistic_regression_prediction", "_nsubsets_", n_iter))
stopifnot(length(unique(dirname(c(unlist(res_dirs), dirname(sum_dir))))) == 1)
# Create dir
if (!dir.exists(sum_dir)) dir.create(sum_dir, recursive = TRUE)

cfg_dirs <- list(
  BRCA = file.path("configs", "tcga", "TCGA_BRCA"),
  UCEC = file.path("configs", "tcga", "TCGA_UCEC"),
  THCA = file.path("configs", "tcga", "TCGA_THCA")
)

### prediction loss fraction --------------------------------------------------
if (!file.exists(file = file.path(sum_dir, "pred_loss.rds"))) {

  message("Preparing 'pred_loss' from individual results.")
  pred_loss <- rbindlist(lapply(names(res_dirs), function(study) {

    fp    <- file.path(res_dirs[[study]], paste0("subset_logistic_regression_prediction", "_nsubsets_", n_iter))
    files <- list.files(fp, "dge_res\\.rds$", recursive = TRUE, full.names = TRUE)
    techs <- sub("_.*$", "", basename(dirname(files)))

    cfg   <- list.files(cfg_dirs[[study]])
    message(sprintf("%s found %d/%d files at: %s", study, length(files), length(cfg), fp))

    # List of subset stats + tech
    dts <- Map(function(f,t) {
      dt <- as.data.table(readRDS(f)$subsets_stats)
      dt[, tech := t]
    }, files, techs)

    # Compute log losses → fractional summaries → bind
    ll <- lapply(dts, function(dt)
      dt[, .(logloss = mn_log_loss_vec(
        truth = droplevels(true), estimate = prob, event_level = "second")),
        by = .(iteration, coef_id, g_1, g_2, a_1, a_2, tech)]
    )

    # Summaries
    fr <- lapply(ll, function(dt) {
      meta <- unique(dt[, .(g_1, g_2, a_1, a_2, tech)])
      w <- dcast(dt, iteration ~ coef_id, value.var = "logloss")
      w[, frac := relationship_Y / relationship_X]

      # Add p-values
      B <- nrow(w)                                    # nr. of EUR-subsets
      p_left  <- (1 + sum(w$frac <= 1)) / (B + 1)     # tests frac > 1
      p_right <- (1 + sum(w$frac >= 1)) / (B + 1)     # tests frac < 1
      p_two_sided <- min(1, 2 * min(p_left, p_right)) # symmetric test

      sm <- w[, .(
          frac_mean = mean(frac),
          frac_q025 = quantile(frac, 0.025),
          frac_q975 = quantile(frac, 0.975),
          p_value   = p_two_sided
      )]

      cbind(meta, sm)
    })

    # Add phenotype and study
    out <- rbindlist(fr)
    out[, phenotype := gsub("_", "-", paste(g_1, "vs", g_2))]
    out[, study := study] 
    out
  }), use.names = TRUE, fill = TRUE)

  # Save
  saveRDS(
    object = pred_loss,
    file = file.path(
      sum_dir,
      "pred_loss.rds"
    )
  )

} else {
  message("Loading 'pred_loss' from: ", sum_dir)
  pred_loss <- readRDS(file = file.path(sum_dir, "pred_loss.rds"))
}

### prediction probabilities --------------------------------------------------
if (!file.exists(file = file.path(sum_dir, "pred_prob.rds"))) {

  message("Preparing 'pred_prob' from individual results.")
  pred_prob <- rbindlist(lapply(names(res_dirs), function(study) {
      ## Files 
      fp    <- file.path(res_dirs[[study]], paste0("subset_logistic_regression_prediction", "_nsubsets_", n_iter))
      files <- list.files(fp, "dge_res\\.rds$", recursive = TRUE, full.names = TRUE)
      techs <- sub("_.*$", "", basename(dirname(files)))

      cfg   <- list.files(cfg_dirs[[study]])
      message(sprintf("%s found %d/%d files at: %s", study, length(files), length(cfg), fp))

      # List of subset stats + tech
      dts <- Map(function(f,t) {
        dt <- as.data.table(readRDS(f)$subsets_stats)
        dt[, tech := t]
      }, files, techs)

      # Output
      out <- rbindlist(dts)
      out[, phenotype := gsub("_", "-", paste(g_1, "vs", g_2))]
      out[, study := study] 
      out
  }), use.names = TRUE, fill = TRUE)

  # Save
  saveRDS(
    object = pred_prob,
    file = file.path(
      sum_dir,
      "pred_prob.rds"
    )
  )

} else {
  message("Loading 'pred_prob' from: ", sum_dir)
  pred_prob <- readRDS(file = file.path(sum_dir, "pred_prob.rds"))
}

### prediction features -------------------------------------------------------
if (!file.exists(file = file.path(sum_dir, "pred_feat.rds"))) {

  message("Preparing 'pred_feat' from individual results.")
  pred_feat <- rbindlist(lapply(names(res_dirs), function(study) {

    fp    <- file.path(res_dirs[[study]], paste0("subset_logistic_regression_prediction", "_nsubsets_", n_iter))
    files <- list.files(fp, "dge_res\\.rds$", recursive = TRUE, full.names = TRUE)
    techs <- sub("_.*$", "", basename(dirname(files)))

    cfg   <- list.files(cfg_dirs[[study]])
    message(sprintf("%s found %d/%d files at: %s", study, length(files), length(cfg), fp))

    # List of subset stats + tech
    dts <- Map(function(f,t) {
      dt <- as.data.table(readRDS(f)$feature_stats)
      dt[, tech := t]
      dt[, l1_norm := estimate / sum(abs(estimate)), by = .(iteration)]
      dt
    }, files, techs)

    # Add phenotype and study
    out <- rbindlist(dts)
    out[, phenotype := gsub("_", "-", paste(g_1, "vs", g_2))]
    out[, study := study] 
    out
  }), use.names = TRUE, fill = TRUE)

  # Save
  saveRDS(
    object = pred_feat,
    file = file.path(
      sum_dir,
      "pred_feat.rds"
    )
  )

} else {
  message("Loading 'pred_feat' from: ", sum_dir)
  pred_feat <- readRDS(file = file.path(sum_dir, "pred_feat.rds"))
}

### ancestry-specific effects -------------------------------------------------
if (!file.exists(file = file.path(sum_dir, "limma_res.rds"))) {

  message("Preparing 'limma_res' from individual results.")
  limma_res <- rbindlist(lapply(names(res_dirs), function(study) {
    fp <- file.path(res_dirs[[study]], paste0("subset_limma_interaction_effect", "_nsubsets_", n_iter))
    files <- list.files(fp, pattern = "dge_res\\.rds$", recursive = TRUE, full.names = TRUE)

    cfg <- list.files(cfg_dirs[[study]])
    message(sprintf("%s found %d/%d files at: %s", study, length(files), length(cfg), fp))

    # Load all files
    all_files <- lapply(files, readRDS)
    dt <- rbindlist(lapply(all_files, \(x) x$summary_stats), use.names = TRUE, fill = TRUE)

    # Set phenotype
    dt[, phenotype := fcase(
      coef_id == "baseline_1", paste0(g_1),
      coef_id == "baseline_2", paste0(g_2),
      coef_id == "relationship_1", paste(g_1, "vs", g_2),
      coef_id == "relationship_2", paste(g_1, "vs", g_2),
      coef_id == "interaction", paste(g_1, "vs", g_2)
    )]
    dt[, phenotype := gsub("_", "-", phenotype)]
    dt
  }), fill = TRUE)

  # Save
  saveRDS(
    object = limma_res,
    file = file.path(
      sum_dir,
      "limma_res.rds"
    )
  )

} else {
  message("Loading 'limma_res' from: ", sum_dir)
  limma_res <- readRDS(file = file.path(sum_dir, "limma_res.rds"))
}

### prediction roc auc --------------------------------------------------------
if (!file.exists(file = file.path(sum_dir, "pred_auc.rds"))) {

  message("Preparing 'pred_auc' from individual results.")
  pred_auc <- rbindlist(lapply(names(res_dirs), function(study) {

    fp    <- file.path(res_dirs[[study]], paste0("subset_logistic_regression_prediction", "_nsubsets_", n_iter))
    files <- list.files(fp, "dge_res\\.rds$", recursive = TRUE, full.names = TRUE)
    techs <- sub("_.*$", "", basename(dirname(files)))

    cfg   <- list.files(cfg_dirs[[study]])
    message(sprintf("%s found %d/%d files at: %s", study, length(files), length(cfg), fp))

    # List of subset stats + tech
    dts <- Map(function(f,t) {
      dt <- as.data.table(readRDS(f)$summary_stats)
      dt[, tech := t]
    }, files, techs)

    # Add phenotype and study
    out <- rbindlist(dts)
    out[, phenotype := gsub("_", "-", paste(g_1, "vs", g_2))]
    out[, study := study] 
    out
  }), use.names = TRUE, fill = TRUE)

  # Save
  saveRDS(
    object = pred_auc,
    file = file.path(
      sum_dir,
      "pred_auc.rds"
    )
  )

} else {
  message("Loading 'pred_auc' from: ", sum_dir)
  pred_auc <- readRDS(file = file.path(sum_dir, "pred_auc.rds"))
}


pred_loss_rerun <- pred_loss

## Reviewer 1 =================================================================
### R1.07 ---------------------------------------------------------------------
#### fig. 1 -------------------------------------------------------------------
pred_loss_compare <- merge(
  pred_loss_orig[tech == "meth"], 
  pred_loss_rerun[tech == "meth"], 
  by = c("study", "phenotype", "tech", "a_2"),
  suffixes = c("_orig", "_rerun"),
  all = TRUE
)

r1.07.1 <- ggplot(
  data = pred_loss_compare,
  mapping = aes(
    x = frac_mean_orig, 
    y = frac_mean_rerun
    )
  ) +
  geom_abline(
    intercept = 0, 
    slope = 1, 
    linetype = "dashed", 
    color = "grey30", 
    linewidth = 0.3
  ) +
  geom_point(
    mapping = aes(
      color = phenotype,
      shape = a_2
    )
  ) +
  scale_color_manual(
    values = phenotype_cols
  ) +
  facet_wrap(
    ~study,
    scales = "free"
  ) +
  labs(
    x = "Fold-change log loss (non-EUR/EUR)\n(across ancestry variance filter)",
    y = "Fold-change log loss (non-EUR/EUR)\n(wihtin ancestry variance filter)",
    shape = "Ancestry",
    color = "Cancer comparison"
  ) +
  theme_CrossAncestryGenPhen(
    legend_key = 1,
    show_borders = TRUE
  )

# Save
for (ext in formats){
  ggsaveDK(
    plot = r1.07.1,
    file = file.path(
      fig_dir, 
      paste0("r1.07.1.", ext)
    ),
    height = 6,
    width = 16,
    trimmed = FALSE,
    bg = "transparent"
  )
}

saveRDS(
  object = r1.07.1,
  file = file.path(
    fig_dir, 
    "r1.07.1.rds"
  )
)

