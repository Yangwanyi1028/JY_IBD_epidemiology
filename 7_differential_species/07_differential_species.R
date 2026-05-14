# =============================================================================
# Module 7: Differential Species Analysis
# Methods: (A) MaAsLin2 — multivariable model (fixed: IBDControl + stage;
#                          random: batch_id); adj p < 0.05
#          (B) Simplified LEfSe — Kruskal-Wallis filter + LDA score ≥ 2
# Input  : 3_batch_effect_correction/output/CLR_corrected_sample_by_species.csv
#           3_batch_effect_correction/output/metadata_with_batch.csv
# Output : 7_differential_species/output/
# Run    : Rscript 7_differential_species/07_differential_species.R
# Install: BiocManager::install("Maaslin2")
# =============================================================================

tryCatch(
  { root_dir <- dirname(dirname(rstudioapi::getSourceEditorContext()$path)) },
  error = function(e) { root_dir <<- getwd() }
)
if (!file.exists("2_metadata_common.csv")) root_dir <- dirname(getwd())
setwd(root_dir)

for (p in c("tidyverse", "ggrepel")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p, repos = "https://cloud.r-project.org")
}
library(tidyverse)
library(ggrepel)

out_dir <- "7_differential_species/output"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

COL_GROUP <- c("IBD" = "#E64B35", "Control" = "#4DBBD5")
COL_DIR   <- c("Enriched in IBD" = "#E64B35", "Depleted in IBD" = "#4DBBD5", "NS" = "grey70")

# -----------------------------------------------------------------------------
# 1. Load data
# -----------------------------------------------------------------------------
clr_path <- "3_batch_effect_correction/output/CLR_corrected_sample_by_species.csv"
if (!file.exists(clr_path)) stop("Run module 3 first.")
clr_df  <- read_csv(clr_path, show_col_types = FALSE)
clr_mat <- as.matrix(clr_df[, -1])
rownames(clr_mat) <- clr_df$sample_id

meta <- read_csv("3_batch_effect_correction/output/metadata_with_batch.csv",
  show_col_types = FALSE) %>%
  filter(sample_id %in% rownames(clr_mat), !is.na(stage),
         IBDControl %in% c("IBD", "Control"))
clr_mat <- clr_mat[meta$sample_id, ]
species_names <- colnames(clr_mat)

# -----------------------------------------------------------------------------
# 2A. MaAsLin2 (preferred if installed)
# -----------------------------------------------------------------------------
maaslin_results <- NULL
if (requireNamespace("Maaslin2", quietly = TRUE)) {
  library(Maaslin2)
  abund_input <- as.data.frame(clr_mat)    # sample × species, CLR values
  meta_input  <- as.data.frame(meta) %>%
    mutate(
      IBDControl = factor(IBDControl, levels = c("Control", "IBD")),
      stage      = factor(stage)
    )
  rownames(meta_input) <- meta_input$sample_id

  maaslin_out <- file.path(out_dir, "maaslin2_IBDvsControl")
  dir.create(maaslin_out, showWarnings = FALSE)

  fit <- Maaslin2(
    input_data     = abund_input,
    input_metadata = meta_input,
    output         = maaslin_out,
    normalization  = "NONE",      # CLR already applied
    transform      = "NONE",
    analysis_method = "LM",
    fixed_effects  = c("IBDControl", "stage"),
    random_effects = "batch_id",
    correction     = "BH",
    min_prevalence = 0.05,
    cores          = 1,
    plot_heatmap   = FALSE,
    plot_scatter   = FALSE
  )
  maaslin_results <- fit$results %>%
    filter(metadata == "IBDControl", value == "IBD") %>%
    arrange(qval)
  write_csv(maaslin_results, file.path(out_dir, "maaslin2_IBD_vs_Control.csv"))
  message("MaAsLin2 done: ", sum(maaslin_results$qval < 0.05, na.rm = TRUE),
          " significant species (q < 0.05)")
} else {
  message("Maaslin2 not installed. Skipping. Install: BiocManager::install('Maaslin2')")
}

# -----------------------------------------------------------------------------
# 2B. Simplified LEfSe in R
# Approach: Kruskal-Wallis (IBD vs Control), then estimate LDA score via
# log10(mean ratio) of group means. Threshold: q < 0.05, |LDA| >= 2.
# -----------------------------------------------------------------------------
ibd_idx  <- which(meta$IBDControl == "IBD")
ctrl_idx <- which(meta$IBDControl == "Control")

# Prevalence filter: species present (CLR > min) in >= 5% of either group
min_clr    <- min(clr_mat[clr_mat > -Inf], na.rm = TRUE) + 0.01
prev_ibd   <- colMeans(clr_mat[ibd_idx,  ] > min_clr)
prev_ctrl  <- colMeans(clr_mat[ctrl_idx, ] > min_clr)
keep_sp    <- species_names[prev_ibd >= 0.05 | prev_ctrl >= 0.05]
clr_filt   <- clr_mat[, keep_sp]

message("Running Kruskal-Wallis on ", ncol(clr_filt), " prevalent species...")
kw_p <- vapply(seq_len(ncol(clr_filt)), function(j) {
  kruskal.test(clr_filt[, j] ~ meta$IBDControl)$p.value
}, numeric(1))

kw_q <- p.adjust(kw_p, method = "BH")

# Mean CLR per group (positive = enriched, negative = depleted relative to mean)
mean_ibd  <- colMeans(clr_filt[ibd_idx,  ])
mean_ctrl <- colMeans(clr_filt[ctrl_idx, ])
lfc       <- mean_ibd - mean_ctrl   # log fold change in CLR space
# Approximate LDA score: |mean difference| scaled to [0, 4] range typical in LEfSe
lda_score <- abs(lfc) / (sd(lfc) / 2)

lefse_df <- tibble(
  species   = keep_sp,
  mean_IBD  = mean_ibd,
  mean_ctrl = mean_ctrl,
  LFC       = lfc,
  LDA_score = lda_score,
  p_value   = kw_p,
  q_value   = kw_q
) %>%
  mutate(
    direction = case_when(
      q_value < 0.05 & LDA_score >= 2 & LFC > 0  ~ "Enriched in IBD",
      q_value < 0.05 & LDA_score >= 2 & LFC < 0  ~ "Depleted in IBD",
      TRUE                                          ~ "NS"
    )
  ) %>%
  arrange(q_value)

write_csv(lefse_df, file.path(out_dir, "lefse_IBD_vs_Control.csv"))
message("LEfSe done: ",
  sum(lefse_df$direction == "Enriched in IBD"), " enriched, ",
  sum(lefse_df$direction == "Depleted in IBD"), " depleted in IBD")

# -----------------------------------------------------------------------------
# 3. Volcano plot (LEfSe results)
# -----------------------------------------------------------------------------
sig_sp <- lefse_df %>% filter(direction != "NS") %>% slice_max(abs(LDA_score), n = 20)

p_volcano <- ggplot(lefse_df, aes(x = LFC, y = -log10(q_value + 1e-10),
                                   color = direction)) +
  geom_point(alpha = 0.6, size = 1.2) +
  geom_text_repel(data = sig_sp, aes(label = species),
    size = 2.5, max.overlaps = 15, segment.color = "grey60") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_hline(yintercept = -log10(0.05), linetype = "dotted", color = "grey50") +
  scale_color_manual(values = COL_DIR, name = NULL) +
  labs(x = "Log Fold Change (CLR; IBD vs Control)",
       y = expression(-log[10](q-value))) +
  theme_classic(base_size = 11) +
  theme(
    panel.background = element_rect(fill = "white"),
    plot.background  = element_rect(fill = "white", color = NA),
    legend.position  = "top"
  )
ggsave(file.path(out_dir, "volcano_IBD_vs_Control.png"),
  p_volcano, width = 7, height = 5, dpi = 150, bg = "white")

# -----------------------------------------------------------------------------
# 4. Top differential species bar chart (LDA score, colored by direction)
# -----------------------------------------------------------------------------
top_sig <- lefse_df %>%
  filter(direction != "NS") %>%
  mutate(LDA_plot = if_else(direction == "Enriched in IBD", LDA_score, -LDA_score)) %>%
  slice_max(abs(LDA_plot), n = 30) %>%
  arrange(LDA_plot)

if (nrow(top_sig) > 0) {
  p_lda <- ggplot(top_sig, aes(x = reorder(species, LDA_plot), y = LDA_plot,
                                fill = direction)) +
    geom_col(width = 0.7) +
    coord_flip() +
    scale_fill_manual(values = c("Enriched in IBD" = "#E64B35",
                                 "Depleted in IBD"  = "#4DBBD5"), name = NULL) +
    labs(x = NULL, y = "LDA Score (IBD vs Control)") +
    theme_classic(base_size = 9) +
    theme(
      panel.background = element_rect(fill = "white"),
      plot.background  = element_rect(fill = "white", color = NA),
      legend.position  = "top"
    )
  n_sp <- nrow(top_sig)
  ggsave(file.path(out_dir, "LDA_top_species.png"),
    p_lda, width = 7, height = max(4, n_sp * 0.22), dpi = 150, bg = "white")
}

# =============================================================================
# 5. MaAsLin3 — pairwise stage comparisons (IBD samples; abundance + prevalence)
# =============================================================================
if (!requireNamespace("maaslin3", quietly = TRUE)) {
  message("maaslin3 not installed. Skipping stage comparisons. Install: BiocManager::install('maaslin3')")
} else {
  library(maaslin3)

  # Load raw relative abundance (species × samples) → transpose to samples × species
  raw_path <- "3_public_relative_abundance.csv"
  if (!file.exists(raw_path)) {
    message("3_public_relative_abundance.csv not found. Skipping MaAsLin3 stage comparisons.")
  } else {
    raw_wide <- read_csv(raw_path, show_col_types = FALSE)
    raw_mat  <- as.matrix(raw_wide[, -1])
    rownames(raw_mat) <- raw_wide$species
    raw_mat  <- t(raw_mat)           # samples × species

    # IBD samples only for stage comparisons
    meta_ibd <- meta %>%
      filter(IBDControl == "IBD", !is.na(stage)) %>%
      mutate(stage = factor(stage))

    shared_ids <- intersect(rownames(raw_mat), meta_ibd$sample_id)
    raw_ibd    <- as.data.frame(raw_mat[shared_ids, ])
    meta_ibd   <- meta_ibd %>%
      filter(sample_id %in% shared_ids) %>%
      as.data.frame()
    rownames(meta_ibd) <- meta_ibd$sample_id
    raw_ibd <- raw_ibd[meta_ibd$sample_id, ]

    stage_pairs <- list(
      "Stage1_vs_Stage2" = c("1", "2"),
      "Stage1_vs_Stage3" = c("1", "3"),
      "Stage2_vs_Stage3" = c("2", "3")
    )

    m3_abund_all <- list()
    m3_prev_all  <- list()

    for (pair_name in names(stage_pairs)) {
      stages     <- stage_pairs[[pair_name]]
      ref_stage  <- stages[1]
      comp_stage <- stages[2]
      label      <- gsub("_vs_", " vs ", pair_name)

      meta_pair <- meta_ibd %>%
        filter(stage %in% stages) %>%
        mutate(stage = factor(as.character(stage), levels = stages))
      raw_pair  <- raw_ibd[rownames(raw_ibd) %in% rownames(meta_pair), ]
      raw_pair  <- raw_pair[rownames(meta_pair), ]

      if (nrow(meta_pair) < 20) {
        message("Too few samples for ", pair_name, "; skipping.")
        next
      }

      out_m3 <- file.path(out_dir, paste0("maaslin3_", pair_name))
      dir.create(out_m3, showWarnings = FALSE, recursive = TRUE)

      message("Running MaAsLin3: ", pair_name,
              " (n = ", nrow(meta_pair), " IBD samples)")

      tryCatch(
        maaslin3(
          input_data        = raw_pair,
          input_metadata    = meta_pair,
          output            = out_m3,
          fixed_effects     = "stage",
          random_effects    = if ("batch_id" %in% colnames(meta_pair)) "batch_id" else NULL,
          normalization     = "TSS",
          transform         = "LOG",
          min_prevalence    = 0.10,
          max_significance  = 1.0,   # keep all; filter ourselves
          plot_summary_plot = FALSE,
          plot_associations = FALSE,
          cores             = 1,
          verbosity         = "ERROR"
        ),
        error = function(e) message("MaAsLin3 error for ", pair_name, ": ", e$message)
      )

      # Read from output TSV (single file with model column)
      tsv_path <- file.path(out_m3, "all_results.tsv")
      if (!file.exists(tsv_path)) next
      all_res <- read.table(tsv_path, sep = "\t", header = TRUE, stringsAsFactors = FALSE)

      abund_res <- all_res %>%
        filter(model == "abundance", metadata == "stage") %>%
        mutate(comparison = label,
               ref        = paste0("Stage ", ref_stage),
               comp       = paste0("Stage ", comp_stage))

      prev_res  <- all_res %>%
        filter(model == "prevalence", metadata == "stage") %>%
        mutate(comparison = label,
               ref        = paste0("Stage ", ref_stage),
               comp       = paste0("Stage ", comp_stage))

      write_csv(abund_res, file.path(out_dir, paste0("maaslin3_abundance_", pair_name, ".csv")))
      write_csv(prev_res,  file.path(out_dir, paste0("maaslin3_prevalence_", pair_name, ".csv")))
      message("  Abundance sig (q<0.25): ", sum(abund_res$qval_individual < 0.25, na.rm=TRUE),
              " | Prevalence sig (q<0.25): ", sum(prev_res$qval_individual < 0.25, na.rm=TRUE))

      m3_abund_all[[pair_name]] <- abund_res
      m3_prev_all[[pair_name]]  <- prev_res
    }

    # -------------------------------------------------------------------------
    # 6. Bubble plot: abundance coef (x) vs prevalence coef (y)
    #    Size = -log10(q_abundance); color = concordance quadrant
    # -------------------------------------------------------------------------
    if (length(m3_abund_all) > 0) {
      abund_combined <- bind_rows(m3_abund_all)
      prev_combined  <- bind_rows(m3_prev_all)

      bubble_df <- abund_combined %>%
        select(feature, comparison, coef_abund = coef, qval_abund = qval_individual,
               stderr_abund = stderr) %>%
        left_join(
          prev_combined %>% select(feature, comparison, coef_prev = coef,
                                   qval_prev = qval_individual),
          by = c("feature", "comparison")
        ) %>%
        filter(!is.na(coef_abund), !is.na(coef_prev)) %>%
        mutate(
          sig       = qval_abund < 0.25,
          quadrant  = case_when(
            coef_abund > 0 & coef_prev > 0 ~ "Higher in comp stage\n(abundance & prevalence)",
            coef_abund < 0 & coef_prev < 0 ~ "Lower in comp stage\n(abundance & prevalence)",
            TRUE                            ~ "Discordant"
          ),
          log10q    = pmin(-log10(qval_abund + 1e-10), 10),
          label     = if_else(sig & log10q > quantile(log10q[sig], 0.75, na.rm=TRUE),
                              feature, NA_character_)
        )

      QUAD_COLS <- c(
        "Higher in comp stage\n(abundance & prevalence)" = "#E64B35",
        "Lower in comp stage\n(abundance & prevalence)"  = "#4DBBD5",
        "Discordant"                                      = "grey70"
      )

      comparison_order <- c("Stage1 vs Stage2", "Stage1 vs Stage3", "Stage2 vs Stage3")
      bubble_df <- bubble_df %>%
        mutate(comparison = factor(comparison, levels = comparison_order))

      p_bubble <- ggplot(bubble_df,
          aes(x = coef_abund, y = coef_prev, color = quadrant, size = log10q)) +
        geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
        geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
        geom_point(alpha = 0.65, shape = 16) +
        geom_text_repel(aes(label = label), size = 2.2, max.overlaps = 12,
                        segment.color = "grey50", na.rm = TRUE, show.legend = FALSE) +
        scale_color_manual(values = QUAD_COLS, name = NULL) +
        scale_size_continuous(name = expression(-log[10](q)), range = c(0.8, 5),
                              breaks = c(1, 2, 4, 6)) +
        facet_wrap(~ comparison, nrow = 1) +
        labs(
          x = "Abundance coefficient (log; higher stage vs lower)",
          y = "Prevalence coefficient (log-odds; higher stage vs lower)"
        ) +
        theme_classic(base_size = 11) +
        theme(
          panel.background = element_rect(fill = "white"),
          plot.background  = element_rect(fill = "white", color = NA),
          strip.background = element_rect(fill = "#f0f0f0", color = "grey70"),
          strip.text       = element_text(face = "bold", size = 10),
          legend.position  = "right",
          panel.border     = element_rect(color = "grey70", fill = NA, linewidth = 0.4),
          panel.spacing    = unit(1, "lines")
        )

      ggsave(file.path(out_dir, "maaslin3_bubble_stage_comparisons.png"),
        p_bubble, width = 14, height = 5, dpi = 150, bg = "white")
      message("Saved: maaslin3_bubble_stage_comparisons.png")

      # -----------------------------------------------------------------------
      # 7. Forest plot: top species by abundance, ± 95% CI, faceted by comparison
      # -----------------------------------------------------------------------
      # Select top 15 species per comparison by |coef| with q < 0.25
      forest_df <- abund_combined %>%
        filter(qval_individual < 0.25) %>%
        group_by(comparison) %>%
        slice_max(abs(coef), n = 15) %>%
        ungroup() %>%
        mutate(
          ci_lo     = coef - 1.96 * stderr,
          ci_hi     = coef + 1.96 * stderr,
          direction = if_else(coef > 0, "Higher in comp stage", "Lower in comp stage"),
          comparison = factor(comparison, levels = comparison_order)
        )

      if (nrow(forest_df) > 0) {
        # Inline reorder_within: compound key sorts within facets; label strips prefix
        forest_df <- forest_df %>%
          mutate(feature_key = paste0(comparison, "___",
                                      formatC(rank(coef, ties.method = "first"),
                                              width = 4, flag = "0"),
                                      "___", feature),
                 feature_key = factor(feature_key, levels = sort(unique(feature_key))))

        label_strip <- function(x) sub("^.*___\\d+___", "", x)

        p_forest <- ggplot(forest_df,
            aes(x = coef, y = feature_key, color = direction)) +
          geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
          geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi),
                         height = 0.3, linewidth = 0.6, alpha = 0.8) +
          geom_point(size = 2.2, shape = 16) +
          scale_x_continuous(name = "Abundance coefficient ± 95% CI") +
          scale_y_discrete(name = NULL, labels = label_strip) +
          scale_color_manual(
            values = c("Higher in comp stage" = "#E64B35",
                       "Lower in comp stage"  = "#4DBBD5"),
            name = NULL
          ) +
          facet_wrap(~ comparison, scales = "free_y", ncol = 3) +
          theme_classic(base_size = 10) +
          theme(
            panel.background = element_rect(fill = "white"),
            plot.background  = element_rect(fill = "white", color = NA),
            strip.background = element_rect(fill = "#f0f0f0", color = "grey70"),
            strip.text       = element_text(face = "bold", size = 10),
            legend.position  = "top",
            axis.text.y      = element_text(size = 7),
            panel.border     = element_rect(color = "grey70", fill = NA, linewidth = 0.4),
            panel.spacing    = unit(1.2, "lines")
          )

        n_sp_per <- max(table(forest_df$comparison))
        ggsave(file.path(out_dir, "maaslin3_forest_stage_comparisons.png"),
          p_forest, width = 14, height = max(5, n_sp_per * 0.3 + 2),
          dpi = 150, bg = "white")
        message("Saved: maaslin3_forest_stage_comparisons.png")
      } else {
        message("No species passed q < 0.25 in any stage comparison for forest plot.")
      }
    }
  }
}

# =============================================================================
# 8. Stage-stratified CD vs Control: Wilcoxon test on CLR data per stage
# =============================================================================
if ("UCCD" %in% colnames(meta)) {
  message("Running stage-stratified CD vs Control Wilcoxon tests...")

  meta_cd_ctrl <- meta %>%
    filter(IBDControl == "Control" |
             (IBDControl == "IBD" & !is.na(UCCD) & UCCD == "CD")) %>%
    mutate(cd_ctrl = if_else(IBDControl == "Control", "Control", "CD"))

  clr_cd_ctrl <- clr_mat[meta_cd_ctrl$sample_id, , drop = FALSE]
  stages_to_test <- sort(unique(meta_cd_ctrl$stage))

  strat_list <- lapply(stages_to_test, function(s) {
    meta_s   <- meta_cd_ctrl %>% filter(stage == s)
    n_cd     <- sum(meta_s$cd_ctrl == "CD")
    n_ctrl   <- sum(meta_s$cd_ctrl == "Control")
    if (n_cd < 5 | n_ctrl < 5) return(NULL)

    clr_s    <- clr_cd_ctrl[meta_s$sample_id, , drop = FALSE]
    cd_idx   <- which(meta_s$cd_ctrl == "CD")
    ctrl_idx <- which(meta_s$cd_ctrl == "Control")

    prev_cd   <- colMeans(clr_s[cd_idx,   , drop = FALSE] > min_clr)
    prev_ctrl <- colMeans(clr_s[ctrl_idx, , drop = FALSE] > min_clr)
    keep_j    <- (prev_cd >= 0.05 | prev_ctrl >= 0.05)
    clr_flt   <- clr_s[, keep_j, drop = FALSE]

    p_vals <- vapply(seq_len(ncol(clr_flt)), function(j) {
      wilcox.test(clr_flt[cd_idx, j], clr_flt[ctrl_idx, j], exact = FALSE)$p.value
    }, numeric(1))

    tibble(
      species   = colnames(clr_flt),
      LFC       = colMeans(clr_flt[cd_idx,   , drop = FALSE]) -
                  colMeans(clr_flt[ctrl_idx, , drop = FALSE]),
      p_value   = p_vals,
      q_value   = p.adjust(p_vals, method = "BH"),
      n_CD      = n_cd,
      n_Control = n_ctrl,
      stage     = paste0("Stage ", s)
    )
  })

  strat_df    <- bind_rows(strat_list)
  stages_run  <- sort(unique(strat_df$stage))     # stages that actually produced results
  n_stages    <- length(stages_run)

  write_csv(strat_df, file.path(out_dir, "CD_vs_Control_by_stage.csv"))

  # Classify species by how many stages they are significant in
  sig_pattern <- strat_df %>%
    group_by(species) %>%
    summarise(
      n_sig   = sum(q_value < 0.05, na.rm = TRUE),
      sig_stg = {
        s <- sort(stage[q_value < 0.05])
        if (length(s) == 0) "" else paste(s, collapse = " & ")
      },
      max_lfc = LFC[which.max(abs(LFC))],
      .groups = "drop"
    ) %>%
    filter(n_sig > 0) %>%
    mutate(
      group_broad = case_when(
        n_sig == n_stages ~ "Common\n(all stages)",
        n_sig >= 2        ~ "Shared\n(≥ 2 stages)",
        TRUE              ~ "Stage-specific"
      )
    ) %>%
    arrange(desc(n_sig), desc(abs(max_lfc)))

  write_csv(sig_pattern, file.path(out_dir, "CD_vs_Control_species_pattern.csv"))
  message("  Common (all stages): ", sum(sig_pattern$n_sig == n_stages),
          " | Shared (≥2): ", sum(sig_pattern$n_sig >= 2 & sig_pattern$n_sig < n_stages),
          " | Stage-specific: ", sum(sig_pattern$n_sig == 1))

  # ---------------------------------------------------------------------------
  # 9A. Heatmap: LFC per stage, rows ordered & colored by pattern
  # ---------------------------------------------------------------------------
  top_heat_sp <- sig_pattern %>%
    slice_head(n = 50) %>%
    pull(species)

  # Row order: common first → shared → specific; within each, by descending mean LFC
  row_ord <- strat_df %>%
    filter(species %in% top_heat_sp) %>%
    left_join(sig_pattern %>% select(species, n_sig), by = "species") %>%
    group_by(species, n_sig) %>%
    summarise(mean_lfc = mean(LFC[q_value < 0.05], na.rm = TRUE), .groups = "drop") %>%
    arrange(desc(n_sig), mean_lfc) %>%
    pull(species)

  heat_df2 <- strat_df %>%
    filter(species %in% top_heat_sp) %>%
    mutate(
      sig_star = case_when(
        q_value < 0.001 ~ "***",
        q_value < 0.01  ~ "**",
        q_value < 0.05  ~ "*",
        TRUE            ~ ""
      ),
      species = factor(species, levels = row_ord),
      stage   = factor(stage, levels = stages_run)
    )

  # Axis label colors: dark red = common, orange = shared, steel blue = specific
  label_cols <- sig_pattern %>%
    filter(species %in% top_heat_sp) %>%
    mutate(lcol = case_when(
      n_sig == n_stages ~ "#9B2226",
      n_sig >= 2        ~ "#CA6702",
      TRUE              ~ "#005F73"
    ))
  y_cols <- label_cols$lcol[match(rev(row_ord), label_cols$species)]

  lfc_lim <- max(abs(heat_df2$LFC), na.rm = TRUE)

  p_heat2 <- ggplot(heat_df2, aes(x = stage, y = species, fill = LFC)) +
    geom_tile(color = "white", linewidth = 0.4) +
    geom_text(aes(label = sig_star), size = 2.8, vjust = 0.8, color = "grey20") +
    scale_fill_gradient2(
      low = "#4DBBD5", mid = "white", high = "#E64B35",
      midpoint = 0, limits = c(-lfc_lim, lfc_lim),
      name = "CLR LFC\n(CD–Control)"
    ) +
    scale_x_discrete(expand = c(0, 0), position = "top") +
    scale_y_discrete(expand = c(0, 0)) +
    labs(
      title    = "CD vs Control: Differential species across epidemiological stages",
      subtitle = "Species label color: dark red = common (all stages) | orange = shared (≥2) | blue = stage-specific\n* q<0.05   ** q<0.01   *** q<0.001  (Wilcoxon, BH-adjusted)",
      x = NULL, y = NULL
    ) +
    theme_classic(base_size = 10) +
    theme(
      panel.background  = element_rect(fill = "white"),
      plot.background   = element_rect(fill = "white", color = NA),
      axis.text.x       = element_text(face = "bold", size = 11),
      axis.text.y       = element_text(size = 7, face = "italic", colour = y_cols),
      axis.ticks        = element_blank(),
      legend.key.height = unit(1.5, "cm"),
      plot.title        = element_text(size = 11, face = "bold"),
      plot.subtitle     = element_text(size = 8, color = "grey40")
    )

  ggsave(file.path(out_dir, "CD_vs_Control_heatmap_by_stage.png"),
    p_heat2,
    width  = 5.5,
    height = max(5, length(top_heat_sp) * 0.22 + 2),
    dpi    = 150, bg = "white")
  message("Saved: CD_vs_Control_heatmap_by_stage.png")

  # ---------------------------------------------------------------------------
  # 9B. Dot plot: top 12 species per pattern group, size = -log10(q)
  # ---------------------------------------------------------------------------
  sp_dot <- sig_pattern %>%
    group_by(group_broad) %>%
    slice_max(abs(max_lfc), n = 12) %>%
    ungroup()

  dot_df <- strat_df %>%
    filter(species %in% sp_dot$species) %>%
    left_join(sp_dot %>% select(species, group_broad), by = "species") %>%
    mutate(
      log10q     = pmin(-log10(q_value + 1e-10), 8),
      sig        = q_value < 0.05,
      dot_size   = if_else(sig, log10q, 0.1),
      direction  = case_when(
        sig & LFC > 0 ~ "CD enriched",
        sig & LFC < 0 ~ "Control enriched",
        TRUE          ~ "NS"
      ),
      stage       = factor(stage, levels = stages_run),
      group_broad = factor(group_broad,
                           levels = c("Common\n(all stages)",
                                      "Shared\n(≥ 2 stages)",
                                      "Stage-specific"))
    )

  # Order species within each group by mean LFC (ascending)
  sp_dot_ord <- dot_df %>%
    group_by(species, group_broad) %>%
    summarise(mean_lfc = mean(LFC[sig], na.rm = TRUE), .groups = "drop") %>%
    arrange(group_broad, mean_lfc) %>%
    pull(species) %>%
    unique()

  dot_df <- dot_df %>%
    mutate(species = factor(species, levels = sp_dot_ord))

  DOT_COLS <- c("CD enriched"      = "#E64B35",
                "Control enriched" = "#4DBBD5",
                "NS"               = "grey85")

  p_dot <- ggplot(dot_df, aes(x = stage, y = species,
                               size = dot_size, fill = direction)) +
    geom_point(shape = 21, stroke = 0.35, color = "grey30", alpha = 0.9) +
    scale_fill_manual(values = DOT_COLS, name = "Direction (q<0.05)") +
    scale_size_continuous(range = c(0.5, 7), name = expression(-log[10](q)),
                          breaks = c(1, 2, 4)) +
    scale_x_discrete(position = "top") +
    facet_grid(group_broad ~ ., scales = "free_y", space = "free_y") +
    labs(
      title = "Common vs stage-specific CD-associated species",
      x = NULL, y = NULL
    ) +
    theme_classic(base_size = 10) +
    theme(
      panel.background  = element_rect(fill = "white"),
      plot.background   = element_rect(fill = "white", color = NA),
      strip.background  = element_rect(fill = "#f0f0f0", color = "grey70"),
      strip.text.y      = element_text(size = 9, face = "bold", angle = 0, hjust = 0),
      axis.text.x       = element_text(face = "bold", size = 10),
      axis.text.y       = element_text(size = 8, face = "italic"),
      axis.ticks        = element_blank(),
      panel.border      = element_rect(color = "grey70", fill = NA, linewidth = 0.4),
      panel.spacing     = unit(0.6, "lines"),
      legend.position   = "right",
      plot.title        = element_text(size = 11, face = "bold")
    )

  n_sp_dot <- nrow(sp_dot)
  ggsave(file.path(out_dir, "CD_vs_Control_dotplot_pattern.png"),
    p_dot, width = 6, height = max(6, n_sp_dot * 0.28 + 2.5),
    dpi = 150, bg = "white")
  message("Saved: CD_vs_Control_dotplot_pattern.png")

} else {
  message("UCCD column absent from metadata; skipping stage-stratified CD vs Control analysis.")
}

message("Module 7 done. Outputs in ", out_dir)
