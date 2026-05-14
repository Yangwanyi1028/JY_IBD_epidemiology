# =============================================================================
# Module 4: Alpha Diversity
# Metrics : Shannon index, observed species richness, Pielou's evenness
# Stats   : Kruskal-Wallis + Dunn's post-hoc (BH-corrected) per metric × group
# Input   : 3_public_relative_abundance.csv
#           3_batch_effect_correction/output/metadata_with_batch.csv
# Output  : 4_alpha_diversity/output/
# Run     : Rscript 4_alpha_diversity/04_alpha_diversity.R
# =============================================================================

tryCatch(
  { root_dir <- dirname(dirname(rstudioapi::getSourceEditorContext()$path)) },
  error = function(e) { root_dir <<- getwd() }
)
if (!file.exists("2_metadata_common.csv")) root_dir <- dirname(getwd())
setwd(root_dir)

for (p in c("tidyverse", "rstatix")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p, repos = "https://cloud.r-project.org")
}
library(tidyverse)
library(rstatix)

# Nature publication palette (consistent across all modules)
COL_GROUP <- c("IBD" = "#E64B35", "Control" = "#4DBBD5")
COL_STAGE <- c("Stage 1" = "#2c7bb6", "Stage 2" = "#fdae61", "Stage 3" = "#d7191c")

out_dir <- "4_alpha_diversity/output"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# -----------------------------------------------------------------------------
# 1. Load metadata (requires module 3 to have been run)
# -----------------------------------------------------------------------------
meta_path <- "3_batch_effect_correction/output/metadata_with_batch.csv"
if (!file.exists(meta_path)) {
  stop("metadata_with_batch.csv not found. Run 3_batch_effect_correction/01_batch_derive_and_correct.R first.")
}
meta <- read_csv(meta_path, show_col_types = FALSE) %>%
  filter(!is.na(stage), IBDControl %in% c("IBD", "Control"))

# -----------------------------------------------------------------------------
# 2. Load raw relative abundance (species x sample) and compute alpha metrics
# Alpha diversity is computed on raw proportions, not CLR-transformed values.
# -----------------------------------------------------------------------------
abund <- read_csv("3_public_relative_abundance.csv",
  col_types = cols(species = col_character(), .default = col_double()),
  show_col_types = FALSE
)
# Transpose: sample x species matrix
samp_mat <- t(as.matrix(abund[, -1]))
colnames(samp_mat) <- abund$species

shannon_idx  <- function(x) { p <- x[x > 0]; -sum(p * log(p)) }
richness_idx <- function(x) sum(x > 0)
evenness_idx <- function(x) {
  s <- shannon_idx(x); r <- richness_idx(x)
  if (r <= 1) NA_real_ else s / log(r)
}

alpha_df <- tibble(
  sample_id = rownames(samp_mat),
  Shannon   = apply(samp_mat, 1, shannon_idx),
  Richness  = apply(samp_mat, 1, richness_idx),
  Evenness  = apply(samp_mat, 1, evenness_idx)
) %>%
  inner_join(meta %>% select(sample_id, IBDControl, stage, Region), by = "sample_id") %>%
  mutate(stage_label = paste0("Stage ", stage))

write_csv(alpha_df, file.path(out_dir, "alpha_diversity_per_sample.csv"))
message("Samples with alpha metrics: ", nrow(alpha_df))

# -----------------------------------------------------------------------------
# 3. Kruskal-Wallis + Dunn's test (across stages, stratified by IBD/Control)
# -----------------------------------------------------------------------------
run_stats <- function(df, metric, group_col = "IBDControl") {
  map_dfr(unique(df[[group_col]]), function(grp) {
    sub <- df %>% filter(.data[[group_col]] == grp)
    if (n_distinct(sub$stage_label) < 2) return(NULL)
    kw   <- kruskal_test(sub, as.formula(paste(metric, "~ stage_label")))
    dunn <- dunn_test(sub, as.formula(paste(metric, "~ stage_label")), p.adjust.method = "BH") %>%
      mutate(group_filter = grp, metric = metric)
    dunn
  })
}

stats_all <- map_dfr(c("Shannon", "Richness", "Evenness"), ~ run_stats(alpha_df, .x))
write_csv(stats_all, file.path(out_dir, "dunn_test_results.csv"))

# -----------------------------------------------------------------------------
# 4. Boxplots: each metric faceted by epidemiological stage, colored by group
# -----------------------------------------------------------------------------
plot_metric <- function(df, metric, ylab = metric) {
  ggplot(df, aes(x = stage_label, y = .data[[metric]], fill = IBDControl)) +
    geom_boxplot(outlier.size = 0.6, linewidth = 0.35, alpha = 0.9) +
    scale_fill_manual(values = COL_GROUP, name = NULL) +
    labs(x = "Epidemiological Stage", y = ylab) +
    theme_classic(base_size = 11) +
    theme(
      panel.background = element_rect(fill = "white"),
      plot.background  = element_rect(fill = "white", color = NA),
      legend.position  = "top",
      axis.text.x      = element_text(angle = 15, hjust = 1)
    )
}

ggsave(file.path(out_dir, "Shannon_by_stage.png"),
  plot_metric(alpha_df, "Shannon", "Shannon Index"),
  width = 5, height = 4, dpi = 150, bg = "white")

ggsave(file.path(out_dir, "Richness_by_stage.png"),
  plot_metric(alpha_df, "Richness", "Observed Species Richness"),
  width = 5, height = 4, dpi = 150, bg = "white")

ggsave(file.path(out_dir, "Evenness_by_stage.png"),
  plot_metric(alpha_df, "Evenness", "Pielou's Evenness"),
  width = 5, height = 4, dpi = 150, bg = "white")

# Combined 3-panel figure
alpha_long <- alpha_df %>%
  pivot_longer(c(Shannon, Richness, Evenness), names_to = "metric", values_to = "value") %>%
  mutate(metric = factor(metric, levels = c("Shannon", "Richness", "Evenness")))

p_combined <- ggplot(alpha_long, aes(x = stage_label, y = value, fill = IBDControl)) +
  geom_boxplot(outlier.size = 0.5, linewidth = 0.35, alpha = 0.9) +
  facet_wrap(~ metric, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = COL_GROUP, name = NULL) +
  labs(x = "Epidemiological Stage", y = NULL) +
  theme_classic(base_size = 10) +
  theme(
    panel.background = element_rect(fill = "white"),
    plot.background  = element_rect(fill = "white", color = NA),
    strip.background = element_blank(),
    strip.text       = element_text(face = "bold"),
    legend.position  = "top",
    axis.text.x      = element_text(angle = 15, hjust = 1)
  )

ggsave(file.path(out_dir, "alpha_diversity_combined.png"),
  p_combined, width = 10, height = 4, dpi = 150, bg = "white")

message("Module 4 done. Outputs in ", out_dir)
