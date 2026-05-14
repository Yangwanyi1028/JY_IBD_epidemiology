# =============================================================================
# Module 9: Dysbiosis Score + GBD Correlation
# Approach: Use IBD-marker species from module 7 to build a sample-level
#   dysbiosis score (weighted CLR sum: enriched species +, depleted species -).
#   Aggregate per country, then correlate with GBD prevalence / incidence.
# Input  : 3_batch_effect_correction/output/CLR_corrected_sample_by_species.csv
#           3_batch_effect_correction/output/metadata_with_batch.csv
#           7_differential_species/output/lefse_IBD_vs_Control.csv
#           1_iso_country_Region_stage_prevalence_incidence.csv
# Output : 9_dysbiosis_score/output/
# Run    : Rscript 9_dysbiosis_score/09_dysbiosis_score.R
#   Requires module 7 to have been run first.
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

out_dir <- "9_dysbiosis_score/output"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

COL_STAGE  <- c("1" = "#2c7bb6", "2" = "#fdae61", "3" = "#d7191c")
COL_GROUP  <- c("IBD" = "#E64B35", "Control" = "#4DBBD5")
STAGE_LABEL <- c("1" = "Stage 1\n(CHN)", "2" = "Stage 2\n(ESP)",
                  "3" = "Stage 3\n(DNK/GBR/NLD/USA/AUS)")

# -----------------------------------------------------------------------------
# 1. Load differential species (marker species from module 7)
# -----------------------------------------------------------------------------
lefse_path <- "7_differential_species/output/lefse_IBD_vs_Control.csv"
if (!file.exists(lefse_path)) {
  stop("lefse_IBD_vs_Control.csv not found. Run module 7 first.")
}
lefse <- read_csv(lefse_path, show_col_types = FALSE) %>%
  filter(direction %in% c("Enriched in IBD", "Depleted in IBD"))

if (nrow(lefse) == 0) stop("No significant marker species found in module 7 output.")
message("Marker species: ", nrow(lefse), " (",
  sum(lefse$direction == "Enriched in IBD"), " enriched, ",
  sum(lefse$direction == "Depleted in IBD"), " depleted)")

# Weights: LDA score, sign = +1 for enriched, -1 for depleted
lefse <- lefse %>%
  mutate(weight = if_else(direction == "Enriched in IBD", LDA_score, -LDA_score))

# -----------------------------------------------------------------------------
# 2. Load CLR matrix and align
# -----------------------------------------------------------------------------
clr_path <- "3_batch_effect_correction/output/CLR_corrected_sample_by_species.csv"
if (!file.exists(clr_path)) stop("Run module 3 first.")
clr_df  <- read_csv(clr_path, show_col_types = FALSE)
clr_mat <- as.matrix(clr_df[, -1])
rownames(clr_mat) <- clr_df$sample_id

meta <- read_csv("3_batch_effect_correction/output/metadata_with_batch.csv",
  show_col_types = FALSE) %>%
  filter(sample_id %in% rownames(clr_mat), !is.na(stage))
clr_mat <- clr_mat[meta$sample_id, ]

# Keep only marker species present in the CLR matrix
marker_sp <- intersect(lefse$species, colnames(clr_mat))
if (length(marker_sp) == 0) stop("No marker species found in CLR matrix column names.")
lefse_filt <- lefse %>% filter(species %in% marker_sp)
clr_marker <- clr_mat[, marker_sp, drop = FALSE]

# -----------------------------------------------------------------------------
# 3. Compute sample-level dysbiosis score (weighted CLR sum, z-scored)
# -----------------------------------------------------------------------------
weights <- lefse_filt$weight[match(marker_sp, lefse_filt$species)]
raw_score <- as.vector(clr_marker %*% weights)

# Z-score normalization across all samples
dysbiosis_score <- (raw_score - mean(raw_score, na.rm = TRUE)) /
                   sd(raw_score, na.rm = TRUE)

score_df <- tibble(
  sample_id      = meta$sample_id,
  dysbiosis_score = dysbiosis_score
) %>%
  left_join(meta %>% select(sample_id, IBDControl, stage, Region), by = "sample_id")

write_csv(score_df, file.path(out_dir, "dysbiosis_score_per_sample.csv"))

# -----------------------------------------------------------------------------
# 4. Boxplot: score distribution by stage × IBD/Control
# -----------------------------------------------------------------------------
p_box <- ggplot(score_df, aes(x = factor(stage), y = dysbiosis_score, fill = IBDControl)) +
  geom_boxplot(outlier.size = 0.5, linewidth = 0.35, alpha = 0.9) +
  scale_fill_manual(values = COL_GROUP, name = NULL) +
  scale_x_discrete(labels = STAGE_LABEL) +
  labs(x = "Epidemiological Stage", y = "Dysbiosis Score (z-scored)") +
  theme_classic(base_size = 11) +
  theme(
    panel.background = element_rect(fill = "white"),
    plot.background  = element_rect(fill = "white", color = NA),
    legend.position  = "top"
  )
ggsave(file.path(out_dir, "dysbiosis_score_boxplot.png"),
  p_box, width = 6, height = 4.5, dpi = 150, bg = "white")

# -----------------------------------------------------------------------------
# 5. Country-level mean score (IBD samples only)
# -----------------------------------------------------------------------------
country_score <- score_df %>%
  filter(IBDControl == "IBD") %>%
  group_by(Region, stage) %>%
  summarise(
    mean_score = mean(dysbiosis_score, na.rm = TRUE),
    sd_score   = sd(dysbiosis_score, na.rm = TRUE),
    n          = n(),
    .groups    = "drop"
  )

# -----------------------------------------------------------------------------
# 6. Load GBD prevalence & incidence data and merge
# -----------------------------------------------------------------------------
gbd <- read_csv("1_iso_country_Region_stage_prevalence_incidence.csv",
  show_col_types = FALSE) %>%
  filter(!is.na(country), country != "") %>%
  select(country, Country, prevalence, incidence, stage)

country_gbd <- country_score %>%
  left_join(gbd, by = c("Region" = "country", "stage")) %>%
  filter(!is.na(prevalence))

write_csv(country_gbd, file.path(out_dir, "country_dysbiosis_vs_GBD.csv"))
message("Countries for correlation: ", nrow(country_gbd))

# -----------------------------------------------------------------------------
# 7. Correlation: dysbiosis score vs. GBD prevalence and incidence
# -----------------------------------------------------------------------------
if (nrow(country_gbd) >= 4) {
  cor_prev <- cor.test(country_gbd$mean_score, country_gbd$prevalence, method = "spearman")
  cor_inc  <- cor.test(country_gbd$mean_score, country_gbd$incidence,  method = "spearman")

  cor_results <- tibble(
    outcome  = c("Prevalence", "Incidence"),
    rho      = c(cor_prev$estimate, cor_inc$estimate),
    p_value  = c(cor_prev$p.value,  cor_inc$p.value)
  )
  write_csv(cor_results, file.path(out_dir, "spearman_correlation_GBD.csv"))
  message("Spearman rho (score vs prevalence): ", round(cor_prev$estimate, 3),
          "  p=", round(cor_prev$p.value, 4))
  message("Spearman rho (score vs incidence):  ", round(cor_inc$estimate, 3),
          "  p=", round(cor_inc$p.value, 4))

  # Scatter: score vs. prevalence
  p_prev <- ggplot(country_gbd,
      aes(x = mean_score, y = prevalence, color = factor(stage), label = Country)) +
    geom_smooth(method = "lm", se = TRUE, color = "grey40", linewidth = 0.8, alpha = 0.15) +
    geom_point(size = 4) +
    geom_text_repel(size = 3.2, max.overlaps = 20) +
    scale_color_manual(values = COL_STAGE, name = "Stage") +
    annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.5,
      label = sprintf("Spearman ρ = %.2f\np = %.3f", cor_prev$estimate, cor_prev$p.value),
      size = 3.5, color = "grey30") +
    labs(x = "Mean Dysbiosis Score (IBD samples)",
         y = "IBD Prevalence per 100 000 (GBD 2017)") +
    theme_classic(base_size = 11) +
    theme(
      panel.background = element_rect(fill = "white"),
      plot.background  = element_rect(fill = "white", color = NA)
    )
  ggsave(file.path(out_dir, "score_vs_prevalence.png"),
    p_prev, width = 6.5, height = 5, dpi = 150, bg = "white")

  # Scatter: score vs. incidence
  p_inc <- ggplot(country_gbd,
      aes(x = mean_score, y = incidence, color = factor(stage), label = Country)) +
    geom_smooth(method = "lm", se = TRUE, color = "grey40", linewidth = 0.8, alpha = 0.15) +
    geom_point(size = 4) +
    geom_text_repel(size = 3.2, max.overlaps = 20) +
    scale_color_manual(values = COL_STAGE, name = "Stage") +
    annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.5,
      label = sprintf("Spearman ρ = %.2f\np = %.3f", cor_inc$estimate, cor_inc$p.value),
      size = 3.5, color = "grey30") +
    labs(x = "Mean Dysbiosis Score (IBD samples)",
         y = "IBD Incidence per 100 000 (GBD 2017)") +
    theme_classic(base_size = 11) +
    theme(
      panel.background = element_rect(fill = "white"),
      plot.background  = element_rect(fill = "white", color = NA)
    )
  ggsave(file.path(out_dir, "score_vs_incidence.png"),
    p_inc, width = 6.5, height = 5, dpi = 150, bg = "white")
} else {
  message("Not enough countries (n=", nrow(country_gbd), ") for correlation. Need >= 4.")
}

message("Module 9 done. Outputs in ", out_dir)
