# =============================================================================
# Module 5: Beta Diversity
# Distance : Aitchison (Euclidean on CLR) — batch-corrected
# Viz      : PCoA plots (color = IBD/Control; shape = stage)
# Stats    : PERMANOVA (vegan::adonis2) — IBDControl + stage + batch
# Input   : 3_batch_effect_correction/output/CLR_corrected_sample_by_species.csv
#            3_batch_effect_correction/output/metadata_with_batch.csv
# Output  : 5_beta_diversity/output/
# Run     : Rscript 5_beta_diversity/05_beta_diversity.R
# =============================================================================

tryCatch(
  { root_dir <- dirname(dirname(rstudioapi::getSourceEditorContext()$path)) },
  error = function(e) { root_dir <<- getwd() }
)
if (!file.exists("2_metadata_common.csv")) root_dir <- dirname(getwd())
setwd(root_dir)

for (p in c("tidyverse", "vegan")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p, repos = "https://cloud.r-project.org")
}
library(tidyverse)
library(vegan)

COL_GROUP <- c("IBD" = "#E64B35", "Control" = "#4DBBD5")
COL_STAGE <- c("1" = "#2c7bb6", "2" = "#fdae61", "3" = "#d7191c")

out_dir <- "5_beta_diversity/output"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# -----------------------------------------------------------------------------
# 1. Load CLR-corrected matrix (sample × species)
# -----------------------------------------------------------------------------
clr_path <- "3_batch_effect_correction/output/CLR_corrected_sample_by_species.csv"
if (!file.exists(clr_path)) {
  stop("CLR_corrected_sample_by_species.csv not found. Run module 3 first.")
}
clr_df   <- read_csv(clr_path, show_col_types = FALSE)
clr_mat  <- as.matrix(clr_df[, -1])
rownames(clr_mat) <- clr_df$sample_id

# -----------------------------------------------------------------------------
# 2. Load and align metadata
# -----------------------------------------------------------------------------
meta <- read_csv("3_batch_effect_correction/output/metadata_with_batch.csv",
  show_col_types = FALSE) %>%
  filter(sample_id %in% rownames(clr_mat), !is.na(stage))
clr_mat <- clr_mat[meta$sample_id, ]

# -----------------------------------------------------------------------------
# 3. Aitchison distance + PCoA
# -----------------------------------------------------------------------------
ait_dist <- dist(clr_mat, method = "euclidean")
pcoa     <- cmdscale(ait_dist, k = min(10, nrow(clr_mat) - 1), eig = TRUE)
eig_pos  <- pcoa$eig[pcoa$eig > 0]
var_exp  <- 100 * eig_pos / sum(eig_pos)

pcoa_df <- as_tibble(pcoa$points[, 1:4], .name_repair = "minimal") %>%
  setNames(c("PC1", "PC2", "PC3", "PC4")) %>%
  mutate(sample_id = meta$sample_id) %>%
  left_join(meta %>% select(sample_id, IBDControl, stage, Region, batch_id),
    by = "sample_id")

write_csv(pcoa_df, file.path(out_dir, "PCoA_coordinates.csv"))

# -----------------------------------------------------------------------------
# 4. PERMANOVA: variance partitioning (IBDControl, stage, batch)
# -----------------------------------------------------------------------------
set.seed(42)
perm_full <- adonis2(
  clr_mat ~ IBDControl + stage + batch_id,
  data         = meta,
  method       = "euclidean",
  permutations = 999,
  by           = "margin"
)
perm_df <- as.data.frame(perm_full) %>%
  rownames_to_column("term") %>%
  rename(R2 = R2, p_value = `Pr(>F)`)
write_csv(perm_df, file.path(out_dir, "PERMANOVA_results.csv"))

message("PERMANOVA (R2, p):")
print(perm_df[, c("term", "R2", "p_value")])

# -----------------------------------------------------------------------------
# 5. PCoA plots
# -----------------------------------------------------------------------------
make_pcoa_plot <- function(df, fill_var, shape_var, fill_vals, shape_vals,
                           fill_name, shape_name, title = NULL) {
  ggplot(df, aes(x = PC1, y = PC2,
                 fill  = .data[[fill_var]],
                 shape = .data[[shape_var]])) +
    geom_point(size = 2.2, alpha = 0.85, color = "white", stroke = 0.25) +
    scale_fill_manual(values = fill_vals, name = fill_name) +
    scale_shape_manual(values = shape_vals, name = shape_name) +
    guides(
      fill  = guide_legend(override.aes = list(shape = 21, size = 3)),
      shape = guide_legend(override.aes = list(fill = "grey40", size = 3))
    ) +
    labs(
      x     = sprintf("PC1 (%.1f%%)", var_exp[1]),
      y     = sprintf("PC2 (%.1f%%)", var_exp[2]),
      title = title
    ) +
    theme_classic(base_size = 11) +
    theme(
      panel.background = element_rect(fill = "white"),
      plot.background  = element_rect(fill = "white", color = NA),
      legend.position  = "right",
      plot.title       = element_text(size = 10, face = "bold")
    )
}

# Plot A: color = IBD/Control, shape = stage
p_group <- make_pcoa_plot(
  pcoa_df %>% mutate(stage_f = factor(stage)),
  fill_var   = "IBDControl",
  shape_var  = "stage_f",
  fill_vals  = COL_GROUP,
  shape_vals = c("1" = 21, "2" = 22, "3" = 24),
  fill_name  = "Group",
  shape_name = "Stage",
  title      = "PCoA — Aitchison distance (batch-corrected CLR)"
)
ggsave(file.path(out_dir, "PCoA_by_group.png"),
  p_group, width = 7, height = 5, dpi = 150, bg = "white")

# Plot B: color = stage, shape = IBD/Control
p_stage <- make_pcoa_plot(
  pcoa_df %>% mutate(stage_f = factor(stage)),
  fill_var   = "stage_f",
  shape_var  = "IBDControl",
  fill_vals  = COL_STAGE,
  shape_vals = c("IBD" = 21, "Control" = 24),
  fill_name  = "Stage",
  shape_name = "Group",
  title      = "PCoA — Aitchison distance (batch-corrected CLR)"
)
ggsave(file.path(out_dir, "PCoA_by_stage.png"),
  p_stage, width = 7, height = 5, dpi = 150, bg = "white")

# Plot C: faceted by stage
p_facet <- ggplot(pcoa_df %>% mutate(stage_f = paste0("Stage ", stage)),
    aes(x = PC1, y = PC2, fill = IBDControl)) +
  geom_point(shape = 21, size = 1.8, alpha = 0.8, color = "white", stroke = 0.2) +
  facet_wrap(~ stage_f, nrow = 1) +
  scale_fill_manual(values = COL_GROUP, name = NULL) +
  labs(
    x = sprintf("PC1 (%.1f%%)", var_exp[1]),
    y = sprintf("PC2 (%.1f%%)", var_exp[2])
  ) +
  theme_classic(base_size = 10) +
  theme(
    panel.background = element_rect(fill = "white"),
    plot.background  = element_rect(fill = "white", color = NA),
    strip.background = element_blank(),
    strip.text       = element_text(face = "bold"),
    legend.position  = "top"
  )
ggsave(file.path(out_dir, "PCoA_faceted_by_stage.png"),
  p_facet, width = 10, height = 4, dpi = 150, bg = "white")

message("Module 5 done. Outputs in ", out_dir)
