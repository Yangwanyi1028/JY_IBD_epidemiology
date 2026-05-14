# =============================================================================
# Module 6: Phylum-Level Stacked Bar Charts
# Four charts (samples ordered by Firmicutes abundance within each):
#   1. CD patients across all stages
#   2. UC patients across all stages
#   3. All IBD patients across all stages
#   4. Control subjects across all stages
# Input   : 2_phylum_aggregation/output/phylum_relative_abundance_long.csv
#            3_batch_effect_correction/output/metadata_with_batch.csv
# Output  : 6_phylum_stacked_bars/output/
# Run     : Rscript 6_phylum_stacked_bars/06_phylum_stacked_bars.R
#   Requires module 2 (phylum aggregation) to have been run first.
# =============================================================================

tryCatch(
  { root_dir <- dirname(dirname(rstudioapi::getSourceEditorContext()$path)) },
  error = function(e) { root_dir <<- getwd() }
)
if (!file.exists("2_metadata_common.csv")) root_dir <- dirname(getwd())
setwd(root_dir)

if (!requireNamespace("tidyverse", quietly = TRUE))
  install.packages("tidyverse", repos = "https://cloud.r-project.org")
library(tidyverse)

out_dir <- "6_phylum_stacked_bars/output"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Nature/Cell publication phylum color palette (8 phyla + Other)
PHYLUM_COLORS <- c(
  "Firmicutes"      = "#E64B35",
  "Bacteroidetes"   = "#4DBBD5",
  "Proteobacteria"  = "#00A087",
  "Actinobacteria"  = "#3C5488",
  "Verrucomicrobia" = "#F39B7F",
  "Fusobacteria"    = "#8491B4",
  "Spirochaetes"    = "#91D1C2",
  "Tenericutes"     = "#DC0000",
  "Other"           = "#B09C85"
)

COL_STAGE <- c("Stage 1" = "#2c7bb6", "Stage 2" = "#fdae61", "Stage 3" = "#d7191c")

# Map new NCBI taxonomy names → traditional names used in IBD literature
PHYLUM_NAME_MAP <- c(
  "Bacillota"          = "Firmicutes",
  "Bacteroidota"       = "Bacteroidetes",
  "Pseudomonadota"     = "Proteobacteria",
  "Actinobacteriota"   = "Actinobacteria",
  "Verrucomicrobiota"  = "Verrucomicrobia",
  "Fusobacteriota"     = "Fusobacteria",
  "Spirochaetota"      = "Spirochaetes",
  "Mycoplasmatota"     = "Tenericutes",
  "Desulfobacterota"   = "Desulfobacteria",
  "Campylobacterota"   = "Campylobacteria"
)

# -----------------------------------------------------------------------------
# 1. Load phylum long table and metadata
# -----------------------------------------------------------------------------
phylum_path <- "2_phylum_aggregation/output/phylum_relative_abundance_long.csv"
if (!file.exists(phylum_path)) {
  stop("phylum_relative_abundance_long.csv not found. Run 2_phylum_aggregation/01_species_to_phylum_aggregate.R first.")
}
phylum_long <- read_csv(phylum_path, show_col_types = FALSE) %>%
  mutate(phylum = recode(phylum, !!!PHYLUM_NAME_MAP))

meta_path <- "3_batch_effect_correction/output/metadata_with_batch.csv"
if (!file.exists(meta_path)) {
  stop("metadata_with_batch.csv not found. Run 3_batch_effect_correction/01_batch_derive_and_correct.R first.")
}
meta <- read_csv(meta_path, show_col_types = FALSE) %>%
  filter(!is.na(stage)) %>%
  mutate(stage_label = paste0("Stage ", stage))

# -----------------------------------------------------------------------------
# 2. Select top 8 phyla by mean abundance; collapse rest to "Other"
# -----------------------------------------------------------------------------
top_phyla <- phylum_long %>%
  group_by(phylum) %>%
  summarise(mean_pct = mean(rel_abundance_pct, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(mean_pct)) %>%
  slice_head(n = 8) %>%
  pull(phylum)

phylum_long <- phylum_long %>%
  mutate(phylum_group = if_else(phylum %in% top_phyla, phylum, "Other")) %>%
  group_by(sample_id, phylum_group) %>%
  summarise(rel_abundance_pct = sum(rel_abundance_pct, na.rm = TRUE), .groups = "drop")

# Ordered factor for legend: top phyla by mean abundance, Other last
phylum_order <- c(
  intersect(top_phyla, unique(phylum_long$phylum_group)),
  "Other"
)
phylum_long <- phylum_long %>%
  mutate(phylum_group = factor(phylum_group, levels = rev(phylum_order)))

# Merge metadata
phylum_meta <- phylum_long %>%
  inner_join(meta %>% select(sample_id, IBDControl, UCCD, stage, stage_label, Region),
    by = "sample_id")

# -----------------------------------------------------------------------------
# 3. Order samples by Firmicutes abundance within each stage independently
# -----------------------------------------------------------------------------
order_within_stage <- function(df) {
  df %>%
    group_by(stage_label) %>%
    group_modify(function(stage_df, key) {
      firm_order <- stage_df %>%
        filter(phylum_group == "Firmicutes") %>%
        arrange(desc(rel_abundance_pct)) %>%
        pull(sample_id)
      # samples missing Firmicutes go to end
      all_ids <- unique(stage_df$sample_id)
      ordered_ids <- c(firm_order, setdiff(all_ids, firm_order))
      stage_df %>% mutate(sample_order = match(sample_id, ordered_ids))
    }) %>%
    ungroup()
}

# -----------------------------------------------------------------------------
# 4. Stacked bar chart builder — 3 facet panels (one per stage)
# -----------------------------------------------------------------------------
stacked_bar <- function(df, title) {
  # Assign per-stage Firmicutes ordering, then build a global x-axis label
  # that encodes stage + within-stage rank so facet_wrap can use free_x scales
  df <- order_within_stage(df)

  # Create a unique, sortable sample label per stage panel
  df <- df %>%
    mutate(
      stage_label = factor(stage_label, levels = c("Stage 1", "Stage 2", "Stage 3")),
      x_id = paste0(stage_label, "_", sprintf("%05d", sample_order), "_", sample_id)
    )

  # Per-stage sample counts for strip labels
  stage_n <- df %>%
    distinct(stage_label, sample_id) %>%
    count(stage_label) %>%
    mutate(strip = paste0(stage_label, "\n(n = ", n, ")"))
  strip_map <- setNames(stage_n$strip, as.character(stage_n$stage_label))
  df <- df %>%
    mutate(stage_strip = factor(strip_map[as.character(stage_label)],
                                levels = strip_map[c("Stage 1", "Stage 2", "Stage 3")]))

  ggplot(df, aes(x = x_id, y = rel_abundance_pct, fill = phylum_group)) +
    geom_col(width = 1, linewidth = 0) +
    scale_fill_manual(
      values = PHYLUM_COLORS,
      breaks = phylum_order,
      name   = "Phylum"
    ) +
    scale_y_continuous(expand = c(0, 0), limits = c(0, 100.5),
                       labels = function(x) paste0(x, "%")) +
    scale_x_discrete(breaks = NULL) +
    facet_wrap(~ stage_strip, nrow = 1, scales = "free_x") +
    labs(x = "Samples (ordered by Firmicutes abundance)",
         y = "Relative Abundance",
         title = title) +
    theme_classic(base_size = 11) +
    theme(
      panel.background    = element_rect(fill = "white"),
      plot.background     = element_rect(fill = "white", color = NA),
      strip.background    = element_rect(fill = "#f0f0f0", color = "grey70"),
      strip.text          = element_text(size = 10, face = "bold"),
      axis.line.x         = element_blank(),
      axis.ticks.x        = element_blank(),
      panel.spacing       = unit(0.8, "lines"),
      legend.key.size     = unit(0.45, "cm"),
      legend.text         = element_text(size = 9),
      legend.title        = element_text(size = 10, face = "bold"),
      plot.title          = element_text(size = 12, face = "bold"),
      panel.border        = element_rect(color = "grey70", fill = NA, linewidth = 0.4)
    )
}

# -----------------------------------------------------------------------------
# 5. Generate four charts
# -----------------------------------------------------------------------------
charts <- list(
  CD      = phylum_meta %>% filter(UCCD == "CD"),
  UC      = phylum_meta %>% filter(UCCD == "UC"),
  All_IBD = phylum_meta %>% filter(IBDControl == "IBD"),
  Control = phylum_meta %>% filter(IBDControl == "Control")
)
titles <- c(
  CD      = "Crohn's Disease — Phylum Relative Abundance by Stage",
  UC      = "Ulcerative Colitis — Phylum Relative Abundance by Stage",
  All_IBD = "All IBD (CD + UC) — Phylum Relative Abundance by Stage",
  Control = "Healthy Controls — Phylum Relative Abundance by Stage"
)

for (nm in names(charts)) {
  df_sub <- charts[[nm]]
  if (nrow(df_sub) == 0) {
    warning("No samples for chart: ", nm)
    next
  }
  n_samples <- n_distinct(df_sub$sample_id)
  p <- stacked_bar(df_sub, titles[[nm]])
  # Width proportional to sample count; 3 panels so add base width per panel
  w <- max(12, round(n_samples / 40) + 4)
  ggsave(file.path(out_dir, paste0("phylum_stacked_", nm, ".png")),
    p, width = min(w, 24), height = 5, dpi = 150, bg = "white")
  message("Saved chart: ", nm, " (", n_samples, " samples)")
}

message("Module 6 done. Outputs in ", out_dir)
