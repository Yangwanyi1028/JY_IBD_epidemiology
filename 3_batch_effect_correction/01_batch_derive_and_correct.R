# =============================================================================
# 分析 3：批次效应——从样本 ID 衍生批次变量并进行校正
# 目的：根据 sample_id 规则衍生 batch 变量，评估批次效应，并用 ComBat 校正
# 下游分析（alpha/beta 多样性、差异分析）可使用校正后数据
# =============================================================================

# 工作路径
tryCatch(
  { root_dir <- dirname(dirname(rstudioapi::getSourceEditorContext()$path)) },
  error = function(e) { root_dir <- getwd() }
)
if (!file.exists("2_metadata_common.csv")) root_dir <- dirname(getwd())
setwd(root_dir)

# 依赖（sva 需从 BiocManager 安装）
if (!requireNamespace("tidyverse", quietly = TRUE)) install.packages("tidyverse", repos = "https://cloud.r-project.org")
if (!requireNamespace("vegan", quietly = TRUE)) install.packages("vegan", repos = "https://cloud.r-project.org")
if (!requireNamespace("sva", quietly = TRUE)) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", repos = "https://cloud.r-project.org")
  BiocManager::install("sva", update = FALSE, ask = FALSE)
}
library(tidyverse)
library(vegan)

# -----------------------------------------------------------------------------
# 1. 从 sample_id 衍生 batch 变量（基于 ID 前缀/规则）
# -----------------------------------------------------------------------------
derive_batch <- function(sample_id) {
  id <- as.character(sample_id)
  batch <- dplyr::case_when(
    grepl("^EGAR", id) ~ "batch_EGA",
    grepl("^ERR", id) ~ "batch_ERR",
    grepl("^SRR", id) ~ "batch_SRR",
    grepl("^AUS[0-9]", id) ~ "batch_AUS",
    grepl("^SKST", id) ~ "batch_USA_SKST",
    grepl("^p[0-9]", id) ~ "batch_USA_p",
    grepl("^CSM|^HSM|^MSM|^PSM|^ESM", id) ~ "batch_NL_cohort",
    grepl("^MH[0-9]", id) ~ "batch_MH",
    grepl("^O2_|^V1_", id) ~ "batch_O2_V1",
    grepl("^BX[0-9]", id) ~ "batch_BX",
    grepl("^UC[0-9]|^UC[0-9][0-9]", id) ~ "batch_UC",
    grepl("^CD[0-9]|^CD[0-9][0-9]", id) ~ "batch_CD",
    grepl("^K[0-9]", id) ~ "batch_K",
    grepl("^S[0-9]+_", id) | grepl("^S[0-9]+a_", id) ~ "batch_S",
    grepl("^MAA", id) ~ "batch_MAA",
    TRUE ~ "batch_Other"
  )
  batch
}

meta <- read_csv("2_metadata_common.csv", show_col_types = FALSE)
country_stage <- read_csv("1_iso_country_Region_stage_prevalence_incidence.csv", show_col_types = FALSE) %>%
  filter(!is.na(country), country != "") %>%
  select(country, stage)

meta <- meta %>%
  mutate(batch_id = derive_batch(sample_id)) %>%
  left_join(country_stage, by = c("Region" = "country"))

# 保存带 batch 与 stage 的 metadata（供下游使用）
dir.create("3_batch_effect_correction/output", showWarnings = FALSE)

# 批次 × Region 交叉表（检查 batch 与国家的对应）
batch_region <- meta %>% count(batch_id, Region, name = "n")
write_csv(batch_region, "3_batch_effect_correction/output/batch_by_Region.csv")
write_csv(meta, "3_batch_effect_correction/output/metadata_with_batch.csv")

# -----------------------------------------------------------------------------
# 2. 读入丰度数据（物种水平，用于 CLR + ComBat）
# -----------------------------------------------------------------------------
message("Reading abundance table...")
abund <- read_csv("3_public_relative_abundance.csv",
  col_types = cols(species = col_character(), .default = col_double()),
  show_col_types = FALSE
)
# 物种为行、样本为列
species_vec <- abund$species
abund_mat <- as.matrix(abund[, -1])
rownames(abund_mat) <- species_vec
# 样本顺序与 metadata 一致
sample_ids <- colnames(abund_mat)
meta <- meta %>% filter(sample_id %in% sample_ids) %>% arrange(match(sample_id, sample_ids))
abund_mat <- abund_mat[, meta$sample_id]

# 伪计数后 CLR 变换（按样本/列）
pseudo <- 0.5
abund_closed <- sweep(abund_mat + pseudo, 2, colSums(abund_mat + pseudo), "/")
geom_mean <- exp(colMeans(log(abund_closed)))
clr_mat <- log(abund_closed) - log(geom_mean[col(abund_closed)])
# 行为物种，列为样本
clr_mat <- t(clr_mat)

# -----------------------------------------------------------------------------
# 3. 批次效应评估：PERMANOVA（Aitchison = 欧氏距离 on CLR）
# -----------------------------------------------------------------------------
set.seed(123)
perm_batch <- adonis2(
  clr_mat ~ batch_id,
  data = meta,
  method = "euclidean",
  permutations = 999,
  by = "margin"
)
perm_region <- adonis2(
  clr_mat ~ Region,
  data = meta,
  method = "euclidean",
  permutations = 999,
  by = "margin"
)

# 保存 PERMANOVA 结果
write_csv(as.data.frame(perm_batch) %>% rownames_to_column("term"), "3_batch_effect_correction/output/PERMANOVA_batch.csv")
write_csv(as.data.frame(perm_region) %>% rownames_to_column("term"), "3_batch_effect_correction/output/PERMANOVA_Region.csv")

# -----------------------------------------------------------------------------
# 4. 可视化：PCA（CLR 空间）按 batch 与按 Region 着色
# -----------------------------------------------------------------------------
pca_clr <- prcomp(clr_mat, center = TRUE, scale. = FALSE)
pca_scores <- as.data.frame(pca_clr$x[, 1:4])
pca_scores$sample_id <- rownames(pca_scores)
pca_scores <- pca_scores %>%
  left_join(meta %>% select(sample_id, batch_id, Region, IBDControl, stage), by = "sample_id")
var_exp <- summary(pca_clr)$importance["Proportion of Variance", 1:4] * 100

p_pca_batch <- ggplot(pca_scores, aes(PC1, PC2, color = batch_id)) +
  geom_point(alpha = 0.6, size = 1.5) +
  scale_color_brewer(palette = "Set3", name = "Batch") +
  labs(
    x = paste0("PC1 (", round(var_exp[1], 1), "%)"),
    y = paste0("PC2 (", round(var_exp[2], 1), "%)"),
    title = "PCA on CLR-transformed abundance (colored by batch)"
  ) +
  theme_minimal() +
  theme(legend.position = "right", legend.text = element_text(size = 7))

p_pca_region <- ggplot(pca_scores, aes(PC1, PC2, color = Region)) +
  geom_point(alpha = 0.6, size = 1.5) +
  labs(
    x = paste0("PC1 (", round(var_exp[1], 1), "%)"),
    y = paste0("PC2 (", round(var_exp[2], 1), "%)"),
    title = "PCA on CLR-transformed abundance (colored by Region)"
  ) +
  theme_minimal() +
  theme(legend.position = "right")

ggsave("3_batch_effect_correction/output/PCA_CLR_by_batch.pdf", p_pca_batch, width = 9, height = 6)
ggsave("3_batch_effect_correction/output/PCA_CLR_by_batch.png", p_pca_batch, width = 9, height = 6, dpi = 150, bg = "white")
ggsave("3_batch_effect_correction/output/PCA_CLR_by_Region.pdf", p_pca_region, width = 8, height = 6)
ggsave("3_batch_effect_correction/output/PCA_CLR_by_Region.png", p_pca_region, width = 8, height = 6, dpi = 150, bg = "white")

# -----------------------------------------------------------------------------
# 5. ComBat 校正（在 CLR 空间，保留 IBDControl + stage 的生物学变异）
# -----------------------------------------------------------------------------
# 转回 样本×物种 矩阵，ComBat 要求 特征×样本
clr_for_combat <- t(clr_mat)
batch_vec <- meta$batch_id
# 设计矩阵：保留疾病状态与阶段，去除批次
mod <- model.matrix(~ IBDControl + stage, data = meta)
if (!requireNamespace("sva", quietly = TRUE)) {
  message("Package sva not installed. Skipping ComBat. Install: BiocManager::install('sva')")
  clr_combat <- clr_for_combat
} else {
  library(sva)
  # ComBat 在 CLR 空间去批次，mod 保留 IBDControl + stage
  clr_combat <- tryCatch(
    ComBat(dat = clr_for_combat, batch = batch_vec, mod = mod),
    error = function(e) {
      message("ComBat with mod failed, using batch only: ", conditionMessage(e))
      ComBat(dat = clr_for_combat, batch = batch_vec)
    }
  )
}

# 校正后 PERMANOVA（batch 解释度应下降）
clr_combat_t <- t(clr_combat)
set.seed(123)
perm_batch_after <- adonis2(
  clr_combat_t ~ batch_id,
  data = meta,
  method = "euclidean",
  permutations = 999,
  by = "margin"
)
write_csv(as.data.frame(perm_batch_after) %>% rownames_to_column("term"),
  "3_batch_effect_correction/output/PERMANOVA_batch_after_ComBat.csv")

# -----------------------------------------------------------------------------
# 6. 保存校正后 CLR 矩阵（供 alpha/beta 多样性等下游使用）
# -----------------------------------------------------------------------------
# 样本 × 物种，CLR 校正后
clr_corrected_sample_by_species <- t(clr_combat)
rownames(clr_corrected_sample_by_species) <- meta$sample_id
colnames(clr_corrected_sample_by_species) <- species_vec
write_csv(
  clr_corrected_sample_by_species %>% as.data.frame() %>% rownames_to_column("sample_id"),
  "3_batch_effect_correction/output/CLR_corrected_sample_by_species.csv"
)

# 校正后 PCA 图
pca_after <- prcomp(clr_combat_t, center = TRUE, scale. = FALSE)
pca_after_scores <- as.data.frame(pca_after$x[, 1:4])
pca_after_scores$sample_id <- rownames(pca_after_scores)
pca_after_scores <- pca_after_scores %>%
  left_join(meta %>% select(sample_id, batch_id, Region, IBDControl, stage), by = "sample_id")
var_exp_after <- summary(pca_after)$importance["Proportion of Variance", 1:4] * 100

p_pca_after_batch <- ggplot(pca_after_scores, aes(PC1, PC2, color = batch_id)) +
  geom_point(alpha = 0.6, size = 1.5) +
  scale_color_brewer(palette = "Set3", name = "Batch") +
  labs(
    x = paste0("PC1 (", round(var_exp_after[1], 1), "%)"),
    y = paste0("PC2 (", round(var_exp_after[2], 1), "%)"),
    title = "PCA after ComBat (colored by batch)"
  ) +
  theme_minimal() +
  theme(legend.position = "right", legend.text = element_text(size = 7))

ggsave("3_batch_effect_correction/output/PCA_CLR_after_ComBat_by_batch.png", p_pca_after_batch, width = 9, height = 6, dpi = 150, bg = "white")

# -----------------------------------------------------------------------------
# 7. 简要结果汇总
# -----------------------------------------------------------------------------
summary_text <- c(
  "Batch effect correction summary",
  paste0("PERMANOVA (batch) before ComBat: R2 = ", round(perm_batch$R2[1], 4), ", p = ", round(perm_batch$`Pr(>F)`[1], 4)),
  paste0("PERMANOVA (batch) after ComBat:  R2 = ", round(perm_batch_after$R2[1], 4), ", p = ", round(perm_batch_after$`Pr(>F)`[1], 4)),
  paste0("PERMANOVA (Region): R2 = ", round(perm_region$R2[1], 4), ", p = ", round(perm_region$`Pr(>F)`[1], 4))
)
writeLines(summary_text, "3_batch_effect_correction/output/summary_batch_correction.txt")

message("Done. Outputs in 3_batch_effect_correction/output/")
message("  - metadata_with_batch.csv")
message("  - batch_by_Region.csv")
message("  - PERMANOVA_*.csv, PCA_*.png, CLR_corrected_sample_by_species.csv")
