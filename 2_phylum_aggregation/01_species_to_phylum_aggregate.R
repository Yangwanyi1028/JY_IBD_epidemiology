# =============================================================================
# 分析 2：物种相对丰度 → 门水平聚合
# 目的：将 species 相对丰度表按门（phylum）汇总，供后续堆叠柱状图等使用
# 物种名为 "Genus_species" 形式，从属（genus）映射到门（genus_to_phylum.csv）
# =============================================================================

# 设置工作路径
tryCatch(
  { root_dir <- dirname(dirname(rstudioapi::getSourceEditorContext()$path)) },
  error = function(e) { root_dir <<- getwd() }
)
if (!file.exists("2_metadata_common.csv")) root_dir <- dirname(getwd())
setwd(root_dir)

# 依赖
if (!requireNamespace("tidyverse", quietly = TRUE)) install.packages("tidyverse", repos = "https://cloud.r-project.org")
library(tidyverse)

# -----------------------------------------------------------------------------
# 1. 读入物种→门映射（脚本所在目录下的 genus_to_phylum.csv）
# -----------------------------------------------------------------------------
script_dir <- "2_phylum_aggregation"
tax_path <- file.path(script_dir, "genus_to_phylum.csv")
if (!file.exists(tax_path)) tax_path <- "genus_to_phylum.csv"
genus_phylum <- read_csv(tax_path, show_col_types = FALSE)

# -----------------------------------------------------------------------------
# 2. 读入物种相对丰度（仅首列 + 样本列，避免内存过大）
# -----------------------------------------------------------------------------
abund_path <- "3_public_relative_abundance.csv"
# 先读表头确定样本列
header <- read_csv(abund_path, n_max = 0, show_col_types = FALSE)
sample_cols <- setdiff(names(header), "species")

# 读入：第一列为物种名（字符），其余为相对丰度（数值）
message("Reading abundance table (species + sample columns)...")
abund <- read_csv(abund_path, col_types = cols(species = col_character(), .default = col_double()), show_col_types = FALSE)
# 确保第一列名为 species
if (names(abund)[1] != "species") names(abund)[1] <- "species"

# -----------------------------------------------------------------------------
# 3. 从物种名解析属名，并匹配门
# -----------------------------------------------------------------------------
# 物种名格式：Genus_species 或 Genus_species_xxx；取第一个下划线前部分为 genus
# 处理可能的异常如 [Collinsella]
abund <- abund %>%
  mutate(
    genus = str_replace(species, "\\[|\\]", ""),
    genus = str_extract(genus, "^[^_]+")
  )

# 合并门信息（未匹配的记为 Other）
abund <- abund %>%
  left_join(genus_phylum, by = "genus") %>%
  mutate(phylum = replace_na(phylum, "Other"))

# 检查未匹配的属（可选，便于后续扩充 genus_to_phylum.csv）
unmapped <- abund %>% filter(phylum == "Other") %>% distinct(genus) %>% pull(genus)
if (length(unmapped) > 0) {
  message("Genera not in lookup (assigned to Other): ", paste(head(unmapped, 20), collapse = ", "), if (length(unmapped) > 20) " ..." else "")
}

# -----------------------------------------------------------------------------
# 4. 按门汇总：每个样本各门的相对丰度之和
# -----------------------------------------------------------------------------
sample_ids <- setdiff(names(abund), c("species", "genus", "phylum"))
abund_long <- abund %>%
  select(phylum, all_of(sample_ids)) %>%
  pivot_longer(-phylum, names_to = "sample_id", values_to = "abundance") %>%
  mutate(abundance = as.numeric(abundance))

phylum_by_sample <- abund_long %>%
  group_by(phylum, sample_id) %>%
  summarise(abundance = sum(abundance, na.rm = TRUE), .groups = "drop") %>%
  group_by(sample_id) %>%
  mutate(rel_abundance_pct = 100 * abundance / sum(abundance, na.rm = TRUE)) %>%
  ungroup()

# 宽表：行为门，列为样本，值为相对丰度百分比
phylum_wide <- phylum_by_sample %>%
  select(phylum, sample_id, rel_abundance_pct) %>%
  pivot_wider(names_from = sample_id, values_from = rel_abundance_pct, values_fill = 0)

# -----------------------------------------------------------------------------
# 5. 保存结果
# -----------------------------------------------------------------------------
dir.create(file.path(script_dir, "output"), showWarnings = FALSE)
out_dir <- file.path(script_dir, "output")

# 门×样本 宽表（供堆叠图等直接使用）
write_csv(phylum_wide, file.path(out_dir, "phylum_relative_abundance_wide.csv"))

# 门×样本 长表（含 sample_id, phylum, rel_abundance_pct）
write_csv(phylum_by_sample, file.path(out_dir, "phylum_relative_abundance_long.csv"))

# 物种→门映射表（本数据中用到的）
species_phylum <- abund %>% distinct(species, genus, phylum)
write_csv(species_phylum, file.path(out_dir, "species_to_phylum_used.csv"))

# 各门在全体样本中的平均相对丰度（便于排序与绘图时选主要门）
phylum_summary <- phylum_by_sample %>%
  group_by(phylum) %>%
  summarise(mean_pct = mean(rel_abundance_pct, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(mean_pct))
write_csv(phylum_summary, file.path(out_dir, "phylum_mean_abundance_summary.csv"))

message("Done. Outputs in ", out_dir, ":")
message("  - phylum_relative_abundance_wide.csv  (phylum x sample, for stacked bar)")
message("  - phylum_relative_abundance_long.csv (long format)")
message("  - species_to_phylum_used.csv         (species-genus-phylum)")
message("  - phylum_mean_abundance_summary.csv  (mean % per phylum)")
