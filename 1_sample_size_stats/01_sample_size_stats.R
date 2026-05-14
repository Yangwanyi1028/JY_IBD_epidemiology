# =============================================================================
# 分析 1：样本量统计 + 地图 + 饼图
# 目的：按流行病学阶段、IBD/Control、国家统计样本量，并用地图与饼图展示
# =============================================================================

# 设置工作路径：若在 RStudio 中运行则为项目根目录，否则为当前工作目录
# 也可手动设置： setwd("你的路径/JY_IBD epidemiology")
tryCatch(
  { root_dir <- dirname(dirname(rstudioapi::getSourceEditorContext()$path)) },
  error = function(e) { root_dir <<- getwd() }
)
# 若数据不在当前目录，则假定在上级目录（脚本在 1_sample_size_stats/ 下时）
if (!file.exists("2_metadata_common.csv")) root_dir <- dirname(getwd())
setwd(root_dir)

# 依赖包（未安装则先安装）
need_pkg <- c("tidyverse", "scales", "rnaturalearth", "rnaturalearthdata", "sf")
for (p in need_pkg) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p, repos = "https://cloud.r-project.org")
}
library(tidyverse)
library(scales)

# -----------------------------------------------------------------------------
# 1. 读入数据并合并阶段
# -----------------------------------------------------------------------------
meta <- read_csv("2_metadata_common.csv", show_col_types = FALSE)
country_stage <- read_csv("1_iso_country_Region_stage_prevalence_incidence.csv", show_col_types = FALSE)

# 仅保留有 country 编码的 7 国（与 metadata Region 对应）
country_stage <- country_stage %>%
  filter(!is.na(country), country != "") %>%
  select(country, stage, Country, prevalence, incidence)

# 为每个样本添加流行病学阶段
meta <- meta %>%
  left_join(country_stage, by = c("Region" = "country")) %>%
  rename(country_name = Country)

# 统计：按阶段 × IBDControl
count_stage_group <- meta %>%
  count(stage, IBDControl, name = "n") %>%
  filter(!is.na(stage))

# 统计：按 Region（国家）× 阶段 × IBDControl
count_region <- meta %>%
  count(Region, stage, IBDControl, name = "n") %>%
  filter(!is.na(stage))

# 统计：按阶段 × UCCD（CD/UC/Control）
count_uccd <- meta %>%
  mutate(
    group = case_when(
      IBDControl == "Control" ~ "Control",
      UCCD == "CD" ~ "CD",
      UCCD == "UC" ~ "UC",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(group)) %>%
  count(stage, group, name = "n") %>%
  filter(!is.na(stage))

# -----------------------------------------------------------------------------
# 2. 保存汇总表
# -----------------------------------------------------------------------------
dir.create("1_sample_size_stats/output", showWarnings = FALSE)

write_csv(count_stage_group, "1_sample_size_stats/output/count_by_stage_IBDControl.csv")
write_csv(count_region, "1_sample_size_stats/output/count_by_Region_stage_IBDControl.csv")
write_csv(count_uccd, "1_sample_size_stats/output/count_by_stage_CD_UC_Control.csv")

# -----------------------------------------------------------------------------
# 3. 饼图：按阶段 × IBD/Control
# -----------------------------------------------------------------------------
count_stage_group <- count_stage_group %>%
  mutate(
    stage_lab = paste0("Stage ", stage),
    cat = paste0(stage_lab, " - ", IBDControl)
  )

p_pie_stage <- ggplot(count_stage_group, aes(x = "", y = n, fill = cat)) +
  geom_col(width = 1) +
  coord_polar("y") +
  scale_fill_brewer(palette = "Set3", name = "Stage - Group") +
  theme_void() +
  theme(legend.position = "right", panel.background = element_rect(fill = "white")) +
  labs(title = "Sample size by epidemiologic stage and disease status")
ggsave("1_sample_size_stats/output/pie_stage_IBDControl.png", p_pie_stage, width = 8, height = 5, dpi = 150)

# 饼图：仅按阶段
count_stage <- count_stage_group %>% group_by(stage) %>% summarise(n = sum(n), .groups = "drop")
p_pie_stage_only <- ggplot(count_stage, aes(x = "", y = n, fill = factor(stage))) +
  geom_col(width = 1) +
  coord_polar("y") +
  scale_fill_brewer(palette = "Pastel1", name = "Stage") +
  theme_void() +
  theme(panel.background = element_rect(fill = "white")) +
  labs(title = "Sample size by epidemiologic stage")
ggsave("1_sample_size_stats/output/pie_stage_only.png", p_pie_stage_only, width = 6, height = 5, dpi = 150)

# -----------------------------------------------------------------------------
# 4. 柱状图：按阶段 × IBD/Control（更清晰）
# -----------------------------------------------------------------------------
p_bar <- ggplot(count_stage_group, aes(x = factor(stage), y = n, fill = IBDControl)) +
  geom_col(position = "dodge") +
  scale_fill_manual(values = c(Control = "gray70", IBD = "steelblue"), name = "Group") +
  labs(x = "Epidemiologic stage", y = "Sample size", title = "Sample size by stage and disease status") +
  theme_minimal() +
  theme(panel.background = element_rect(fill = "white")) 
ggsave("1_sample_size_stats/output/bar_stage_IBDControl.png", p_bar, width = 6, height = 4, dpi = 150)

# -----------------------------------------------------------------------------
# 5. 地图：按国家着色阶段 + 样本量
# -----------------------------------------------------------------------------
# Region 与地图国家名对应
region_to_country <- tibble(
  Region = c("USA", "GBR", "DNK", "NLD", "AUS", "CHN", "ESP"),
  map_country = c("United States", "United Kingdom", "Denmark", "Netherlands", "Australia", "China", "Spain")
)

country_n <- meta %>%
  filter(!is.na(stage)) %>%
  count(Region, stage, name = "n") %>%
  left_join(region_to_country, by = "Region")

# 尝试加载地图包；若失败则跳过地图
has_map <- requireNamespace("rnaturalearth", quietly = TRUE) && requireNamespace("sf", quietly = TRUE)
if (has_map) {
  tryCatch({
    library(rnaturalearth)
    library(sf)
    world <- ne_countries(scale = "medium", returnclass = "sf")
    # 合并：每个国家取主要 stage 和总样本量
    country_summary <- country_n %>%
      group_by(map_country, Region) %>%
      summarise(n = sum(n), stage = first(stage), .groups = "drop")
    world_join <- world %>%
      left_join(country_summary, by = c("name" = "map_country"))
    world_join <- world_join %>%
      mutate(
        stage_lab = if_else(!is.na(stage), paste0("Stage ", stage), NA_character_),
        n_lab = if_else(!is.na(n), as.character(n), NA_character_)
      )
    p_map <- ggplot(world_join) +
      geom_sf(aes(fill = stage_lab), color = "gray60", size = 0.2) +
      scale_fill_manual(
        values = c("Stage 1" = "#2c7bb6", "Stage 2" = "#abd9e9", "Stage 3" = "#d7191c"),
        na.value = "gray95", name = "Epidemiologic stage"
      ) +
      theme_minimal() +
      theme(legend.position = "bottom", panel.background = element_rect(fill = "white")) +
      labs(title = "Sample countries by epidemiologic stage")
    ggsave("1_sample_size_stats/output/map_stage.png", p_map, width = 10, height = 6, dpi = 150)
  }, error = function(e) message("Map plot skipped: ", conditionMessage(e)))
} else {
  message("Install rnaturalearth and sf for map plot. Skipping map.")
}

# -----------------------------------------------------------------------------
# 6. 按国家汇总表（供报告使用）
# -----------------------------------------------------------------------------
tab_region <- meta %>%
  filter(!is.na(stage)) %>%
  count(Region, stage, IBDControl, name = "n") %>%
  pivot_wider(names_from = IBDControl, values_from = n, values_fill = 0) %>%
  mutate(Total = Control + IBD)
write_csv(tab_region, "1_sample_size_stats/output/table_by_Region_stage.csv")

message("Done. Outputs in 1_sample_size_stats/output/")
