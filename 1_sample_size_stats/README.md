# 1. 样本量统计 + 地图 + 饼图

## 目的
按流行病学阶段、IBD/Control、国家统计样本量，并用柱状图、饼图和世界地图展示。

## 运行方式
在 R 或 RStudio 中，将工作目录设为项目根目录（即包含 `2_metadata_common.csv` 的目录），然后：

```r
source("1_sample_size_stats/01_sample_size_stats.R")
```

或在项目根目录下用 Rscript：

```bash
Rscript 1_sample_size_stats/01_sample_size_stats.R
```

## 依赖
- **tidyverse**（含 ggplot2、dplyr、readr 等）
- **scales**
- 地图图可选：**rnaturalearth**、**rnaturalearthdata**、**sf**（未安装则跳过地图，其余图照常生成）

安装示例：`install.packages(c("tidyverse", "scales", "rnaturalearth", "rnaturalearthdata", "sf"))`

## 输入
- `2_metadata_common.csv`：样本 ID、IBDControl、UCCD、Region
- `1_iso_country_Region_stage_prevalence_incidence.csv`：国家、stage、患病率/发病率

## 输出（在 `1_sample_size_stats/output/`）
- `count_by_stage_IBDControl.csv`：按阶段 × IBD/Control 的样本数
- `count_by_Region_stage_IBDControl.csv`：按国家 × 阶段 × IBD/Control
- `count_by_stage_CD_UC_Control.csv`：按阶段 × CD/UC/Control
- `table_by_Region_stage.csv`：按国家×阶段汇总表（含 Control/IBD/Total）
- `bar_stage_IBDControl.pdf/.png`：柱状图
- `pie_stage_IBDControl.pdf/.png`：饼图（阶段-组别）
- `pie_stage_only.pdf/.png`：饼图（仅阶段）
- `map_stage.pdf/.png`：世界地图（若已安装地图相关包）
