# 2. 物种相对丰度 → 门水平聚合

## 目的
将物种（species）相对丰度表按门（phylum）汇总，得到每个样本各门的相对丰度百分比，供后续堆叠柱状图（如按阶段、按 CD/UC/IBD/Control）使用。

## 运行方式
在项目根目录下：

```r
source("2_phylum_aggregation/01_species_to_phylum_aggregate.R")
```

或：

```bash
Rscript 2_phylum_aggregation/01_species_to_phylum_aggregate.R
```

## 依赖
- **tidyverse**（readr, dplyr, tidyr, stringr）

## 输入
- `3_public_relative_abundance.csv`：第一列为物种名（Genus_species），其余列为样本相对丰度
- `2_phylum_aggregation/genus_to_phylum.csv`：属名→门名映射表（可自行增补）

## 逻辑
1. 从物种名解析属名（第一个下划线前部分）。
2. 用 `genus_to_phylum.csv` 将属映射到门；未匹配的属归为 **Other**。
3. 同一门下的物种相对丰度在同一样本内相加，再按样本归一为百分比。

## 输出（在 `2_phylum_aggregation/output/`）
- **phylum_relative_abundance_wide.csv**：门 × 样本宽表，值为相对丰度百分比（堆叠图可直接用）
- **phylum_relative_abundance_long.csv**：长表（sample_id, phylum, rel_abundance_pct）
- **species_to_phylum_used.csv**：本数据中用到的物种–属–门对应
- **phylum_mean_abundance_summary.csv**：各门在全体样本中的平均相对丰度（便于选主要门或排序）

## 扩充门分类
若出现较多 **Other**，可在 `genus_to_phylum.csv` 中增加新行（genus, phylum），重新运行脚本即可。
