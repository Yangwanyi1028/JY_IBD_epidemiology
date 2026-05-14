# 3. 批次效应：衍生批次变量与校正

## 目的
根据样本 ID 规则衍生批次（batch）变量，评估批次对菌群组成的影响，并用 ComBat 在 CLR 空间进行校正，供下游 alpha/beta 多样性及差异分析使用。

## 运行方式
在项目根目录下：

```r
setwd("你的路径/JY_IBD epidemiology")
source("3_batch_effect_correction/01_batch_derive_and_correct.R")
```

或：

```bash
Rscript 3_batch_effect_correction/01_batch_derive_and_correct.R
```

## 依赖
- **tidyverse**
- **vegan**（PERMANOVA、距离）
- **sva**（ComBat，需通过 BiocManager 安装）  
  若未安装：`BiocManager::install("sva")`

## 批次衍生规则（基于 sample_id 前缀）
| 前缀/模式 | batch_id |
|-----------|----------|
| EGAR | batch_EGA |
| ERR | batch_ERR |
| SRR | batch_SRR |
| AUS + 数字 | batch_AUS |
| SKST | batch_USA_SKST |
| p + 数字 | batch_USA_p |
| CSM/HSM/MSM/PSM/ESM | batch_NL_cohort |
| MH + 数字 | batch_MH |
| O2_ / V1_ | batch_O2_V1 |
| BX + 数字 | batch_BX |
| UC + 数字 | batch_UC |
| CD + 数字 | batch_CD |
| K + 数字 | batch_K |
| S + 数字 + _ | batch_S |
| MAA | batch_MAA |
| 其他 | batch_Other |

## 流程概要
1. 从 `2_metadata_common.csv` 和 `1_iso_country_...csv` 读入 metadata，衍生 `batch_id`，合并 `stage`。
2. 读入 `3_public_relative_abundance.csv`，加伪计数后做 **CLR 变换**（Aitchison 空间）。
3. **批次效应评估**：在 CLR 空间做 PERMANOVA（batch、Region），并做 PCA 按 batch/Region 着色。
4. **ComBat 校正**：在 CLR 空间以 `batch_id` 为批次、以 `~ IBDControl + stage` 为保留的生物学变量做 ComBat。
5. 校正后再次做 PERMANOVA(batch) 和 PCA，保存 **校正后 CLR 矩阵** 供下游使用。

## 输入
- `2_metadata_common.csv`
- `1_iso_country_Region_stage_prevalence_incidence.csv`
- `3_public_relative_abundance.csv`

## 输出（在 `3_batch_effect_correction/output/`）
- **metadata_with_batch.csv**：带 `batch_id` 与 `stage` 的样本表（下游统一用此表）。
- **batch_by_Region.csv**：批次 × Region 交叉表。
- **PERMANOVA_batch.csv** / **PERMANOVA_Region.csv**：校正前 PERMANOVA 结果。
- **PERMANOVA_batch_after_ComBat.csv**：校正后 batch 的 PERMANOVA。
- **PCA_CLR_by_batch.png** / **PCA_CLR_by_Region.png**：校正前 CLR-PCA。
- **PCA_CLR_after_ComBat_by_batch.png**：校正后 CLR-PCA（按 batch 着色）。
- **CLR_corrected_sample_by_species.csv**：校正后 CLR 矩阵（样本 × 物种），用于 alpha/beta 多样性等。
- **summary_batch_correction.txt**：简要文字汇总（校正前后 batch R²、p 等）。

## 下游使用
- Alpha/Beta 多样性、PCoA、差异分析等可选用 **CLR_corrected_sample_by_species.csv** 与 **metadata_with_batch.csv**，在 CLR 空间或由 CLR 算出的 Aitchison 距离下分析。
