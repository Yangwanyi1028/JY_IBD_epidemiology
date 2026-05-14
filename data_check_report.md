# IBD 流行病学数据检查报告

## 1. 文件概览

| 文件 | 行数 | 列数/说明 |
|------|------|-----------|
| 1_iso_country_Region_stage_prevalence_incidence.csv | 65 | 7 列：iso, Country, Region, stage, prevalence, incidence, country |
| 2_metadata_common.csv | 6160 | 4 列：sample_id, IBDControl, UCCD, Region（1 表头 + 6159 样本） |
| 3_public_relative_abundance.csv | 1055 | 6160 列（1 列 species + 6159 样本），物种数 1054 |

---

## 2. 文件 1：国家/阶段/患病率

- **结构**：每行一国，含 iso（如 CN、US）、Country 全名、Region 地理区、stage（1/2/3）、prevalence、incidence。
- **与计划对应**：仅部分国家有第 7 列 `country`（用于和 metadata 的 Region 对接）：
  - **CHN** (CN, China) → stage **1**
  - **ESP** (ES, Spain) → stage **2**
  - **AUS, DNK, GBR, NLD, USA** → stage **3**
- **注意**：分析计划中写“DNK, ESP, GBR, NLD, USA, AUS: Stage 3”，但 file1 中 **ESP 为 stage 2**。若按“流行病学阶段”定义，应以 file1 为准：**Stage 1 = CHN；Stage 2 = ESP；Stage 3 = AUS, DNK, GBR, NLD, USA**。

---

## 3. 文件 2：样本元数据

### 3.1 Region 分布（与丰度表对应样本）

| Region | 样本数 |
|--------|--------|
| USA | 2300 |
| NLD | 1870 |
| CHN | 687 |
| DNK | 576 |
| ESP | 359 |
| GBR | 188 |
| AUS | 179 |
| **合计** | **6159** |

（无“Region”作为取值的异常行；此前统计中的 “1 Region” 为表头。）

### 3.2 IBDControl × UCCD

| IBDControl | UCCD | 样本数 |
|------------|------|--------|
| Control | （空） | 2615 |
| IBD | CD | 2035 |
| IBD | UC | 1509 |

- Control 的 UCCD 为空为**设计如此**，非缺失错误。

### 3.3 与丰度表对应关系

- metadata 中 **sample_id** 与丰度表表头（除第一列 `species`）**逐一一致**，无多余、无遗漏。
- 丰度表列数 = 1（species）+ 6159（样本）= 6160，与 metadata 行数（1 表头 + 6159 样本）一致。

---

## 4. 文件 3：物种相对丰度

- **结构**：第一列为物种名（species），其余列为样本 ID，值为相对丰度（数值，如 0–65+）。
- **规模**：1054 个物种 × 6159 个样本；文件较大（约 27MB+），读入时建议按列/块或仅读所需样本列。
- **层级**：当前为 **物种水平**（species）；若需门水平堆叠图，需自行从物种名聚合到门（如 Bacteroides → Bacteroidota）。

---

## 5. 合并与阶段映射

- **metadata → 阶段**：用 metadata 的 **Region** 与 file1 的 **country** 匹配（CHN, ESP, AUS, DNK, GBR, NLD, USA），取 file1 的 **stage** 得到每个样本的流行病学阶段。
- **丰度 + 元数据**：以 **sample_id** 为键，将 metadata 的 IBDControl、UCCD、Region（及由此得到的 stage）合并到丰度表样本列即可。

---

## 6. 注意事项与建议

1. **阶段定义**：以 file1 为准，ESP 为 Stage 2，其余 5 国为 Stage 3；若分析计划中“ESP 属 Stage 3”为笔误，建议在报告中统一说明。
2. **门水平分析**：物种名多为“属_种”形式（如 `Faecalibacterium_prausnitzii`），需额外步骤（如参考分类库或名称规则）汇总到门水平再做堆叠图。
3. **批次**：metadata 中无“研究/批次”列；若需做批次效应校正，需从原始数据或样本 ID 规则中衍生批次变量。
4. **缺失**：metadata 中 IBDControl、Region 均无缺失；UCCD 仅在 Control 中为空，属预期。

---

## 7. 小结

| 检查项 | 结果 |
|--------|------|
| 三表行/列维度 | 一致，可对齐 |
| metadata 与丰度表 sample_id | 完全一致 |
| 阶段–国家映射 | 已明确，需统一 ESP 为 Stage 2 |
| 缺失与异常值 | 仅 Control 的 UCCD 为空，符合设计 |
| 后续分析 | 可进行样本量统计、多样性、堆叠图等；门水平需先做物种→门聚合；批次需补充变量 |

数据检查通过，可按分析计划进行后续步骤；建议先统一“流行病学阶段”定义并写入方法部分。
