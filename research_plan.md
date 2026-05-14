# Research Plan: Gut Microbiome Characteristics Across IBD Epidemiological Stages

**Study Title:** Analysis of the Human Gut Microbiome in Relation to Inflammatory Bowel Disease (IBD) Across Different Epidemiological Stages

**Last updated:** 2026-05-14

---

## 1. Background & Rationale

IBD incidence and prevalence follow a globally recognized pattern described by Kaplan & Windsor (2021) [R02] as three active epidemiological stages:

| Stage | Countries in this study | Characteristics |
|-------|------------------------|-----------------|
| Stage 1 — Emergence | CHN | Low, rising incidence; low prevalence |
| Stage 2 — Acceleration | ESP | Rapidly rising incidence; low-to-moderate prevalence |
| Stage 3 — Compounding Prevalence | DNK, GBR, NLD, USA, AUS | Plateauing incidence; high and still-growing prevalence |

**Central hypothesis:** Countries at different epidemiological stages have undergone distinct environmental and lifestyle transitions, which are reflected in characteristic differences in the gut microbiome of IBD patients and controls. A microbiome-derived score should correlate positively with country-level IBD prevalence and incidence.

---

## 2. Data Sources

| Dataset ID | Country | Stage | IBD subtype(s) | n (IBD) | n (Control) |
|-----------|---------|-------|---------------|---------|-------------|
| HK cohort (PRJEB15371, PRJNA429990) | CHN | 1 | CD, UC | ~114 | ~69 |
| VilaAV_2018 | ESP | 2 | CD, UC | See meta | See meta |
| NielsenHB_2014 | DNK | 3 | CD, UC | See meta | See meta |
| IjazUZ_2017 | GBR | 3 | CD | See meta | See meta |
| PRJNA400072 (PRISM) | USA | 3 | CD, UC | ~121 | ~56 |
| HMP_2019_ibdmdb | USA | 3 | CD, UC | See meta | See meta |
| AUS cohort | AUS | 3 | CD | ~98 | ~81 |
| LifeLinesDeep_2016 | NLD | 3 | UC, CD | See meta | See meta |

**Key references:** [R04] HMP/IBDMDB, [R05] LifeLinesDeep, [R06] NielsenHB, [R07] IjazUZ, [R08] VilaAV, [R09] HallAB.

---

## 3. Analysis Pipeline

### Step 1 — Data Preprocessing
- Derive batch variables from sample ID naming conventions
- Apply batch effect correction (ComBat or equivalent) to integrated relative abundance matrix
- Verify correction using PCoA plots before/after
- **Output folder:** `3_batch_effect_correction/`

### Step 2 — Sample Characterization
- Summary table: sample counts by country, IBD type (CD/UC), and epidemiological stage
- Visualization: world map with stage-coded country colors; pie charts per stage showing IBD/control proportions
- **Reference:** [R02], [R03]

### Step 3 — Alpha Diversity
- Metrics: Shannon index, observed species richness, Faith's PD
- Comparisons: IBD vs. control within each stage; across stages within IBD; across stages within controls
- Statistics: Kruskal-Wallis with Dunn's post-hoc; significance levels annotated on plots
- **Output:** boxplots per metric, faceted by stage

### Step 4 — Beta Diversity
- Distance matrix: Bray-Curtis (compositional); optionally UniFrac [R15]
- Visualization: PCoA plot (color = IBD/control; shape = epidemiological stage)
- Statistics: PERMANOVA [R16] for variance partitioning (disease status, stage, country, batch)
- **Output:** PCoA plots, PERMANOVA results table

### Step 5 — Phylum-Level Composition
- Aggregate species-level data to phylum (folder: `2_phylum_aggregation/`)
- Four stacked bar charts, samples ordered by Firmicutes abundance:
  1. CD patients across stages
  2. UC patients across stages
  3. All IBD patients across stages
  4. Controls across stages
- **Output:** 4 PNG stacked bar charts (white background)

### Step 6 — Differential Species Analysis
- **Method A — LEfSe [R13]:** IBD vs. control within each stage; LDA score threshold ≥ 2
- **Method B — MaAsLin2 [R14]:** multivariable model (fixed: disease status, stage; random: cohort/batch)
  - Adjusted p-value threshold: <0.05 (relax to <0.25 if necessary)
- Overlap visualization: UpSetR or Venn diagrams (enriched species / depleted species)
- Alternative: country-level pairwise comparisons to identify stage-characteristic species

### Step 7 — Co-abundance & Relationship Analysis
- Construct species co-abundance networks per stage [R17]
- Identify stage-specific network hubs and modules
- Examine prevalence-abundance dynamics for stage-specific marker species

### Step 8 — Dysbiosis Score Development
- Define scoring metric based on IBD-characteristic species identified in Steps 6–7
- Weight species contributions (consider sample size per country)
- Methods candidates: logistic regression, random forest, machine learning ensemble
- Output: one score per country

### Step 9 — Correlation with Epidemiological Data
- Correlate dysbiosis score with GBD-derived prevalence and incidence per country [R03]
- Expected: positive correlation (higher score in Stage 3 countries)
- Statistics: Pearson/Spearman correlation; scatter plot with regression line

---

## 4. Expected Outcomes

1. Stage 1 (CHN): lower alpha diversity reduction; higher Prevotella; less pronounced Firmicutes depletion
2. Stage 3 (Western): more severe dysbiosis; greater Proteobacteria enrichment; stronger Firmicutes depletion
3. Stage 2 (ESP): intermediate microbiome profile reflecting transitional exposome
4. Positive correlation between dysbiosis score and country-level IBD burden

---

## 5. Deliverables

| # | Item | Format |
|---|------|--------|
| D1 | All R analysis scripts, commented | `.R` files in named folders |
| D2 | Result tables (alpha, beta, LEfSe, MaAsLin2) | `.csv` |
| D3 | Figures (maps, PCoA, stacked bars, UpSetR, scatter) | PNG, white background |
| D4 | Structured report (Methods → Results → Discussion) | `.md` or Word |
| D5 | Final manuscript | Word/LaTeX |

---

## 6. References (Key)

- [R02] Kaplan & Windsor (2021) Nat Rev Gastroenterol Hepatol — epidemiological stage framework
- [R03] GBD 2017 IBD Collaborators (2020) Lancet GH — burden data
- [R04] Lloyd-Price et al. (2019) Nature — HMP2/IBDMDB
- [R05] Zhernakova et al. (2016) Science — LifeLinesDeep
- [R13] Segata et al. (2011) Genome Biology — LEfSe
- [R14] Mallick et al. (2021) PLOS Comp Biol — MaAsLin2

Full reference list: [`references/reference_list.md`](references/reference_list.md)
