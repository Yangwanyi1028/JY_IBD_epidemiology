# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

Multi-cohort gut microbiome analysis across IBD epidemiological stages (7 countries: CHN/Stage 1, ESP/Stage 2, DNK+GBR+NLD+USA+AUS/Stage 3). The study tests whether microbiome dysbiosis signatures correlate with country-level IBD burden (GBD data).

## Running the Analysis

All R scripts must be run from the **project root** (the directory containing `2_metadata_common.csv`). Scripts auto-detect the root; when running via command line, set the working directory explicitly:

```bash
# Step 0 — integrate raw cohort files (run once)
cd IBD_GBDdata && python integrate_data.py

# Step 1 — sample size stats, maps, pie charts
Rscript 1_sample_size_stats/01_sample_size_stats.R

# Step 2 — aggregate species → phylum level
Rscript 2_phylum_aggregation/01_species_to_phylum_aggregate.R

# Step 3 — batch derivation + ComBat correction (must run before steps 4+)
Rscript 3_batch_effect_correction/01_batch_derive_and_correct.R
```

Or from RStudio: open any script and `source()` it — the scripts resolve the project root automatically via `rstudioapi::getSourceEditorContext()$path`.

## Installing Dependencies

```r
install.packages(c("tidyverse", "scales", "vegan",
                   "rnaturalearth", "rnaturalearthdata", "sf"))
if (!requireNamespace("BiocManager")) install.packages("BiocManager")
BiocManager::install("sva")  # required for ComBat in step 3
```

Python (step 0 only): `pandas`, `numpy` (standard scientific stack).

## Architecture & Data Flow

```
IBD_GBDdata/               ← raw per-cohort files (CSV + TXT formats)
    integrate_data.py      ← merges all cohorts; deduplicates shared controls
        ↓ produces
2_metadata_common.csv      ← canonical sample metadata (sample_id, IBDControl, UCCD, Region)
3_public_relative_abundance.csv  ← species × sample relative abundance matrix
1_iso_country_Region_stage_prevalence_incidence.csv  ← country→stage mapping + GBD metrics
        ↓ consumed by numbered modules
1_sample_size_stats/       → output/  (CSV tables, PNG maps/charts)
2_phylum_aggregation/      → output/  (phylum_relative_abundance_wide.csv, long.csv)
3_batch_effect_correction/ → output/  (CLR_corrected_sample_by_species.csv ← key downstream input)
```

**Modules 4+ must use** `3_batch_effect_correction/output/CLR_corrected_sample_by_species.csv` (batch-corrected CLR matrix) and `metadata_with_batch.csv` as their primary inputs, not the raw abundance CSV.

## Key Conventions

- **Figure output**: always PNG with white background (`bg = "white"`, `dpi = 150`). PDF copies are optional.
- **Outputs**: each module writes exclusively to its own `<module>/output/` subfolder.
- **Batch derivation**: batch is inferred from `sample_id` prefixes (see `3_batch_effect_correction/README.md` for the full prefix→batch mapping). Do not hard-code batch labels.
- **ComBat model**: preserves `IBDControl + stage` as biological signal when correcting; if the full model fails, falls back to batch-only correction.
- **Taxonomy mapping**: `2_phylum_aggregation/genus_to_phylum.csv` maps genus → phylum. Unmatched genera are labelled `Other`. Extend this file when new genera appear rather than modifying the aggregation script.
- **Shared controls deduplication**: cohorts that share control samples (HK CD/UC, PRJNA400072 PRISM, PRJNA400072 Netherlands) deduplicate by keeping controls from the first cohort loaded. This logic lives in `IBD_GBDdata/integrate_data.py`.

## Analysis Modules — Full Pipeline

```bash
# Run modules in order (each depends on the previous):
Rscript 4_alpha_diversity/04_alpha_diversity.R
Rscript 5_beta_diversity/05_beta_diversity.R
Rscript 6_phylum_stacked_bars/06_phylum_stacked_bars.R   # needs module 2 + 3
Rscript 7_differential_species/07_differential_species.R  # needs module 3
Rscript 8_coabundance_networks/08_coabundance_networks.R  # needs module 3
Rscript 9_dysbiosis_score/09_dysbiosis_score.R            # needs modules 3 + 7
```

| Module | Script | Key inputs | Key outputs |
|--------|--------|-----------|-------------|
| 4 | `04_alpha_diversity.R` | raw abundance + metadata | Shannon/Richness/Evenness boxplots; Dunn test CSV |
| 5 | `05_beta_diversity.R` | CLR corrected matrix | PCoA plots (group + stage); PERMANOVA CSV |
| 6 | `06_phylum_stacked_bars.R` | phylum long CSV + metadata | 4 stacked bar PNGs (CD/UC/IBD/Control) |
| 7 | `07_differential_species.R` | CLR corrected matrix | LEfSe results CSV; volcano + LDA bar plots; optional MaAsLin2 |
| 8 | `08_coabundance_networks.R` | CLR corrected matrix | edge lists, node metrics, network PNGs per stage×group |
| 9 | `09_dysbiosis_score.R` | CLR + LEfSe markers + GBD CSV | sample score CSV; score vs. GBD scatter plots |

**Additional R packages needed for modules 4–9:**

```r
install.packages(c("rstatix", "ggrepel", "igraph"))
if (!requireNamespace("BiocManager")) install.packages("BiocManager")
BiocManager::install("Maaslin2")   # optional — module 7 falls back to LEfSe-R if absent
```

New scripts should follow the existing naming pattern: `<N>_<folder>/0<N>_<description>.R`.
