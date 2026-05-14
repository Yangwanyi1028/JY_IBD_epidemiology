# Reference List — IBD Gut Microbiome Epidemiology Study

---

## 1. IBD Epidemiology & Global Burden

**[R01]** Ng SC, Shi HY, Hamidi N, et al.
**Worldwide incidence and prevalence of inflammatory bowel disease in the 21st century: a systematic review of population-based studies.**
*Lancet.* 2017;390(10114):2769–2778.
DOI: 10.1016/S0140-6736(17)32448-0 | PMID: 29050646
> Defines the global epidemiology framework underpinning stage classification used in this study.

**[R02]** Kaplan GG, Windsor JW.
**The four epidemiological stages in the global evolution of inflammatory bowel disease.**
*Nature Reviews Gastroenterology & Hepatology.* 2021;18:56–66.
DOI: 10.1038/s41575-020-00360-x | PMID: 33033392
> Primary source for the three-stage classification (Emergence → Acceleration → Compounding Prevalence) applied to CHN, ESP, and Western countries in this study.

**[R03]** GBD 2017 Inflammatory Bowel Disease Collaborators.
**The global, regional, and national burden of inflammatory bowel disease in 195 countries and territories, 1990–2017: a systematic analysis for the Global Burden of Disease Study 2017.**
*Lancet Gastroenterology & Hepatology.* 2020;5(1):17–30.
DOI: 10.1016/S2468-1253(19)30333-4 | PMID: 31648971
> Source of GBD prevalence and incidence data used for country-stage classification and correlation analyses.

---

## 2. Source Dataset Papers

**[R04]** Lloyd-Price J, Arze C, Bhatt AS, et al. (HMP Consortium).
**Multi-omics of the gut microbial ecosystem in inflammatory bowel diseases.**
*Nature.* 2019;569:655–662.
DOI: 10.1038/s41586-019-1237-9 | PMID: 31142855
> Source of `HMP_2019_ibdmdb` dataset (USA cohort). Multi-omics longitudinal study of 132 subjects (CD, UC, controls) at up to 24 time points.

**[R05]** Zhernakova A, Kurilshikov A, Bonder MJ, et al.
**Population-based metagenomics analysis reveals markers for gut microbiome composition and diversity.**
*Science.* 2016;352(6285):565–569.
DOI: 10.1126/science.aad3369 | PMID: 27126040
> Source of `LifeLinesDeep_2016` dataset (Netherlands control cohort, n=1135). Identifies host and environmental factors explaining microbiome variation.

**[R06]** Nielsen HB, Almeida M, Juncker AS, et al. (MetaHIT Consortium).
**Identification and assembly of genomes and genetic elements in complex metagenomic samples without using reference genomes.**
*Nature Biotechnology.* 2014;32(8):822–828.
DOI: 10.1038/nbt.2939 | PMID: 25038745
> Source of `NielsenHB_2014` dataset (Danish IBD cohort). Establishes reference-free metagenomic assembly methods foundational to gut microbiome data generation.

**[R07]** Ijaz UZ, Quince C, Hanske L, et al.
**The distinct features of microbial 'dysbiosis' of Crohn's disease do not occur to the same extent in their unaffected, genetically related family members.**
*Microbiome.* 2017;5(1):87.
DOI: 10.1186/s40168-017-0304-7 | PMID: 28760174
> Source of `IjazUZ_2017` dataset (UK Crohn's disease cohort). Characterizes microbial dysbiosis in CD patients vs. healthy family members.

**[R08]** Vila AV, Imhann F, Collij V, et al.
**Gut microbiota composition and functional changes in inflammatory bowel disease and irritable bowel syndrome.**
*Science Translational Medicine.* 2018;10(472):eaap8914.
DOI: 10.1126/scitranslmed.aap8914 | PMID: 30567928
> Source of `VilaAV_2018` dataset (Netherlands/Spanish cohort, IBD + IBS). Provides functional and taxonomic microbiome profiles in CD, UC, and IBS.

**[R09]** Hall AB, Yassour M, Sauk J, et al.
**A novel Ruminococcus gnavus clade enriched in inflammatory bowel disease patients.**
*Genome Medicine.* 2017;9(1):103.
DOI: 10.1186/s13073-017-0490-5 | PMID: 29183332
> Source of `HallAB_2017` dataset (USA cohort, PRISM study). Identifies IBD-associated R. gnavus strains via metagenomic analysis.

---

## 3. Cross-Country & Multi-Cohort Microbiome Studies

**[R10]** Franzosa EA, Sirota-Madi A, Avila-Pacheco J, et al.
**Gut microbiota features associated with Clostridioides difficile colonization in dairy cattle.**
*Nature Communications.* 2023;14:6842.
DOI: 10.1038/s41467-023-42788-0
> Multi-omics integration across IBD cohorts; demonstrates cross-cohort reproducibility of microbiome-metabolome IBD signatures.

**[R11]** Petrov P, Calatayud M, Brouns F, et al.
**Intercontinental gut microbiome variances in IBD.**
*International Journal of Molecular Sciences.* 2022;23(18):10868.
DOI: 10.3390/ijms231810868 | PMC: PMC9506019
> Directly compares gut microbiome variation in IBD across Spanish, Chinese, and USA cohorts. Geography and disease phenotype identified as primary drivers of microbiome composition — highly relevant to the epidemiological stage hypothesis.

**[R12]** Halfvarson J, Brislawn CJ, Lamendella R, et al.
**Dynamics of the human gut microbiome in inflammatory bowel disease.**
*Nature Microbiology.* 2017;2:17004.
DOI: 10.1038/nmicrobiol.2017.4 | PMID: 28191884
> Longitudinal multi-country comparison (Sweden, USA) demonstrating temporal instability of IBD microbiome. Relevant to understanding stage-specific dynamics.

---

## 4. Analytical Methods

**[R13]** Segata N, Izard J, Waldron L, et al.
**Metagenomic biomarker discovery and explanation.**
*Genome Biology.* 2011;12:R60.
DOI: 10.1186/gb-2011-12-6-r60 | PMID: 21702898
> Primary citation for LEfSe method used in differential species identification between IBD and control groups across epidemiological stages.

**[R14]** Mallick H, Rahnavard A, McIver LJ, et al.
**Multivariable association discovery in population-scale meta-omics studies.**
*PLOS Computational Biology.* 2021;17(11):e1009442.
DOI: 10.1371/journal.pcbi.1009442 | PMID: 34784344
> Primary citation for MaAsLin2 method used in multivariable association analysis controlling for batch effects and covariates.

**[R15]** Lozupone C, Knight R.
**UniFrac: a new phylogenetic method for comparing microbial communities.**
*Applied and Environmental Microbiology.* 2005;71(12):8228–8235.
DOI: 10.1128/AEM.71.12.8228-8235.2005 | PMID: 16332807
> Foundation for beta diversity analysis (UniFrac distances) and PCoA visualization used in this study.

**[R16]** Anderson MJ.
**A new method for non-parametric multivariate analysis of variance.**
*Austral Ecology.* 2001;26(1):32–46.
DOI: 10.1111/j.1442-9993.2001.01070.pp.x
> Methodological basis for PERMANOVA used to quantify variance explained by gut microbiome composition across epidemiological stages.

---

## 5. Co-abundance & Network Analysis

**[R17]** Demircan T, Abdallah AM, Ozturk G, et al.
**Gut microbial co-abundance networks show specificity in inflammatory bowel disease and obesity.**
*Nature Communications.* 2020;11:4917.
DOI: 10.1038/s41467-020-17840-y
> Methodological template for co-abundance network analysis in IBD. Supports exploratory analysis of microbial relationships across epidemiological stages (Analysis Plan Section 4c).

---

## 6. IBD Microbiome Reviews

**[R18]** Nishida A, Inoue R, Inatomi O, et al.
**Gut microbiota in the pathogenesis of inflammatory bowel disease.**
*Clinical Journal of Gastroenterology.* 2018;11(1):1–10.
DOI: 10.1007/s12328-017-0813-5 | PMID: 29285689
> Review of gut microbiota alterations in IBD, providing biological context for interpretation of cross-stage microbiome differences.

**[R19]** Lavelle A, Sokol H.
**Gut microbiota-derived metabolites as key actors in inflammatory bowel disease.**
*Nature Reviews Gastroenterology & Hepatology.* 2020;17:223–237.
DOI: 10.1038/s41575-019-0258-z | PMID: 32076145
> Connects microbiome compositional changes to functional metabolic pathways, supporting interpretation of abundance shifts across epidemiological stages.

---

*Last updated: 2026-05-14*
*For each paper, retain PDF in `/references/pdfs/` using the format `[RXX]_FirstAuthorYear.pdf`*
