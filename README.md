# Transcriptomic Meta-analysis of Liver Ischemia-Reperfusion Injury (IRI)

This repository contains the complete R pipeline for the systematic review and meta-analysis of standardized effect sizes (Hedges' *g*) of the human liver transcriptome in ischemia-reperfusion injury (IRI) during liver transplantation. 

The pipeline generates the consensus transcriptomic signature, performs functional enrichment (GSEA/ORA), evaluates inter-cohort heterogeneity, and implements the novel **"amplitude hypothesis"** calibration to identify a "stable core" of highly reproducible biomarkers.

## 📖 Overview

- **Study Design:** Systematic review and gene-level meta-analysis of paired human liver biopsies (cold storage baseline vs. post-reperfusion).
- **Cohorts Included (Main Analysis, H1):** 7 independent cohorts (94 paired biopsies), including `GSE112713`, `GSE113024`, `GSE12720`, `GSE151648`, `GSE15480`, `GSE283907`, and `GSE87487`.
- **Protocol Registration:** PROSPERO (CRD420261512820).

## 📂 Repository Structure

```text
├── 00_run_all.R             # Master script to run the entire pipeline end-to-end
├── config.R                 # Global parameters, paths, and environment settings
├── curated_samples.tsv      # Curated metadata for all samples (GSM IDs, pairings, timepoints)
├── data/                    # (User-provided) Directory for raw GEO datasets
│   ├── GSE112713/
│   ├── GSE12720/
│   └── ...
├── lib_effectsize.R         # Functions for Hedges' g, probe collapsing, consensus criteria
├── lib_enrich.R             # Helper functions for GSEA and ORA
├── lib_meta.R               # Wrapper for metafor (random-effects models)
├── series_rules.R           # Helper functions for GEO data loading and column matching
├── 01_qc_normalize.r        # Step 1: Data loading, normalization (TMM, VST, Quantile), QC
├── 02_de_per_series.r       # Step 2: Within-cohort differential expression (limma, DESeq2)
├── 03_effect_sizes.r        # Step 3: Convert t-statistics to Hedges' g
├── 04_meta_analysis.r       # Step 4: Meta-analysis (REML) and consensus signature
├── 05_sensitivity.r         # Step 5: Sensitivity analyses (LOO, FE, Knapp-Hartung, etc.)
├── 06_enrichment.r          # Step 6: GSEA on pooled effect, ORA, GSEA on I²
├── 07_publication_bias.r    # Step 7: Bibliometric publication bias analysis
├── 08_amplitude.r           # Step 8: Amplitude hypothesis (c_s calculation, calibration)
├── 08_amplitude_genes.r     # Step 9: Gene-level distribution relative to amplitude effect
├── 09_prisma_diagramm.r     # Step 10: Generates the PRISMA flow diagram (optional)
├── 10_ora_components.r      # Step 11: ORA of the stable core genes (I² < 10%)
├── 11_metaqc_iqc.r          # Step 12: IQC-like consistency of gene-specific effects
├── 12_metaqc_eqc.r          # Step 13: EQC-like functional consistency (Hallmark NES)
└── results/                 # (Generated) Output directory for tables and figures
```
## ⚙️ Requirements & Dependencies

The pipeline was developed and tested on R version 4.2.0 or higher.

You will need to install the following packages. You can install the CRAN packages using:
```r

    install.packages(c(
      "metafor", "limma", "edgeR", "GEOquery", "data.table", 
      "fgsea", "msigdbr", "ggplot2", "dplyr", "tidyr", 
      "pheatmap", "rentrez", "readxl", "gridExtra", "patchwork"
    ))
```

And the Bioconductor packages using:
```R

    if (!require("BiocManager", quietly = TRUE))
        install.packages("BiocManager")

    BiocManager::install(c("DESeq2", "org.Hs.eg.db", "AnnotationDbi"))
```

## 💾 Data Preparation

To reproduce the analysis, you must download the raw transcriptomic data from NCBI GEO.
Create a folder named data/ in the project root.
Inside data/, create subfolders named exactly as the GSE accession (e.g., data/GSE151648, data/GSE12720).
Download the _series_matrix.txt or supplementary count/FPKM matrices from GEO and place them into the respective subfolders.
Ensure the curated_samples.tsv file is placed in the root directory (it is already provided in this repository).

## 🚀 How to Run

Open R or RStudio.
Set the working directory to the project root:
```R

    setwd("path/to/your/project")
```
Run the master script. It will automatically create the results/ folder, execute the analysis in the correct order, and save all outputs.
```R

    source("00_run_all.R")
```

## 📝 Citation

If you use this code or the derived results in your research, please cite our paper:

```
Ischenko RV, Antonuk OS, Filimonov DA, et al. Systematic Review and Meta-analysis Reveal Conserved and Cohort-Dependent Transcriptomic Responses to Ischemia–Reperfusion Injury in Liver Transplantation. (Journal Name). 202X; Volume(Issue):Pages.
```
