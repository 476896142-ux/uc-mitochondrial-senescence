# Figure reproduction

`redraw_all_figures.R` generates Figures 1–6, Figures S1–S4, and the graphical abstract as 300-dpi PNG and PDF. `draw_diagrams.R` additionally writes editable English `.drawio` workflow and graphical-abstract files. All figure text is black or white. Display rounding leaves source values unchanged.

Set `PROJECT_ROOT` to your local analysis project with the original `02_data` and `05_results` directory structure. Set `FIGURE_OUTPUT_DIR` to the desired local export directory. Run, for example, in PowerShell:

```powershell
$env:PROJECT_ROOT = 'D:/your-analysis-project'
$env:FIGURE_OUTPUT_DIR = 'D:/your-local-figure-exports'
Rscript figures/redraw_all_figures.R
```

The five scripts under `source/` retain the input-preparation expressions from the original plotting scripts, with portable paths. They omit obsolete plots and all original data-writing blocks. Input values come from the existing analysis outputs; cohort PCA, curve summaries, the original 200-resample plotting distribution, and spatial normalization are reconstructed with the original expressions and seed. The 1,000 resamples reported for stability selection are a separate existing analysis.

Required CRAN packages: ggplot2, patchwork, dplyr, tidyr, scales, pROC, igraph, ggrepel, ragg, Matrix, png, jsonlite. Required Bioconductor packages: GEOquery, AnnotationDbi, hgu133plus2.db. Times New Roman is used in the delivered Windows exports; install that font or replace `font_family` and `dfont` locally.

Local inputs include preprocessed discovery matrices and phenotype files; meta-analysis and stability CSV; GO/KEGG/STRING aggregate CSV; external prediction files; tissue-state GEO series matrices and platform annotation; existing rectal UMAP coordinates and expression/composition summaries; the epithelial aggregate file; and the four GSE189184 Visium folders. Obtain the source datasets from GEO and generate the local inputs with the accompanying analysis scripts. No patient-, cell-, or spot-level data, H&E images, or mixed binary input bundle is distributed in this folder.

The corrected rendering preserves pROC threshold order using `geom_path`, includes both UC and control PCA points, labels the spatial score as a within-section z-score difference, and labels epithelial aggregates as aggregated normalized expression. Figure 4 decision curves summarize the sampled datasets. Figure 5 depicts MTHFD2/ME2 cellular context. Figure 6 maps MTHFD2/COX5B expression and their within-section z-score difference.
