# UC mitochondrial and senescence-related transcriptomic analysis

Analysis code, gene-set snapshots and aggregate numerical results for a multi-cohort ulcerative colitis (UC) transcriptomic study. This repository contains no manuscript, author contact details, raw expression matrices, participant-level records, cell-level records, or spot-level records.

## Contents

- `scripts/`: analysis scripts adapted from the working analysis by replacing machine-specific paths with `PROJECT_ROOT`.
- `aggregate_results/`: gene-, cohort-, comparison-, cell-type-group-, or tissue-section-level summaries selected by an explicit file whitelist.
- `gene_sets/`: the actual MitoCarta/HAGR candidate-set snapshots used by the analysis.
- `environment/`: package-version snapshots from the source analysis environment; these are not dependency lockfiles.
- `INPUTS.csv`: public data accessions, source pages and required local input paths.
- `RELEASE_MANIFEST.csv`: file hashes and source/transformation provenance.
- `figures/`, when present: separately prepared figure-generation materials.

The main analysis contains three discovery cohorts (199 UC and 56 controls), three external cohorts, two single-cell datasets and four spatial sections. GSE75214 includes 11 colonic and 11 ileal controls in the main analysis. The corrected sensitivity analysis retains only the 11 colonic controls from that cohort.

## Set up a separate local analysis directory

Use R 4.6.1 with the packages listed in `environment/R_packages.csv`. Python processing requires `numpy`, `pandas` and `scipy`; source-environment versions are recorded in `environment/Python_packages.csv`. Install the Bioconductor annotation packages used in the scripts, including `hgu133plus2.db`, `hugene10sttranscriptcluster.db` and `org.Hs.eg.db`.

Run commands from this repository root. Keep all downloaded and locally generated individual-level data in a separate directory.

PowerShell example:

```powershell
$env:PROJECT_ROOT = 'D:/analysis/uc-mitochondrial-senescence-data'
Rscript scripts/prepare_project.R
```

POSIX-shell example:

```bash
export PROJECT_ROOT=/path/to/uc-mitochondrial-senescence-data
Rscript scripts/prepare_project.R
```

Download the files listed in `INPUTS.csv` into the indicated paths below `PROJECT_ROOT`. GEO sample and series metadata provide the disease, tissue and inflammation annotations used by the scripts. The spatial inputs require extracted Space Ranger directories for B8, B13, B10 and C5.

`prepare_project.R` creates local folders and copies the bundled gene-set snapshots without replacing existing files. Candidate-set reconstruction with `02_build_candidate_gene_set.R` additionally requires `03_gene_sets/Human.MitoCarta3.0.xls`; it is optional when using the bundled snapshots.

## Analysis order

Execute the relevant scripts in this order; this release does not automatically download or run all datasets.

1. `00_preprocess_discovery.R`: select discovery samples, map probes, log-transform when needed, median-center each sample and filter genes by expression/variance.
2. `01_differential_expression_meta.R`: cohort-level limma and REML meta-analysis, using named standard-error inputs.
3. `02b_candidate_meta_summary.R` and `02c_platform_detectability.R`: candidate-set accounting. The optional `02_build_candidate_gene_set.R` reconstructs the intersection from the pinned input lists/workbook.
4. `03_stability_selection.R`, then `03b_cohort_direction_consistency.R`: 1,000 cohort-by-group-stratified bootstrap samples and the revised cohort-direction criterion.
5. `06_legacy_me2_transfer_coefficients.R`, `07_prepare_rnaseq_validation.R`, `08_prepare_microarray_validation.R`: prepare external cohort summaries and locally retained standardized sample scores. The step-06 ME2 coefficients belong to the earlier ridge model and are intermediate inputs; the final comparison is fitted in step 31.
6. `31_fixed_pair_comparison.R`, `32_cox5b_external_metrics.R`: ordinary-logistic MTHFD2+ME2 and MTHFD2+COX5B comparisons and COX5B-pair external metrics.
7. `14_colon_sensitivity_corrected.R`: repeat the colon-only sensitivity analysis with the corrected `sei` argument; output is `05_results/14_sensitivity_colon_corrected/`.
8. `09_immune_cell_analysis.R`; `10_epithelial_pseudobulk.py` followed by `10b_epithelial_pseudobulk_tests.R`; optional `24_immune_cell_umap.R`: single-cell-derived summaries.
9. `11_functional_annotation.R` retains the original GO/KEGG/STRING analysis. `11b_complete_functional.R` adds Reactome v98, exports all tested GO/KEGG/Reactome terms, and audits the preserved STRING response. Run `Rscript scripts/11b_complete_functional.R <output_directory> gene_sets/functional_annotations aggregate_results` to reproduce this completed functional analysis from the bundled annotation snapshots. Details are in `aggregate_results/functional_completion/README.md`.
10. `36_spatial_aggregate_analysis.R`: four-section spatial expression summaries. Publication figure scripts, when present, are in `figures/`.

For example, after required input files are in place:

```powershell
Rscript scripts/00_preprocess_discovery.R
Rscript scripts/01_differential_expression_meta.R
Rscript scripts/14_colon_sensitivity_corrected.R
```

The scripts create participant-, cell-, or spot-level intermediates only under the separate local `PROJECT_ROOT`. Those intermediates are not included in this release.

## Analysis details needed to interpret the outputs

The meta-analysis tests 7,971 genes shared after filtering and identifies 2,478 genes at Benjamini–Hochberg FDR < 0.05 and absolute meta log2 fold change > 0.5. The candidate snapshot contains 69 genes; 42 remain in the common filtered analysis matrix. The platform-detectability count refers to annotation before the expression/variance filters.

The initial stability script stores a bootstrap-selected-and-direction-matched frequency. The subsequent `03b` script defines cohort-direction consistency separately. The current strict consensus uses selection frequency ≥0.80 and cohort-direction consistency ≥0.90; ME2 and MTHFD2 satisfy those conditions. COX5B is evaluated in a separate fixed-pair comparison.

The `nested_AUC` field in the historical fixed-pair CSV denotes an optimism-corrected bootstrap AUC for a fixed gene combination. The script does not repeat feature selection in an outer nested validation loop. Empty `nested_low` and `nested_high` fields are inherited from a quantile-name indexing bug in the source script; this release does not invent intervals for them. Both fixed pairs use ordinary logistic regression in script 31. The aggregate results retain the original field names for traceability.

External models use discovery-fitted regression coefficients and gene-wise standardization within each external cohort. GSE193677 and GSE179285 retain one biopsy per participant, prioritizing inflamed UC tissue where available. Inflammation-stratified AUCs compare each UC tissue state with controls, not the two UC tissue states directly. The pair comparison was examined across external cohorts; those same results are not a separately untouched confirmation of pair-selection superiority.

The spatial score is standardized separately within each section; its section mean is consequently zero by construction. Spot-level tests are stored as descriptive calculations; section summaries remain available separately. The STRING score threshold in the source analysis is 0.4.

## Corrected colon-only sensitivity analysis

The original sensitivity script called `rma(yi, sei, ...)`, which assigns the second positional argument to `vi` (variance). The released corrected script calls `rma(yi = yi, sei = sei, ...)`.

The corrected analysis was executed on the original local data: 244 samples, 7,871 common genes, 2,829 differentially expressed genes and all ten original candidate differential genes retained. MTHFD2 has meta logFC 0.890296540001265, FDR 8.02477164530504e-06 and I² 88.0986434134794%. The original zero-heterogeneity statement is superseded.

The numerical warning and restricted-likelihood comparison tables document ten warning genes in the full meta-analysis; none is one of the ten candidate differential genes. The main and corrected candidate results are in `colon_corrected_ten_candidate_comparison.csv`.

## Execution and verification boundary

The source study had already produced the included aggregate results. During manuscript preparation, the corrected colon-only sensitivity analysis was rerun against real local data, the two revised logistic models were refitted to verify their coefficients, and selected counts and source-code behaviors were checked. The completed functional analysis was also executed on the fixed ten-gene set: GO BP and KEGG reproduced the original statistics, and Reactome identified four pathways at BH FDR < 0.05. During release preparation, copied R/Python code was syntax-checked, source and release hashes were recorded, and the public file list was scanned for excluded content. The complete pipeline was not rerun from fresh downloads in a clean environment. A syntax check and source hash do not establish end-to-end computational reproduction.

Only whitelisted aggregate output files were copied. There are no participant/cell/spot identifiers beyond the four public spatial-section labels, and no manuscript text is part of this repository. Raw inputs remain obtainable from the public sources linked in `INPUTS.csv`.
