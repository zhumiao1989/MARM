# MARM project (CNV + Microbiome)

This repository packages the modeling workflow (`workflow/mutil_model_final_v1.R`) and the reporting notebook (`workflow/result_readme.Rmd`) into a **reproducible, GitHub-ready** R project.

## Abstract (short)

Bronchoalveolar lavage fluid (BALF) metagenomic sequencing data contain both microbial and host-derived signals, making robust host feature extraction challenging in a complex, admixed background. **MARM** is a malignancy risk prediction approach centered on host-derived **copy number variation (CNV)**. It constructs window-level CNV features via genome-wide windowed coverage quantification, normalization and bias correction, reference baseline construction, and PCA-based denoising. A pseudo-label extension strategy is used to incorporate weakly labeled samples through high-confidence screening. We systematically evaluate XGBoost, Random Forest, and generalized linear models (GLM) using CNV features, microbial features, and combined features. Overall, CNV-based models are more stable and informative than microbial-feature models, and combined modeling does not provide a consistent additional benefit under the current feature construction strategy. Among the evaluated classifiers, XGBoost shows the best compatibility with window-level CNV features.

## Project layout

- `data/`: input data (**do not commit to GitHub**)
  - `final_list.RData`: serialized `final_list` object (includes `sample_info / microbe_wide / cnv_wide`)
- `R/`: reusable functions (data prep, training, evaluation, export)
- `scripts/`: runnable entry points
  - `01_run_models.R`: run repeated experiments and write outputs to `results/`
  - `02_render_report.R`: render `analysis/report.Rmd` into `results/`
- `analysis/`: report source (R Markdown)
- `results/`: all outputs (**do not commit to GitHub**, generated locally)

## Quick start

1. Prepare data

- Copy `final_list.RData` to `data/final_list.RData`

2. Install dependencies (recommended: `renv`)

```r
install.packages(c("renv"))
renv::init(bare = TRUE)
renv::install(c(
  "caret","randomForest","xgboost","pROC",
  "ggplot2","dplyr","tidyr","gridExtra",
  "rmarkdown","knitr","ggsci","ggpubr","tableone",
  "cowplot","showtext","readr"
))
renv::snapshot()
```

3. Run modeling and generate the report

From the project root (`MARM_project/`), run:

```bash
Rscript scripts/01_run_models.R
Rscript scripts/02_render_report.R
```

Outputs (generated locally):

- `results/multimodal_all_methods.rds`: models and ROC objects (used by the report)
- `results/multimodal_results_all_methods.csv`: per-iteration metrics
- `results/multimodal_summary_detailed.csv`: method-level summary
- `results/report/report.html`: final HTML report

## Notes for publishing on GitHub

- **Do not commit**: `data/`, `results/`, `.Rhistory`, `.Rproj.user/`, `renv/library/`
- Recommended to commit: source code, `renv.lock`, `README.md`, `LICENSE`

