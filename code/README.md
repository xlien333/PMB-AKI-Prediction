# R Scripts

## Required variables

- `AKI`
- `AUCss24`
- `ALB`
- `AGE`
- `Vasopressor`
- `eGFR`

## Reference environment

- R 4.4.2 (UCRT)
- Windows (64-bit)

## R packages

| Package | Version |
| --- | --- |
| `broom` | 1.0.13 |
| `CalibrationCurves` | 3.1.0 |
| `data.table` | 1.18.2.1 |
| `dplyr` | 1.2.0 |
| `future` | 1.69.0 |
| `future.apply` | 1.20.1 |
| `ggplot2` | 4.0.3 |
| `graphics` | 4.4.2 |
| `grDevices` | 4.4.2 |
| `grid` | 4.4.2 |
| `gridGraphics` | 0.5-1 |
| `kernlab` | 0.9-33 |
| `kernelshap` | 0.9.1 |
| `kknn` | 1.4.1 |
| `lgr` | 0.5.2 |
| `mlr3` | 1.6.0 |
| `mlr3extralearners` | 1.5.2 |
| `mlr3learners` | 0.14.0 |
| `mlr3measures` | 1.3.0 |
| `mlr3pipelines` | 0.11.0 |
| `mlr3tuning` | 1.6.0 |
| `nnet` | 7.3-20 |
| `paradox` | 1.0.1 |
| `patchwork` | 1.3.2 |
| `pROC` | 1.19.0.1 |
| `progressr` | 0.18.0 |
| `purrr` | 1.2.1 |
| `ranger` | 0.18.0 |
| `readr` | 2.1.6 |
| `rmda` | 1.6 |
| `rsample` | 1.3.2 |
| `scales` | 1.4.0 |
| `shapviz` | 0.10.3 |
| `stats` | 4.4.2 |
| `tibble` | 3.3.1 |
| `tidyr` | 1.3.2 |
| `utils` | 4.4.2 |
| `xgboost` | 3.2.0.1 |
| `yardstick` | 1.4.0 |

## Scripts

| Script | Purpose |
| --- | --- |
| `00_prepare.R` | Prepares the input data. |
| `01_LR.R` | Runs logistic regression. |
| `02_SVM.R` | Runs the support vector machine model. |
| `03_KNN.R` | Runs the k-nearest neighbours model. |
| `04_RF.R` | Runs the random forest model. |
| `05_XGB.R` | Runs the XGBoost model. |
| `06_MLP.R` | Runs the multilayer perceptron model. |
| `07_summary.R` | Summarises the model outputs. |
