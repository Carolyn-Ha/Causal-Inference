# Milkman et al. (2021): Statistical Extension

## Overview

This repository contains the R code for a statistical extension of Milkman et al. (2021), *Megastudies Improve the Impact of Applied Behavioural Science*. The analysis uses treatment-effect estimates for 53 interventions and their estimated joint covariance matrix from the original study. It examines multiple-testing corrections, hierarchical Bayesian shrinkage and ranking uncertainty, and the performance of different estimators and intervention-selection rules in simulations.

The main analyses are:

- Adjusting the 53 treatment-versus-placebo tests using Bonferroni, Holm, Benjamini–Hochberg (BH), and Benjamini–Yekutieli (BY).
- Fitting empirical Bayes and full Bayesian normal hierarchical models to the reported treatment effects.
- Estimating posterior rankings, probabilities of being best, pairwise comparisons, and posterior decision metrics.
- Comparing raw estimates and normal, Student-t, variance-mixture, and two-mean mixture Bayesian estimates in simulated studies.
- Evaluating mean squared error (MSE), exact-winner accuracy, selection regret, sensitivity to treatment-effect heterogeneity and the best-arm gap, and alternative Bayesian selection rules.

## Software and inputs

All included analysis scripts use **base R**; the plotting scripts also use base R graphics (and the `grid` package bundled with R). No external R packages are required by these scripts.

**Required external input (not included in this GitHub repository):** `during_time_weekly_holdout_main.RData`, the original study's saved regression output. This file is larger than GitHub's 100 MB per-file limit and must be downloaded separately. It must create the R object `main_reg`, which contains the regression coefficients and cluster-robust covariance matrix (`main_reg$clustervcv`). This analysis begins with the authors' fitted regression results; it does not re-estimate the regression from individual participant records.

### Downloading the original regression data

1. Visit the authors' public Open Science Framework (OSF) repository: **https://osf.io/9av87/**. This is the data/code availability link cited by Milkman et al. (2021).
2. Browse the repository's files and find **`during_time_weekly_holdout_main.RData`** (look in the study's analysis or replication materials, including any subfolders). Download this file. The precise file-level download URL has not been verified here, so use the repository's file browser rather than assuming a direct link.
3. Place the downloaded `.RData` file in the **same folder as these R scripts** (`Project 3/Extension 3/` in this repository's layout). It remains on your local computer and is **not** committed to GitHub.
4. In R, set that folder as your working directory, load the file, and check its contents:

```r
setwd("/path/to/Causal-Inference/Project 3/Extension 3")
load("during_time_weekly_holdout_main.RData")
stopifnot(exists("main_reg"), !is.null(main_reg$clustervcv))
```

If the OSF repository's file organization or filename has changed, locate the equivalent saved *during-intervention regression output* and confirm that loading it provides `main_reg` and `main_reg$clustervcv`. Contact the study authors or repository maintainers if the required saved regression object is no longer available. A participant-level dataset by itself is **not** a drop-in replacement for this file.

The extraction script produces:

- `milkman_exact_treatment_effects.csv`: 53 estimates, standard errors, and associated information.
- `milkman_beta_covariance.rds`: named vector of 53 estimates and their 53 × 53 covariance matrix; the primary input to later scripts.
- `milkman_treatment_covariance_53x53.csv`: a readable copy of the covariance matrix.

Neither the original large `.RData` input nor any generated CSV, RDS, PNG, or checkpoint outputs are included in this GitHub submission. **Run the scripts to create these files**. Run all scripts from the **same working directory** (the directory containing the submitted scripts); each script reads and writes files by relative filename. Do not change the working directory between scripts.

## Required execution order (no generated outputs supplied)

**Prerequisite (before step 1):** Download `during_time_weekly_holdout_main.RData` from the original study materials as described above, save it locally beside the scripts, and run `load("during_time_weekly_holdout_main.RData")`. Confirm that the object `main_reg` exists. The scripts below must then be run in order because later scripts read files written by earlier ones.

| Order | Script | Main purpose |
|---|---|---|
| 1 | `02_extract_covariance.R` | Extract the treatment-effect vector and covariance matrix from the loaded `main_reg`. |
| 2 | `01_multiple_testing.R` | Apply unadjusted, Bonferroni, Holm, BH, and BY significance procedures; save adjusted p-values and counts. |
| 3 | `03_empirical_bayes.r` | Fit the covariance-aware empirical Bayes normal hierarchy; save shrunk estimates and ranks. |
| 4 | `05_full_bayes.r` | Fit the normal full Bayesian hierarchy; save posterior summaries and joint posterior draws. |
| 5 | `06_ranking_uncertainty.r` | Compute posterior probabilities of being best/top five, expected ranks, and posterior expected regret. |
| 6 | `14_stability_fix.r` | Fit Student-t and variance-mixture hierarchical priors to the real treatment-effect estimates and save diagnostics. |
| 7 | `19_500_reps.r` | Run the main 500-repetition-per-scenario comparison of raw regression and three hierarchical models. |
| 8 | `20_two_mean_mixture.r` | Fit the additional two-mean mixture prior to the **same simulated studies** as script 19; compare results. |
| 9 | `10b_corrected_sensitivity.r` | Run heterogeneity and best-arm-gap sensitivity experiments using the corrected empirical Bayes tie-breaking rule. |
| 10 | `11_decision_rule.r` | Compare selecting the largest posterior mean versus largest posterior probability of being best. |
| 11 | `21_real_data_diagnostics.r` | Calculate top-five pairwise posterior comparisons, expected regret, and near-optimal probabilities for the observed interventions. |
| 12 (optional) | `22_presentation_figures.r` | Generate presentation-style figures from the saved analysis outputs. |

Follow the table from top to bottom to generate every required intermediate output. In particular, `02_extract_covariance.R` produces the inputs for the rest of the project; `05_full_bayes.r` generates posterior draws needed by `06_ranking_uncertainty.r` and reused by `21_real_data_diagnostics.r`; `19_500_reps.r` must finish and write its intervention-level CSV before `20_two_mean_mixture.r` can run. The optional `22_presentation_figures.r` must run **last**, after scripts `14_stability_fix.r`, `19_500_reps.r`, `20_two_mean_mixture.r`, and `21_real_data_diagnostics.r`, because it reads their generated CSV outputs. The sensitivity and decision-rule scripts only need the extracted covariance data and can be run anytime after step 1; the listed sequence is a safe complete workflow.

### Example: running the project

Open R in the submission directory and run the scripts in the order above. For example:

```r
# Set this to your local clone folder containing the R scripts.
setwd("/path/to/Causal-Inference/Project 3/Extension 3")

# First download this original regression output from https://osf.io/9av87/
# and place it in the folder above. The data file is NOT in GitHub.
load("during_time_weekly_holdout_main.RData")
stopifnot(exists("main_reg"))

source("02_extract_covariance.R")
source("01_multiple_testing.R")
source("03_empirical_bayes.r")
source("05_full_bayes.r")
source("06_ranking_uncertainty.r")
source("14_stability_fix.r")
source("19_500_reps.r")
source("20_two_mean_mixture.r")
source("10b_corrected_sensitivity.r")
source("11_decision_rule.r")
source("21_real_data_diagnostics.r")
# source("22_presentation_figures.r")  # Optional
```

Replace the example working-directory path with the path on your machine. The `.RData` filename is the expected name of the **separately downloaded** input file; if it has a different filename, change the `load()` argument accordingly, and confirm that the required `main_reg` object exists. Scripts 19 and 20 perform many MCMC fits and can be computationally intensive. Both implement per-study checkpointing to allow compatible runs to resume. They save configuration/checkpoint files and diagnostic outputs in addition to their summary tables.

## Key generated results

| Analysis | Selected output files |
|---|---|
| Multiple testing | `step1_multiple_testing_final.csv`; `step1_significance_summary_final.csv` |
| Empirical Bayes | `empirical_bayes_results.csv`; `empirical_bayes_fit.rds` |
| Normal full Bayes | `full_bayes_treatment_results.csv`; `full_bayes_posterior_draws.rds`; `full_bayes_prior_sensitivity.csv` |
| Posterior rankings | `step3_ranking_uncertainty.csv`; `step3_original_vs_bayes_winner.csv` |
| Real-data robust priors | `step8_repaired_mcmc_student_t_treatments.csv`; `step8_repaired_mcmc_mixture_treatments.csv` |
| Main model simulations | `step9_robust_priors_500_summary.csv`; `step9_robust_priors_500_intervention_level.csv`; diagnostic and paired-comparison files |
| Two-mean mixture simulations | `step10_two_mean_mixture_500_summary.csv`; intervention-level and paired-comparison files |
| Heterogeneity/best-arm-gap sensitivity | `step4_corrected_extension_summary.csv`; `step4_corrected_extension_paired_comparisons.csv` |
| Decision-rule simulations | `step6_decision_rules_10k_5scenarios_summary.csv`; `step6_decision_rules_10k_5scenarios_paired.csv` |
| Pairwise/posterior decisions | `step11_real_data_pairwise_top5.csv`; `step11_real_data_posterior_decisions.csv` |
| Presentation figures (optional) | `presentation_figures/` |

The intervention-level CSV from script 19 is an **input dependency** of script 20; leave its generation enabled (`write_intervention_csv <- TRUE`). The scripts generally save CSV, RDS, and PNG files in the working directory. These results are **not distributed with the submitted code**, and the original `.RData` input must be downloaded separately as described above. They are created by running the preceding scripts in order; leave all generated files in the working directory until the workflow finishes.

## Reproducibility notes

- Simulation seeds and model settings are specified inside their respective scripts. Some posterior quantities are estimated by Monte Carlo sampling; small numerical differences may arise across runs or computing environments.
- The treatment-effect sampling distribution in the extensions uses the **original estimated covariance matrix**, treated as fixed. The analyses do not re-estimate the original study's regression model from individual-level participant data.
- At the empirical Bayes boundary (`tau = 0`), the corrected sensitivity scripts resolve selection ties using raw regression estimates. Earlier exploratory simulations without this explicit rule are not included.
- Student-t and variance-mixture model estimation uses repaired MCMC sampling and diagnostic checks. The main 500-study and two-mean-mixture simulations automatically refit selected flagged chains; review the generated diagnostic and unresolved-MCMC files when reproducing results.
- The two-mean mixture is evaluated in the **normal-truth and three-standout** simulation settings; it is **not fitted to the real Milkman dataset**.
- The normal hierarchical model uses the same 53-effect covariance in the posterior ranking and decision analyses, preserving dependence among estimated treatment effects.
- The `03_empirical_bayes.r` script also writes a **legacy four-method** multiple-testing summary (`multiple_testing_final_summary.csv`). For the report's final **five-method** counts, use `step1_significance_summary_final.csv` from `01_multiple_testing.R`, which includes BY.
- `21_real_data_diagnostics.r` additionally produces posterior predictive checks. These are supplementary outputs and are not necessary to interpret the report's main results.

## Reference

Milkman, K. L., et al. (2021). *Megastudies improve the impact of applied behavioural science*. **Nature**.
