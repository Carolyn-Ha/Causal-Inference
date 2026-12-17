
# ============================================================
# Milkman et al. (2021) - Extension 3, Step 1
# Multiple-testing corrections using original regression output
#
# Procedures:
#   1. Unadjusted
#   2. Bonferroni (FWER)
#   3. Holm (FWER)
#   4. Benjamini-Hochberg (FDR)
#   5. Benjamini-Yekutieli (FDR, arbitrary dependence)
# ============================================================

# STEP 1: Load full-precision treatment-effect estimates

input <- "milkman_exact_treatment_effects.csv"

if (!file.exists(input)) {
  stop("CSV not found in working directory: ", getwd())
}

d <- read.csv(input, stringsAsFactors = FALSE)

# Check data
stopifnot(
  nrow(d) == 53,
  !anyDuplicated(d$term),
  all(is.finite(d$beta_hat)),
  all(is.finite(d$se)),
  all(d$se > 0)
)

# STEP 2: Calculate p-values

# Two-sided normal approximation using full-precision
# regression coefficients and cluster-robust standard errors.

d$p_value <- 2 * pnorm(-abs(d$beta_hat / d$se))

# STEP 3: Apply multiple-testing corrections

# Family: 53 treatment-versus-placebo hypotheses

# FWER control under arbitrary dependence
d$p_bonferroni <- p.adjust(
  d$p_value,
  method = "bonferroni"
)

d$p_holm <- p.adjust(
  d$p_value,
  method = "holm"
)

# FDR control under independence or suitable positive dependence
d$p_BH <- p.adjust(
  d$p_value,
  method = "BH"
)

# FDR control under arbitrary dependence
d$p_BY <- p.adjust(
  d$p_value,
  method = "BY"
)

# STEP 4: Identify significant interventions

alpha <- 0.05

d$significant_unadjusted <- d$p_value < alpha

d$significant_bonferroni <- d$p_bonferroni < alpha

d$significant_holm <- d$p_holm < alpha

d$significant_BH <- d$p_BH < alpha

d$significant_BY <- d$p_BY < alpha

# STEP 5: Summarize results

summary <- data.frame(
  method = c(
    "Unadjusted",
    "Bonferroni",
    "Holm",
    "Benjamini-Hochberg",
    "Benjamini-Yekutieli"
  ),
  error_control = c(
    "Individual test",
    "FWER",
    "FWER",
    "FDR",
    "FDR"
  ),
  n_significant = c(
    sum(d$significant_unadjusted),
    sum(d$significant_bonferroni),
    sum(d$significant_holm),
    sum(d$significant_BH),
    sum(d$significant_BY)
  )
)

cat("\nMULTIPLE-TESTING RESULTS\n")
print(summary, row.names = FALSE)

# STEP 6: Sort interventions by original effect ranking

d <- d[order(d$rank_original), ]

# STEP 7: Save results

write.csv(
  d,
  "step1_multiple_testing_final.csv",
  row.names = FALSE
)

write.csv(
  summary,
  "step1_significance_summary_final.csv",
  row.names = FALSE
)

cat("\nStep 1 complete.\n")
cat("Results saved in:", getwd(), "\n")
