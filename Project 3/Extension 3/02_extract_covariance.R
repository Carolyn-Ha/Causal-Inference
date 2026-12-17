
# ============================================================
# 02_extract_covariance.R
# Milkman et al. (2021)
# Extract treatment effects and covariance matrix
# ============================================================

# STEP 1: Access the regression model already loaded in Positron

if (!exists("main_reg")) {
  stop("main_reg not found. Load the original .RData file first.")
}

fit <- main_reg

if (is.null(fit$clustervcv)) {
  stop("main_reg does not contain a cluster-robust covariance matrix.")
}

# STEP 2: Extract all regression coefficients and covariance matrix

# Convert coefficient matrix to a named vector
coef_matrix <- coef(fit)

all_b <- as.numeric(coef_matrix)
names(all_b) <- rownames(coef_matrix)
V <- as.matrix(fit$clustervcv)

if (nrow(V) != ncol(V)) {
  stop("Covariance matrix is not square.")
}

# Handle any coefficients omitted due to missing values
valid <- !is.na(all_b)

if (nrow(V) == length(all_b)) {
  V <- V[valid, valid, drop = FALSE]
  b <- all_b[valid]
} else if (nrow(V) == sum(valid)) {
  b <- all_b[valid]
} else {
  stop("Unexpected coefficient/covariance dimensions.")
}

if (is.null(names(b))) {
  stop("Regression coefficients have no names.")
}

dimnames(V) <- list(names(b), names(b))

# STEP 3: Identify the 53 intervention-effect coefficients

keep <- grepl(":intervention$", names(b))

cat("Number of intervention coefficients:", sum(keep), "\n")

if (sum(keep) != 53) {
  print(names(b)[keep])
  stop("Expected 53 intervention coefficients. Check naming.")
}

# Extract coefficients and covariance matrix
beta <- b[keep]
Sigma <- V[keep, keep, drop = FALSE]

# STEP 4: Validate covariance matrix

if (any(!is.finite(Sigma))) {
  stop("Covariance matrix contains non-finite values.")
}

if (max(abs(Sigma - t(Sigma))) > 1e-7) {
  stop("Covariance matrix is not symmetric.")
}

# STEP 5: Create treatment-effect results table

results <- data.frame(
  term = names(beta),
  intervention = sub(
    ":intervention$", "",
    sub("^final_label", "", names(beta))
  ),
  beta_hat = as.numeric(beta),
  se = sqrt(diag(Sigma)),
  stringsAsFactors = FALSE
)

# Calculate approximate two-sided normal p-values
results$p_value <- 2 * pnorm(
  -abs(results$beta_hat / results$se)
)

# Calculate original ranking
results$rank_original <- rank(
  -results$beta_hat,
  ties.method = "min"
)

# STEP 6: Export results

write.csv(
  results,
  "milkman_exact_treatment_effects.csv",
  row.names = FALSE
)

write.csv(
  Sigma,
  "milkman_treatment_covariance_53x53.csv",
  row.names = TRUE
)

saveRDS(
  list(beta = beta, Sigma = Sigma),
  "milkman_beta_covariance.rds"
)

# STEP 7: Print checks

cat("\n----------------------------------\n")
cat("EXTRACTION COMPLETE\n")
cat("----------------------------------\n")

cat("\nNumber of interventions:", length(beta), "\n")
cat("Covariance matrix dimensions:", dim(Sigma), "\n")

cat("\nFirst five treatment effects:\n")
print(head(results, 5))

cat("\nCovariance matrix symmetry check:\n")
print(isSymmetric(Sigma))

cat("\nRange of correlations between treatment estimates:\n")
R <- cov2cor(Sigma)
print(range(R[row(R) != col(R)]))

cat("\nFiles saved in:\n")
print(normalizePath(getwd()))

