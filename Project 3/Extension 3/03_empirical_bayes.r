# ============================================================
# Milkman et al. (2021) - Extension 3
# Covariance-aware empirical Bayes shrinkage
# Run in Positron with both input files in the project folder.
# ============================================================

csv_path <- "milkman_exact_treatment_effects.csv"
rds_path <- "milkman_beta_covariance.rds"
if (!file.exists(csv_path) || !file.exists(rds_path)) {
  stop("Missing input file. Set the working directory to the folder containing both input files. Current directory: ", getwd())
}

results <- read.csv(csv_path, stringsAsFactors = FALSE)
obj <- readRDS(rds_path)
beta <- obj$beta
Sigma <- as.matrix(obj$Sigma)

# Validate and align inputs by exact coefficient term (not published rank).
stopifnot(length(beta) == 53L, all(dim(Sigma) == c(53L, 53L)))
if (is.null(names(beta))) stop("Saved beta vector must have term names.")
if (!all(results$term %in% names(beta))) stop("CSV terms do not match saved beta names.")
if (anyDuplicated(results$term)) stop("Duplicate coefficient names in CSV.")
if (is.null(rownames(Sigma)) || is.null(colnames(Sigma))) {
  stop("Covariance matrix must have row and column names.")
}
term <- results$term
b <- as.numeric(beta[term])
S <- Sigma[term, term, drop = FALSE]
if (!isTRUE(all.equal(unname(b), results$beta_hat, tolerance = 1e-7))) {
  stop("The CSV beta estimates do not match the .rds estimates.")
}
if (!isTRUE(all.equal(S, t(S), tolerance = 1e-8))) stop("Sigma is not symmetric.")
# Compare standard errors numerically, ignoring coefficient names
se_from_cov <- unname(sqrt(diag(S)))
se_from_csv <- as.numeric(results$se)

max_se_difference <- max(abs(se_from_cov - se_from_csv))

cat("Maximum SE difference:", max_se_difference, "\n")

if (!isTRUE(all.equal(
  se_from_cov,
  se_from_csv,
  tolerance = 1e-7
))) {
  stop("CSV standard errors differ from the covariance diagonal.")
}
if (min(eigen(S, symmetric = TRUE, only.values = TRUE)$values) < -1e-8) {
  stop("Covariance matrix is not positive semidefinite.")
}

# Full-precision multiple testing results
results$p_normal <- 2 * pnorm(-abs(b / sqrt(diag(S))))
results$p_bonferroni <- p.adjust(results$p_normal, "bonferroni")
results$p_holm <- p.adjust(results$p_normal, "holm")
results$p_bh <- p.adjust(results$p_normal, "BH")
results$rank_original <- rank(-b, ties.method = "first")

sig_counts <- data.frame(
  method = c("Unadjusted", "Bonferroni", "Holm", "BH"),
  significant_05 = c(sum(results$p_normal < 0.05),
                     sum(results$p_bonferroni < 0.05),
                     sum(results$p_holm < 0.05),
                     sum(results$p_bh < 0.05))
)
write.csv(sig_counts, "multiple_testing_final_summary.csv", row.names = FALSE)

# Marginal MLE for exchangeable normal prior:
#   beta_hat | beta ~ N(beta, Sigma)
#   beta_j ~ N(mu, tau^2), independently across interventions.
# Integrating out beta: beta_hat ~ N(mu * 1, Sigma + tau^2 * I).
# For a fixed tau^2, estimate mu by generalized least squares.
n <- length(b)
one <- rep(1, n)
profile_nll <- function(tau2, details = FALSE) {
  C <- S + diag(tau2, n)
  U <- chol(C)
  Cinv_b <- backsolve(U, forwardsolve(t(U), b))
  Cinv_one <- backsolve(U, forwardsolve(t(U), one))
  mu <- sum(one * Cinv_b) / sum(one * Cinv_one)
  residual <- b - mu
  Cinv_r <- backsolve(U, forwardsolve(t(U), residual))
  nll <- 0.5 * (2 * sum(log(diag(U))) + sum(residual * Cinv_r) + n * log(2*pi))
  if (details) return(list(mu = mu, tau2 = tau2, nll = nll, C = C, U = U))
  nll
}

# 1 (gym visit/week)^2 is an intentionally generous upper search bound.
fit <- optimize(profile_nll, interval = c(0, 1), tol = 1e-11)
boundary <- profile_nll(0)
if (boundary <= fit$objective) {
  tau2_hat <- 0
} else {
  tau2_hat <- fit$minimum
}
params <- profile_nll(tau2_hat, details = TRUE)
mu_hat <- params$mu

# Posterior conditional on empirical-Bayes hyperparameter estimates.
# posterior mean = mu + tau2 * (Sigma + tau2 I)^-1 (b - mu)
# posterior covariance = tau2 I - tau2^2 * (Sigma + tau2 I)^-1
Cinv <- chol2inv(params$U)
post_mean <- as.numeric(mu_hat + tau2_hat * (Cinv %*% (b - mu_hat)))
post_cov <- tau2_hat * diag(n) - tau2_hat^2 * Cinv
post_cov <- (post_cov + t(post_cov))/2

results$eb_effect <- post_mean
results$eb_se <- sqrt(pmax(0, diag(post_cov)))
results$rank_eb <- rank(-post_mean, ties.method = "first")
results$rank_change <- results$rank_eb - results$rank_original
results$shrinkage <- b - post_mean

write.csv(results, "empirical_bayes_results.csv", row.names = FALSE)
saveRDS(list(term = term, original_beta = b, Sigma = S,
             mu_hat = mu_hat, tau2_hat = tau2_hat,
             posterior_mean = post_mean, posterior_cov = post_cov),
        "empirical_bayes_fit.rds")

# Basic figure of estimates: published rank order, with shrunk estimates.
png("empirical_bayes_effects.png", width = 1200, height = 850, res = 140)
ord <- order(-b)
plot(seq_len(n), b[ord], pch = 16, col = "steelblue",
     xlab = "Original treatment-effect rank", ylab = "Extra weekly gym visits vs placebo",
     main = "Original and empirical Bayes treatment-effect estimates")
points(seq_len(n), post_mean[ord], pch = 17, col = "darkorange")
segments(seq_len(n), b[ord], seq_len(n), post_mean[ord], col = "gray65")
legend("topright", c("Original estimate", "EB posterior mean"),
       pch = c(16,17), col = c("steelblue","darkorange"), bty = "n")
dev.off()

cat("\nVALIDATION PASSED: 53 estimates and covariance matrix aligned by term.\n")
print(sig_counts, row.names = FALSE)
cat(sprintf("\nEmpirical Bayes mu = %.6f, tau = %.6f\n", mu_hat, sqrt(tau2_hat)))
cat("\nTop 10 interventions by original coefficient:\n")
print(results[order(results$rank_original)[1:10],
              c("intervention", "beta_hat", "eb_effect", "rank_original", "rank_eb")],
      row.names = FALSE)
cat("\nSaved: multiple_testing_final_summary.csv, empirical_bayes_results.csv, empirical_bayes_fit.rds, empirical_bayes_effects.png\n")
