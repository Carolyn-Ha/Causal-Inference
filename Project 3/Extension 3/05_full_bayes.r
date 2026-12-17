# ============================================================
# Milkman et al. (2021) - Extension 3
# 04_full_bayes.R: Full Bayesian hierarchical normal model
# Base R only. Works with the 53 coefficients and covariance matrix
# previously extracted from the authors' fitted regression.
# ============================================================

set.seed(6165)

# ---- Settings ------------------------------------------------
input_rds <- "milkman_beta_covariance.rds"
input_csv <- "milkman_exact_treatment_effects.csv"
eb_csv <- "empirical_bayes_results.csv"  # optional comparison

m0 <- 0             # Prior mean for mu
sd_mu <- 0.5        # mu ~ Normal(m0, sd_mu^2)
sd_tau <- 0.15      # tau ~ HalfNormal(sd_tau)
prior_sd_alternatives <- c(0.075, 0.30)
num_draws <- 20000L

tau_grid <- seq(0.0005, 0.3005, by = 0.001)

# ---- Read and align data -------------------------------------
obj <- readRDS(input_rds)
d <- read.csv(input_csv, stringsAsFactors = FALSE, check.names = FALSE)

b <- as.numeric(obj$beta)
term <- names(obj$beta)
S <- as.matrix(obj$Sigma)
n <- length(b)
one <- rep(1, n)
I <- diag(n)

stopifnot(n == 53L, length(term) == n, !anyDuplicated(term),
          identical(dim(S), c(n, n)), all(is.finite(S)),
          max(abs(S - t(S))) < 1e-8)
idx <- match(term, d$term)
stopifnot(!anyNA(idx))
d <- d[idx, , drop = FALSE]
stopifnot(max(abs(b - d$beta_hat)) < 1e-7,
          max(abs(sqrt(diag(S)) - d$se)) < 1e-7)
stopifnot(!inherits(try(chol(S), silent = TRUE), "try-error"))

# ---- Stable normal marginal likelihood -----------------------
# Integrating out beta and mu gives:
# b | tau ~ N(m0*1, S + tau^2*I + sd_mu^2*11')
# Conditional on tau and b, mu is Normal, and beta is MV Normal.
solve_chol <- function(U, x) {
  backsolve(U, forwardsolve(t(U), x))
}

log_marginal <- function(tau) {
  C <- S + tau^2 * I + sd_mu^2 * tcrossprod(one)
  U <- chol(C)
  r <- b - m0 * one
  -0.5 * (n * log(2*pi) + 2 * sum(log(diag(U))) +
          sum(r * solve_chol(U, r)))
}

loglik_grid <- vapply(tau_grid, log_marginal, numeric(1))

posterior_grid <- function(prior_scale) {
  # Half-normal density; constants cancel during normalization.
  lw <- loglik_grid - 0.5 * (tau_grid / prior_scale)^2
  w <- exp(lw - max(lw))
  w <- w / sum(w)             # Equal grid spacing
  cdf <- cumsum(w)
  quant <- function(p) tau_grid[which(cdf >= p)[1]]
  list(weights = w, mean = sum(w * tau_grid),
       median = quant(0.5), lower = quant(0.025),
       upper = quant(0.975),
       lower_edge = sum(w[seq_len(5)]),
       upper_edge = sum(tail(w, 5)))
}

main_post <- posterior_grid(sd_tau)

# Check that our chosen numerical grid captures posterior mass.
cat("Posterior mass near lower grid edge:", main_post$lower_edge, "\n")
cat("Posterior mass near upper grid edge:", main_post$upper_edge, "\n")
if (main_post$upper_edge > 0.001) {
  stop("Posterior mass near the upper grid edge is nonnegligible; expand tau_grid.")
}

sensitivity <- data.frame(
  prior_tau_sd = c(sd_tau, prior_sd_alternatives),
  tau_mean = NA_real_, tau_median = NA_real_,
  tau_lower95 = NA_real_, tau_upper95 = NA_real_
)
for (h in seq_len(nrow(sensitivity))) {
  g <- posterior_grid(sensitivity$prior_tau_sd[h])
  sensitivity$tau_mean[h] <- g$mean
  sensitivity$tau_median[h] <- g$median
  sensitivity$tau_lower95[h] <- g$lower
  sensitivity$tau_upper95[h] <- g$upper
}

# ---- Sample full posterior ----------------------------------
# Draw tau from numerical p(tau | b); then mu | tau,b;
# then beta | mu,tau,b, retaining all covariance information.
selected <- sample.int(length(tau_grid), num_draws,
                       replace = TRUE, prob = main_post$weights)
tau_draws <- tau_grid[selected]
mu_draws <- numeric(num_draws)
beta_draws <- matrix(NA_real_, nrow = num_draws, ncol = n,
                     dimnames = list(NULL, term))

for (g in sort(unique(selected))) {
  ii <- which(selected == g)
  tau <- tau_grid[g]
  A <- S + tau^2 * I
  U <- chol(A)

  Ainv_one <- solve_chol(U, one)
  Ainv_b <- solve_chol(U, b)
  v_mu <- 1 / (1 / sd_mu^2 + sum(Ainv_one))
  m_mu <- v_mu * (m0 / sd_mu^2 + sum(Ainv_b))

  mu_draws[ii] <- rnorm(length(ii), m_mu, sqrt(v_mu))

  # beta | mu,tau,b: multivariate normal
  # mean = mu*1 + tau^2 * A^-1(b-mu*1)
  # covariance = tau^2 I - tau^4 A^-1
  Ainv <- solve_chol(U, I)
  Vbeta <- tau^2 * I - tau^4 * Ainv
  Vbeta <- (Vbeta + t(Vbeta)) / 2
  U_beta <- chol(Vbeta)

  means <- matrix(mu_draws[ii], nrow = length(ii), ncol = n) +
    tau^2 * (matrix(Ainv_b, nrow = length(ii), ncol = n,
                     byrow = TRUE) -
             outer(mu_draws[ii], Ainv_one))

  noise <- matrix(rnorm(length(ii) * n), nrow = length(ii), ncol = n) %*% U_beta
  beta_draws[ii, ] <- means + noise
}

# ---- Treatment-effect posterior summaries --------------------
post_mean <- colMeans(beta_draws)
post_sd <- apply(beta_draws, 2, sd)
ci <- t(apply(beta_draws, 2, quantile, probs = c(0.025, 0.975)))

out <- data.frame(
  term = term,
  intervention = d$intervention,
  original_effect = b,
  original_se = d$se,
  full_bayes_mean = post_mean,
  full_bayes_sd = post_sd,
  credible_lower95 = ci[, 1],
  credible_upper95 = ci[, 2],
  original_rank = rank(-b, ties.method = "min"),
  full_bayes_rank = rank(-post_mean, ties.method = "min"),
  stringsAsFactors = FALSE
)

if (file.exists(eb_csv)) {
  eb <- read.csv(eb_csv, stringsAsFactors = FALSE)
  if (all(c("term", "eb_effect") %in% names(eb))) {
    k <- match(out$term, eb$term)
    if (all(!is.na(k))) out$eb_effect <- eb$eb_effect[k]
  }
}

out <- out[order(out$original_rank), ]

# ---- Save for Step 3 ----------------------------------------
write.csv(out, "full_bayes_treatment_results.csv", row.names = FALSE)
write.csv(sensitivity, "full_bayes_prior_sensitivity.csv", row.names = FALSE)
saveRDS(list(
  beta_draws = beta_draws,
  mu_draws = mu_draws,
  tau_draws = tau_draws,
  term = term,
  intervention = d$intervention,
  prior = list(m0 = m0, sd_mu = sd_mu, sd_tau = sd_tau),
  tau_grid = tau_grid,
  tau_weights = main_post$weights
), "full_bayes_posterior_draws.rds")

png("full_bayes_tau_posterior.png", width = 1000, height = 700, res = 140)
plot(tau_grid, main_post$weights / diff(tau_grid)[1], type = "l", lwd = 2,
     xlab = "Between-intervention SD (tau)",
     ylab = "Approximate posterior density",
     main = "Full Bayesian posterior for tau")
abline(v = main_post$mean, col = "red", lty = 2)
dev.off()

cat("\nFULL BAYES COMPLETE\n")
cat("Posterior mu mean:", mean(mu_draws), "\n")
cat("Posterior mu 95% interval:", quantile(mu_draws, c(.025,.975)), "\n")
cat("Posterior tau mean:", mean(tau_draws), "\n")
cat("Posterior tau 95% interval:", quantile(tau_draws, c(.025,.975)), "\n")
cat("\nPrior sensitivity for tau:\n")
print(sensitivity, row.names = FALSE)
cat("\nTop 10 by original estimate:\n")
print(out[1:10, c("intervention", "original_effect",
                  "full_bayes_mean", "original_rank",
                  "full_bayes_rank")], row.names = FALSE)
cat("\nSaved results in:", normalizePath(getwd()), "\n")
