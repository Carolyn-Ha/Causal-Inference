# ============================================================
# Milkman et al. (2021) - Extension 3, Step 4
# Corrected simulation: explicit EB tau=0 tie-breaking by raw estimate
# Uses the original regression covariance; base R only.
# ============================================================

set.seed(6167) # Original seed: comparable simulated studies

# ---- User settings ------------------------------------------
num_reps <- 300L          # Per grid point; increase to 500L for final figures
baseline <- 0.163         # Approximate pooled effect from real-data analysis
m0 <- 0
sd_mu <- 0.5
sd_tau <- 0.15           # Same full Bayes prior as 04_full_bayes.R
# Use the same integration grid as 04_full_bayes.R
tau_grid <- seq(0.0005, 0.5005, by = 0.001)

# ---- Load the covariance of the original 53 coefficients ----
obj <- readRDS("milkman_beta_covariance.rds")
S <- as.matrix(obj$Sigma)
K <- length(obj$beta)
stopifnot(K == 53L, identical(dim(S), c(K, K)),
          max(abs(S - t(S))) < 1e-8,
          all(is.finite(S)))

# Eigendecomposition lets us evaluate all Gaussian models quickly.
E <- eigen(S, symmetric = TRUE)
Q <- E$vectors
lam <- E$values
stopifnot(min(lam) > 0)
q_one <- as.vector(crossprod(Q, rep(1, K)))
U <- chol(S)

# ---- Precompute quantities needed for full Bayes ------------
G <- length(tau_grid)
tau2 <- tau_grid^2
Vgrid <- outer(lam, tau2, "+")     # K x G
invV <- 1 / Vgrid
logdetV <- colSums(log(Vgrid))
a_grid <- colSums(sweep(invV, 1, q_one^2, "*"))
prec_mu <- 1 / sd_mu^2 + a_grid
logdet_marg <- logdetV + log1p(sd_mu^2 * a_grid)
gain_grid <- sweep(invV, 2, tau2, "*")
logprior_tau <- -0.5 * (tau_grid / sd_tau)^2

# Full Bayesian posterior mean of 53 effects, marginalizing mu and tau.
# This is E[beta | estimated regression effects], NOT an MCMC estimate.
full_bayes_mean <- function(y) {
  q_y <- as.vector(crossprod(Q, y))
  q_r <- q_y - m0 * q_one

  h <- as.vector(crossprod(q_one * q_r, invV))
  quad <- as.vector(crossprod(q_r^2, invV)) - h^2 / prec_mu
  logw <- -0.5 * (logdet_marg + quad) + logprior_tau
  w <- exp(logw - max(logw))
  w <- w / sum(w)    # Uniformly spaced tau grid

  mu_grid <- (m0 / sd_mu^2 +
                as.vector(crossprod(q_one * q_y, invV))) / prec_mu

  # E(beta | y, tau) = mu_tau*1 + tau^2*(S+tau^2 I)^-1*(y-mu_tau*1)
  avg_gain <- as.vector(gain_grid %*% w)
  avg_mu_remainder <- as.vector((1 - gain_grid) %*% (w * mu_grid))
  as.vector(Q %*% (avg_gain * q_y + avg_mu_remainder * q_one))
}

# Empirical Bayes: profile maximum likelihood for tau and GLS for mu.
empirical_bayes <- function(y) {
  q_y <- as.vector(crossprod(Q, y))

  profile_ll <- function(tau) {
    v <- lam + tau^2
    mu <- sum(q_one * q_y / v) / sum(q_one^2 / v)
    r <- q_y - mu * q_one
    -0.5 * (sum(log(v)) + sum(r^2 / v))
  }

  opt <- optimize(function(t) -profile_ll(t), c(0, 0.5),
                  tol = 1e-7)
  # Include the boundary tau=0, important for equal-effect scenario.
  candidates <- c(0, opt$minimum, 0.5)
  tau <- candidates[which.max(vapply(candidates, profile_ll, numeric(1)))]
  v <- lam + tau^2
  mu <- sum(q_one * q_y / v) / sum(q_one^2 / v)
  gain <- tau^2 / v
  estimate <- as.vector(Q %*% (gain * q_y + (1 - gain) * mu * q_one))
  list(mean = estimate, tau = tau, mu = mu)
}


# ============================================================
# Step 4 extensions: (A) true-effect heterogeneity grid
#                    (B) single best-arm gap grid
#
# Reuses original covariance and both shrinkage estimators.
# Same 53-intervention setting; one fixed Sigma throughout.
# ============================================================

tau_values <- c(0, 0.01, 0.025, 0.05, 0.075, 0.10, 0.15, 0.20)
gap_values <- c(0.01, 0.02, 0.04, 0.06, 0.08, 0.10, 0.15, 0.20)
methods <- c("Raw regression", "EB (raw tie-break)", "Full Bayes")

# Store data in long format to make paired study comparisons possible.
records <- vector("list", 2L * num_reps * max(length(tau_values), length(gap_values)))
i <- 0L

run_one_study <- function(truth, study, experiment, parameter) {
  # Same simulated estimates for all methods: paired comparison.
  y <- truth + as.vector(rnorm(K) %*% U)
  eb <- empirical_bayes(y)
  fb <- full_bayes_mean(y)
  estimators <- list(y, eb$mean, fb)

  true_max <- max(truth)
  has_unique_winner <- sum(abs(truth - true_max) < 1e-12) == 1L

  do.call(rbind, lapply(seq_along(methods), function(j) {
    est <- estimators[[j]]
    # Explicit boundary rule for empirical Bayes; other methods unchanged.
    chosen <- if (j == 2L && eb$tau == 0) which.max(y) else which.max(est)
    data.frame(
      experiment = experiment,
      parameter = parameter,
      repetition = study,
      method = methods[j],
      selected_index = chosen,
      accuracy = if (has_unique_winner) as.numeric(chosen == which.max(truth)) else NA_real_,
      regret = true_max - truth[chosen],
      mse = mean((est - truth)^2),
      selected_bias = est[chosen] - truth[chosen],
      eb_tau = eb$tau,
      eb_boundary = (eb$tau == 0),
      stringsAsFactors = FALSE
    )
  }))
}

# A: draw a NEW true 53-vector for each study.
# At tau_true=0, all effects are equal; accuracy is undefined.
for (tau_true in tau_values) {
  cat("Heterogeneity grid: tau =", tau_true, "\n")
  for (s in seq_len(num_reps)) {
    truth <- rnorm(K, baseline, tau_true)
    i <- i + 1L
    records[[i]] <- run_one_study(truth, s, "Heterogeneity", tau_true)
  }
}

# B: 52 effects at baseline; one random intervention has baseline + gap.
# All other effects are equal, and there is one unique best treatment.
# Randomizing the winning INDEX across studies prevents results from
# depending on the original covariance ordering.
for (gap in gap_values) {
  cat("Best-arm gap grid: delta =", gap, "\n")
  for (s in seq_len(num_reps)) {
    truth <- rep(baseline, K)
    true_winner <- sample.int(K, 1L)
    truth[true_winner] <- baseline + gap
    i <- i + 1L
    records[[i]] <- run_one_study(truth, s, "Best-arm gap", gap)
  }
}

results <- do.call(rbind, records[seq_len(i)])
write.csv(results, "step4_corrected_extension_repetitions.csv", row.names = FALSE)

# Means and Monte Carlo standard errors across independent simulated studies
metric_names <- c("accuracy", "regret", "mse", "selected_bias")
group_keys <- interaction(results$experiment, results$parameter,
                          results$method, drop = TRUE)
groups <- split(results, group_keys)

summaries <- lapply(groups, function(z) {
  ans <- z[1, c("experiment", "parameter", "method")]
  ans$n_reps <- nrow(z)
  for (metric in metric_names) {
    x <- z[[metric]]
    valid <- !is.na(x)
    ans[[metric]] <- if (any(valid)) mean(x[valid]) else NA_real_
    ans[[paste0("se_", metric)]] <-
      if (sum(valid) > 1L) sd(x[valid]) / sqrt(sum(valid)) else NA_real_
  }
  ans
})

summary_table <- do.call(rbind, summaries)
summary_table <- summary_table[
  order(match(summary_table$experiment, c("Heterogeneity", "Best-arm gap")),
        summary_table$parameter,
        match(summary_table$method, methods)), ]
rownames(summary_table) <- NULL
write.csv(summary_table, "step4_corrected_extension_summary.csv", row.names = FALSE)

# Paired FULL BAYES minus RAW for accuracy, and RAW minus FULL BAYES
# for MSE/regret (positive = improvement with Full Bayes).
pairs <- split(results,
               interaction(results$experiment, results$parameter, drop = TRUE))

paired <- lapply(pairs, function(z) {
  raw <- z[z$method == "Raw regression", ]
  fb <- z[z$method == "Full Bayes", ]
  raw <- raw[order(raw$repetition), ]
  fb <- fb[order(fb$repetition), ]
  stopifnot(identical(raw$repetition, fb$repetition))
  diffs <- list(
    accuracy_gain = fb$accuracy - raw$accuracy,
    mse_reduction = raw$mse - fb$mse,
    regret_reduction = raw$regret - fb$regret
  )
  ans <- raw[1, c("experiment", "parameter")]
  for (metric in names(diffs)) {
    v <- diffs[[metric]]
    if (all(is.na(v))) {
      ans[[metric]] <- NA_real_
      ans[[paste0(metric, "_lower95")]] <- NA_real_
      ans[[paste0(metric, "_upper95")]] <- NA_real_
    } else {
      v <- v[!is.na(v)]
      m <- mean(v)
      se <- sd(v) / sqrt(length(v))
      ans[[metric]] <- m
      ans[[paste0(metric, "_lower95")]] <- m - 1.96 * se
      ans[[paste0(metric, "_upper95")]] <- m + 1.96 * se
    }
  }
  ans
})
paired_table <- do.call(rbind, paired)
paired_table <- paired_table[
  order(match(paired_table$experiment, c("Heterogeneity", "Best-arm gap")),
        paired_table$parameter), ]
rownames(paired_table) <- NULL
write.csv(paired_table, "step4_corrected_extension_paired_comparisons.csv", row.names = FALSE)

# Plot 3 performance metrics against each experiment parameter.
plot_experiment <- function(experiment, filename) {
  dat <- summary_table[summary_table$experiment == experiment, ]
  x_values <- sort(unique(dat$parameter))
  color <- c("gray35", "#287c74", "#aa6f33")
  line_type <- c(2, 1, 1)

  png(filename, width = 1600, height = 650, res = 150)
  op <- par(mfrow = c(1, 3), mar = c(5, 5, 3, 1))
  on.exit({par(op); dev.off()}, add = TRUE)

  for (metric in c("mse", "regret", "accuracy")) {
    ylabel <- switch(metric,
      mse = "Mean squared error",
      regret = "Mean selection regret",
      accuracy = "Probability of selecting true winner"
    )
    X <- lapply(methods, function(method) {
      z <- dat[dat$method == method, ]
      z <- z[match(x_values, z$parameter), ]
      z[[metric]]
    })
    ymax <- max(unlist(X), na.rm = TRUE)
    plot(range(x_values), c(0, ymax * 1.12 + 1e-9),
         type = "n",
         xlab = if (experiment == "Heterogeneity")
           "True between-intervention SD (tau)" else "Best-arm gap (delta)",
         ylab = ylabel,
         main = paste(experiment, "-", ylabel))
    for (j in seq_along(methods)) {
      lines(x_values, X[[j]], col = color[j], lwd = 2.5,
            lty = line_type[j], type = "b", pch = 15 + j)
    }
    legend("topright", legend = methods, col = color, lty = line_type,
           pch = 16:18, lwd = 2, cex = 0.73, bty = "n")
  }
}

plot_experiment("Heterogeneity", "step4_corrected_heterogeneity_curves.png")
plot_experiment("Best-arm gap", "step4_corrected_best_arm_gap_curves.png")

cat("\nEXTENDED SIMULATIONS COMPLETE\n")
cat("Studies per grid point:", num_reps, "\n")
cat("Total simulated studies:", i, "\n")
cat("\nHeterogeneity results:\n")
print(subset(summary_table, experiment == "Heterogeneity",
             select = c(parameter, method, mse, regret, accuracy)),
      row.names = FALSE, digits = 4)
cat("\nBest-arm gap results:\n")
print(subset(summary_table, experiment == "Best-arm gap",
             select = c(parameter, method, mse, regret, accuracy)),
      row.names = FALSE, digits = 4)
cat("\nSaved CSVs and PNG figures under:", getwd(), "\n")
