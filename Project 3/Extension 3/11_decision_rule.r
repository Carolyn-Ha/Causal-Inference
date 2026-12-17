# ============================================================
# Milkman et al. (2021) - Extension 3, Step 6
# Decision-rule comparison: raw ranking vs two full Bayesian rules
# Five scenarios, including two near-tied standouts (0.320, 0.310).
# Uses the original regression covariance; base R only.
# ============================================================

# Simulation datasets and posterior sampling use separate RNG streams.
# Changing posterior_draws will NOT change the simulated datasets.
set.seed(6170)

# ---- User settings ------------------------------------------
num_reps <- 200L          # Simulated studies PER scenario (exploratory)
posterior_draws <- 10000L # Joint posterior draws PER study for probability-best
baseline <- 0.163         # Approximate pooled effect from real-data analysis
true_tau <- 0.05          # SD for the heterogeneous normal scenario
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

# ============================================================
# STEP 6 - Bayesian decision rules
# Compare highest posterior mean and highest posterior p(best)
# on THE SAME simulated datasets. Uses base R only.
# ============================================================

# Sample jointly from p(beta,mu,tau | y) without running MCMC.
# In the eigenbasis of S, beta | mu,tau,y has independent normals.
# This is equivalent to the posterior sampling scheme in Step 2B,
# but vectorized to avoid per-draw 53x53 Cholesky factorizations.
full_bayes_decisions <- function(y, n_draws = posterior_draws) {
  q_y <- as.vector(crossprod(Q, y))
  q_r <- q_y - m0 * q_one

  h <- as.vector(crossprod(q_one * q_r, invV))
  quad <- as.vector(crossprod(q_r^2, invV)) - h^2 / prec_mu
  logw <- -0.5 * (logdet_marg + quad) + logprior_tau
  w <- exp(logw - max(logw))
  w <- w / sum(w)

  mu_grid <- (m0 / sd_mu^2 +
    as.vector(crossprod(q_one * q_y, invV))) / prec_mu

  # Numerically integrated posterior mean: no MC noise in this rule.
  avg_gain <- as.vector(gain_grid %*% w)
  avg_mu_remainder <- as.vector((1 - gain_grid) %*% (w * mu_grid))
  posterior_mean <- as.vector(Q %*%
    (avg_gain * q_y + avg_mu_remainder * q_one))

  # Draw tau | y and mu | tau,y. Shared tau/mu across all 53 beta's
  # within each posterior draw preserves posterior dependence.
  tau_index <- sample.int(G, n_draws, replace = TRUE, prob = w)
  sample_tau2 <- tau2[tau_index]
  sample_mu <- rnorm(n_draws, mean = mu_grid[tau_index],
                     sd = sqrt(1 / prec_mu[tau_index]))

  # Conditional posterior mean in eigenbasis:
  # gain*q_y + (1-gain)*mu*q_one
  gain <- gain_grid[, tau_index, drop = FALSE]
  mean_eig <- sweep(gain, 1, q_y, '*') +
    sweep(1 - gain, 1, q_one, '*') *
    matrix(sample_mu, K, n_draws, byrow = TRUE)

  # Conditional covariance in eigenbasis has diagonal entries
  # tau^2*lambda/(lambda+tau^2).
  conditional_sd <- sqrt(sweep(invV[, tau_index, drop = FALSE],
                               2, sample_tau2, '*') *
                         matrix(lam, K, n_draws))
  noise <- matrix(rnorm(K * n_draws), K, n_draws)
  beta_samples <- Q %*% (mean_eig + conditional_sd * noise)

  # Unique max almost surely (tau grid starts at 0.0005, not zero).
  winning_index <- max.col(t(beta_samples), ties.method = "first")
  p_best <- tabulate(winning_index, nbins = K) / n_draws
  stopifnot(abs(sum(p_best) - 1) < 1e-12, all(is.finite(posterior_mean)))

  list(
    posterior_mean = posterior_mean,
    probability_best = p_best,
    pick_mean = which.max(posterior_mean),
    pick_pbest = which.max(p_best),
    max_grid_edge_weight = sum(tail(w, 5L))
  )
}

# Simulation settings. No effects are observed here: these are
# known-truth experiments using original regression covariance.
scenarios <- c("Normal heterogeneity (tau=0.05)",
               "One standout (gap=0.10)",
               "One standout (gap=0.20)",
               "Three standouts",
               "Two near-tied standouts")

make_truth <- function(scenario) {
  if (scenario == scenarios[1]) return(rnorm(K, baseline, true_tau))
  if (scenario == scenarios[2] || scenario == scenarios[3]) {
    gap <- if (scenario == scenarios[2]) 0.10 else 0.20
    truth <- rep(baseline, K)
    truth[sample.int(K, 1L)] <- baseline + gap
    return(truth)
  }
  if (scenario == scenarios[4]) {
    truth <- rep(baseline, K)
    winners <- sample.int(K, 3L, replace = FALSE)
    truth[winners] <- baseline + c(0.16, 0.12, 0.08)
    return(truth)
  }
  if (scenario == scenarios[5]) {
    # 51 ordinary interventions at 0.163; two standouts at
    # 0.320 and 0.310. Their true best-arm gap is only 0.010.
    truth <- rep(baseline, K)
    winners <- sample.int(K, 2L, replace = FALSE)
    truth[winners] <- c(0.320, 0.310)
    return(truth)
  }
  stop("Unknown scenario")
}

methods <- c("Raw regression",
             "Full Bayes: max posterior mean",
             "Full Bayes: max P(best)")
# Pre-generate every simulated study with its true effects and estimates.
# This keeps simulated study inputs fixed if posterior_draws is changed.
studies <- vector("list", length(scenarios) * num_reps)
study_number <- 0L
for (scenario in scenarios) {
  for (rep_id in seq_len(num_reps)) {
    truth <- make_truth(scenario)
    y <- truth + as.vector(rnorm(K) %*% U)
    study_number <- study_number + 1L
    studies[[study_number]] <- list(
      scenario = scenario, repetition = rep_id,
      truth = truth, y = y
    )
  }
}
# Independent random stream for full Bayes posterior draws.
set.seed(6171)

results <- vector("list", length(scenarios) * num_reps * length(methods))
selection_disagreements <- vector("list", length(scenarios) * num_reps)
row_id <- 0L
study_id <- 0L

for (study in studies) {
    scenario <- study$scenario
    rep_id <- study$repetition
    truth <- study$truth
    y <- study$y
    fb <- full_bayes_decisions(y)
    picks <- c(which.max(y), fb$pick_mean, fb$pick_pbest)
    true_winner <- which.max(truth)
    best_effect <- max(truth)

    study_id <- study_id + 1L
    selection_disagreements[[study_id]] <- data.frame(
      scenario = scenario, repetition = rep_id,
      mean_vs_pbest_disagree = as.integer(fb$pick_mean != fb$pick_pbest),
      pbest_of_mean_selection = fb$probability_best[fb$pick_mean],
      max_pbest = max(fb$probability_best),
      max_grid_edge_weight = fb$max_grid_edge_weight,
      stringsAsFactors = FALSE
    )

    for (j in seq_along(methods)) {
      selected <- picks[j]
      row_id <- row_id + 1L
      results[[row_id]] <- data.frame(
        scenario = scenario, repetition = rep_id,
        method = methods[j], selected_index = selected,
        selected_true_effect = truth[selected],
        selection_accuracy = as.integer(selected == true_winner),
        regret = best_effect - truth[selected],
        stringsAsFactors = FALSE
      )
    }
}

results <- do.call(rbind, results)
selection_disagreements <- do.call(rbind, selection_disagreements)
write.csv(results, "step6_decision_rules_10k_5scenarios_repetitions.csv", row.names = FALSE)
write.csv(selection_disagreements,
          "step6_decision_rules_10k_5scenarios_disagreements.csv", row.names = FALSE)

# Standard errors refer to variation across simulated studies,
# not the conditional posterior Monte Carlo error for P(best).
summary_rows <- lapply(
  split(results, interaction(results$scenario, results$method, drop = TRUE)),
  function(z) data.frame(
    scenario = z$scenario[1], method = z$method[1], n_reps = nrow(z),
    selection_accuracy = mean(z$selection_accuracy),
    se_accuracy = sd(z$selection_accuracy) / sqrt(nrow(z)),
    mean_regret = mean(z$regret),
    se_regret = sd(z$regret) / sqrt(nrow(z)),
    stringsAsFactors = FALSE
  )
)
summary_table <- do.call(rbind, summary_rows)
summary_table <- summary_table[
  order(match(summary_table$scenario, scenarios),
        match(summary_table$method, methods)), ]
rownames(summary_table) <- NULL
write.csv(summary_table, "step6_decision_rules_10k_5scenarios_summary.csv", row.names = FALSE)

# Paired comparison of the TWO Bayesian decision rules.
# positive accuracy difference means P(best) rule better;
# positive regret difference means posterior MEAN rule better.
paired_rows <- lapply(scenarios, function(scenario) {
  z <- results[results$scenario == scenario, ]
  mean_rule <- z[z$method == methods[2], ]
  pbest_rule <- z[z$method == methods[3], ]
  mean_rule <- mean_rule[order(mean_rule$repetition), ]
  pbest_rule <- pbest_rule[order(pbest_rule$repetition), ]
  stopifnot(identical(mean_rule$repetition, pbest_rule$repetition))

  delta_accuracy <- pbest_rule$selection_accuracy - mean_rule$selection_accuracy
  delta_regret <- pbest_rule$regret - mean_rule$regret
  paired_se <- function(x) sd(x) / sqrt(length(x))
  data.frame(
    scenario = scenario,
    pbest_minus_mean_accuracy = mean(delta_accuracy),
    se_accuracy_diff = paired_se(delta_accuracy),
    pbest_minus_mean_regret = mean(delta_regret),
    se_regret_diff = paired_se(delta_regret),
    disagreement_rate = mean(
      selection_disagreements$mean_vs_pbest_disagree[
        selection_disagreements$scenario == scenario]),
    stringsAsFactors = FALSE
  )
})
paired_table <- do.call(rbind, paired_rows)
write.csv(paired_table, "step6_decision_rules_10k_5scenarios_paired.csv", row.names = FALSE)

# Simple paired accuracy + regret chart
png("step6_decision_rules_10k_5scenarios_comparison.png", width = 1900, height = 800, res = 150)
op <- par(mfrow = c(1, 2), mar = c(8, 4.5, 3, 1))
for (metric in c("selection_accuracy", "mean_regret")) {
  mat <- sapply(scenarios, function(s) {
    z <- summary_table[summary_table$scenario == s, ]
    z[[metric]][match(methods, z$method)]
  })
  rownames(mat) <- c("Raw", "Bayes mean", "Bayes P(best)")
  barplot(mat, beside = TRUE, names.arg = c("Normal", "Gap 0.10", "Gap 0.20",
                                             "3 standouts", "2 near-tied"),
          col = c("gray75", "#287c74", "#b17e39"),
          las = 2, cex.names = 0.85,
          ylab = if (metric == "selection_accuracy") "Probability correct" else "Mean regret",
          main = if (metric == "selection_accuracy") "Exact-winner accuracy" else "Selection regret")
  legend("topright", legend = rownames(mat),
         fill = c("gray75", "#287c74", "#b17e39"),
         cex = 0.78, bty = "n")
}
par(op)
dev.off()

cat("\nDECISION-RULE SIMULATIONS COMPLETE\n")
cat("Studies per scenario:", num_reps, "\n")
cat("Posterior draws per study:", posterior_draws, "\n")
cat("\nSummary:\n")
print(summary_table[, c("scenario", "method", "selection_accuracy", "mean_regret")],
      row.names = FALSE, digits = 4)
cat("\nPaired comparisons (P(best) rule minus posterior-mean rule):\n")
print(paired_table, row.names = FALSE, digits = 4)
cat("\nLargest posterior tau upper-grid-edge weight:",
    max(selection_disagreements$max_grid_edge_weight), "\n")
cat("\nSaved 4 CSVs and step6_decision_rules_10k_5scenarios_comparison.png in:",
    getwd(), "\n")

