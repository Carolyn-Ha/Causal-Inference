# ============================================================
# Milkman et al. (2021) - Extension 3, Step 3
# Full Bayesian treatment-ranking uncertainty
# Base R only. Uses saved posterior draws from 04_full_bayes.R.
# ============================================================

input_draws <- "full_bayes_posterior_draws.rds"
input_results <- "full_bayes_treatment_results.csv"

if (!file.exists(input_draws) || !file.exists(input_results)) {
  stop("Put both full_bayes_posterior_draws.rds and full_bayes_treatment_results.csv in getwd(): ", getwd())
}

post <- readRDS(input_draws)
d <- read.csv(input_results, stringsAsFactors = FALSE)
draws <- as.matrix(post$beta_draws)  # each row is a JOINT posterior draw of 53 true effects
terms <- post$term

stopifnot(is.numeric(draws), ncol(draws) == 53L,
          length(terms) == 53L, !anyDuplicated(terms),
          nrow(draws) >= 1000L, all(is.finite(draws)),
          all(terms %in% d$term))

# Explicitly align CSV rows with the columns of the posterior draws.
d <- d[match(terms, d$term), , drop = FALSE]
stopifnot(identical(d$term, terms))
N <- nrow(draws)
K <- ncol(draws)

# Rank treatments separately within each joint posterior draw.
# ranks[b, j] = rank of intervention j in posterior draw b (1 = best).
ranks <- matrix(NA_integer_, nrow = N, ncol = K)
for (i in seq_len(N)) {
  ranks[i, ] <- rank(-draws[i, ], ties.method = "first")
}

p_best <- colMeans(ranks == 1L)
p_top5 <- colMeans(ranks <= 5L)
expected_rank <- colMeans(ranks)
median_rank <- apply(ranks, 2, median)
rank_lo <- apply(ranks, 2, quantile, probs = 0.025, names = FALSE)
rank_hi <- apply(ranks, 2, quantile, probs = 0.975, names = FALSE)

out <- data.frame(
  term = terms,
  intervention = d$intervention,
  original_effect = d$original_effect,
  posterior_mean = colMeans(draws),
  original_rank = d$original_rank,
  posterior_mean_rank = rank(-colMeans(draws), ties.method = "min"),
  probability_best = p_best,
  probability_top5 = p_top5,
  expected_rank = expected_rank,
  median_rank = median_rank,
  rank_lower95 = rank_lo,
  rank_upper95 = rank_hi,
  stringsAsFactors = FALSE
)

stopifnot(abs(sum(out$probability_best) - 1) < 1e-10,
          abs(sum(out$probability_top5) - 5) < 1e-10)

# Compare the original (raw-estimate) winner to the posterior-mean winner.
original_best <- which.max(d$original_effect)
bayes_best <- which.max(colMeans(draws))
prob_original_beats_bayes <- mean(draws[, original_best] > draws[, bayes_best])
difference_draws <- draws[, bayes_best] - draws[, original_best]

# Model-based posterior expected regret of selecting each arm:
# E[max_j beta_j - beta_selected | observed data].
best_effect_each_draw <- apply(draws, 1, max)
out$expected_regret <- colMeans(matrix(best_effect_each_draw, N, K) - draws)

out <- out[order(-out$probability_best), , drop = FALSE]
write.csv(out, "step3_ranking_uncertainty.csv", row.names = FALSE)

comparison <- data.frame(
  comparison = c("Original top-ranked intervention", "Top posterior-mean intervention"),
  intervention = c(d$intervention[original_best], d$intervention[bayes_best]),
  original_rank = c(d$original_rank[original_best], d$original_rank[bayes_best]),
  probability_best = c(p_best[original_best], p_best[bayes_best]),
  probability_top5 = c(p_top5[original_best], p_top5[bayes_best]),
  expected_rank = c(expected_rank[original_best], expected_rank[bayes_best]),
  expected_regret = c(out$expected_regret[match(terms[c(original_best, bayes_best)], out$term)][1],
                      out$expected_regret[match(terms[c(original_best, bayes_best)], out$term)][2])
)
write.csv(comparison, "step3_original_vs_bayes_winner.csv", row.names = FALSE)

# Visualize the 12 interventions with the highest probability of being best.
top <- head(out, 12)
png("step3_probability_best.png", width = 1300, height = 950, res = 145)
par(mar = c(5, 22, 4, 2))
barplot(rev(top$probability_best),
        names.arg = rev(top$intervention), horiz = TRUE, las = 1,
        col = "gray65", border = NA, cex.names = 0.72,
        xlab = "Posterior probability of being best",
        main = "Uncertainty about the best intervention")
dev.off()

cat("\nSTEP 3: RANKING UNCERTAINTY COMPLETE\n")
cat("Posterior joint draws:", N, "\n")
cat("Number of interventions:", K, "\n")
cat("Probability-best sum:", sum(p_best), "\n")
cat("Probability-top-five sum:", sum(p_top5), "\n\n")
cat("Top ten by posterior probability of being best:\n")
print(head(out[, c("intervention", "posterior_mean_rank", "probability_best", "probability_top5", "expected_rank")], 10), row.names = FALSE)
cat("\nOriginal raw-estimate winner:", d$intervention[original_best], "\n")
cat("Posterior-mean winner:", d$intervention[bayes_best], "\n")
cat("P(original winner beats posterior-mean winner | data):",
    prob_original_beats_bayes, "\n")
cat("Posterior mean difference (Bayes winner - original winner):",
    mean(difference_draws), "\n")
cat("95% credible interval for difference:",
    quantile(difference_draws, c(0.025, 0.975)), "\n")
cat("\nFiles saved in:", normalizePath(getwd()), "\n")
