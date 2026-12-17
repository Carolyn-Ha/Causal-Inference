# =====================================================================
# Milkman Extension - Step 8: robust prior sampler repair and diagnostics
#
# Models (unchanged from script 13):
#   Student t(df=4), standardized to variance tau^2
#   Two-component zero-mean NORMAL SCALE mixture, variance tau^2
# Common priors mu~N(0,0.5^2), tau~HalfNormal(0.15)
# Sampling likelihood y|beta~MVN(beta,S) (original Milkman covariance)
#
# REPAIR: update log(tau) from a COLLAPSED density integrating out
#         beta AND mu, using slice sampling. Then sample mu and beta,
#         and update intervention-specific scales.
# DIAGNOSTICS: 3 independent chains, split Rhat, approximate bulk ESS,
#              trace figures, ranks, posterior mean stability.
#
# No extra packages. Requires milkman_beta_covariance.rds.
# This file REPLACES the sampler, not the prior models.
# =====================================================================

# --------- Configuration ----------------------------------------------
set.seed(6191)
n_chains <- 3L
n_iterations <- 5000L     # per chain, including burn-in
burnin <- 2000L           # 3000 retained / chain (9000 total)
thin <- 1L
seeds <- c(101L, 202L, 303L)
prefix <- "step8_repaired_mcmc"

m0 <- 0
sd_mu <- 0.5
sd_tau <- 0.15
t_df <- 4
mix_prob <- 0.10
mix_sd_ratio <- 4

# Bounds on tau for slice sampling; conservative given HalfNormal(0.15)
eta_lower <- log(1e-6)
eta_upper <- log(1.5)
slice_width <- 0.32
slice_steps_out <- 30L

stopifnot(n_chains == length(seeds), n_iterations > burnin,
          thin >= 1L, t_df > 2, mix_prob > 0, mix_prob < 1)

# ---------- Input -----------------------------------------------------
obj <- readRDS("milkman_beta_covariance.rds")
y <- as.numeric(obj$beta)
S <- as.matrix(obj$Sigma)
K <- length(y)
stopifnot(K == 53L, all(dim(S) == c(K, K)),
          max(abs(S - t(S))) < 1e-8, all(is.finite(S)))
U_S <- chol(S)
S_inv <- chol2inv(U_S)
S_inv_y <- as.vector(S_inv %*% y)
one <- rep(1, K)
r0 <- y - m0

terms <- names(obj$beta)
if (is.null(terms)) terms <- paste0("Treatment_",seq_len(K))
labels <- terms
if (file.exists("milkman_exact_treatment_effects.csv")) {
  d <- read.csv("milkman_exact_treatment_effects.csv")
  ix <- match(terms, d$term)
  if (!anyNA(ix)) labels <- d$intervention[ix]
}

# --------- Marginal likelihood of y | tau, w --------------------------
# Integrated model:
# V = S + diag(tau^2*w)
# y | tau,w ~ N(m0*1, V + sd_mu^2*1*1')
# Rank-one determinant lemma lets us avoid a second Cholesky.
collapsed_log_density <- function(eta, w) {
  if (!is.finite(eta) || eta <= eta_lower || eta >= eta_upper)
    return(-Inf)
  tau <- exp(eta)
  V <- S
  diag(V) <- diag(S) + tau^2 * w
  U <- tryCatch(chol(V), error = function(e) NULL)
  if (is.null(U)) return(-Inf)

  solveV <- function(x) backsolve(U, forwardsolve(t(U), x))
  vinv_one <- solveV(one)
  vinv_r <- solveV(r0)
  a <- sum(vinv_one)
  h <- sum(vinv_r)
  quad <- sum(r0 * vinv_r) - h^2 /
            (1 / sd_mu^2 + a)
  logdet <- 2 * sum(log(diag(U))) +
            log1p(sd_mu^2 * a)
  # Half-normal prior on tau and Jacobian for eta=log(tau).
  -0.5 * (logdet + quad) -
    tau^2 / (2 * sd_tau^2) + eta
}

# --------- One-dimensional slice update on log(tau) -------------------
# Neal-style stepping out and shrinkage, bounded only in remote tails.
slice_update <- function(x, logf, width = slice_width,
                         max_steps = slice_steps_out) {
  level <- logf(x) - rexp(1)
  left <- x - runif(1) * width
  right <- left + width
  j <- floor(runif(1) * max_steps)
  k <- max_steps - 1L - j

  while (j > 0L && left > eta_lower && logf(left) > level) {
    left <- left - width
    j <- j - 1L
  }
  while (k > 0L && right < eta_upper && logf(right) > level) {
    right <- right + width
    k <- k - 1L
  }
  left <- max(left, eta_lower)
  right <- min(right, eta_upper)

  for (i in seq_len(300L)) {
    candidate <- runif(1, left, right)
    if (logf(candidate) >= level) return(candidate)
    if (candidate < x) left <- candidate else right <- candidate
  }
  stop("Slice sampling failed; inspect collapsed density and bounds.")
}

# ----- Check collapsed likelihood matches known Gaussian model -------
# When all local scales are one, the marginal y|tau density must be
# exactly the normal model's integrated likelihood for mu and beta.
check_taus <- c(0.015, 0.05, 0.12)
log_ref <- vapply(check_taus, function(tau) {
  V <- S
  diag(V) <- diag(S) + tau^2
  U <- chol(V)
  solveV <- function(x) backsolve(U, forwardsolve(t(U), x))
  a <- sum(solveV(one))
  h <- sum(solveV(r0))
  rVr <- sum(r0 * solveV(r0))
  -0.5 * (2 * sum(log(diag(U))) + log1p(sd_mu^2 * a) +
          rVr - h^2 / (1 / sd_mu^2 + a)) -
    tau^2 / (2 * sd_tau^2) + log(tau)
}, numeric(1))
log_actual <- vapply(check_taus,
  function(tau) collapsed_log_density(log(tau), rep(1,K)),
  numeric(1))
stopifnot(max(abs(log_ref - log_actual)) < 1e-7)

# --------- Full conditionals: mu, beta, local scales -----------------
sample_mu_and_beta <- function(tau, w) {
  # Draw mu|y,tau,w, integrating out beta.
  V <- S
  diag(V) <- diag(S) + tau^2 * w
  U_V <- chol(V)
  solveV <- function(x) backsolve(U_V, forwardsolve(t(U_V), x))
  a <- sum(solveV(one))
  h <- sum(solveV(y))
  var_mu <- 1 / (1 / sd_mu^2 + a)
  mean_mu <- var_mu * (m0 / sd_mu^2 + h)
  mu <- rnorm(1, mean_mu, sqrt(var_mu))

  # Draw beta|mu,tau,w,y from multivariate Gaussian posterior.
  prior_prec <- 1 / (tau^2 * w)
  P <- S_inv
  diag(P) <- diag(S_inv) + prior_prec
  U_P <- chol(P)
  rhs <- S_inv_y + prior_prec * mu
  mean_beta <- backsolve(U_P, forwardsolve(t(U_P), rhs))
  beta <- as.vector(mean_beta + backsolve(U_P, rnorm(K)))
  list(mu = mu, beta = beta)
}

narrow_w <- 1 / ((1 - mix_prob) + mix_prob * mix_sd_ratio^2)
wide_w <- narrow_w * mix_sd_ratio^2
t_base_w <- (t_df - 2) / t_df

# --------- One chain --------------------------------------------------
run_chain <- function(model, seed) {
  set.seed(seed)
  mu <- mean(y)
  tau <- 0.05
  eta <- log(tau)
  beta <- y
  if (model == "student_t") {
    lambda <- rep(1, K)
    w <- rep(t_base_w, K)
  } else {
    w <- rep(narrow_w, K)
  }

  keep <- seq.int(burnin + 1L, n_iterations, by = thin)
  nk <- length(keep)
  # Store full traces for actual diagnostic calculations.
  effects <- matrix(NA_real_, nrow = nk, ncol = K)
  colnames(effects) <- terms
  mu_trace <- tau_trace <- numeric(nk)
  idx <- 0L

  for (it in seq_len(n_iterations)) {
    # BLOCK 1: sample tau given w,y, integrating out beta & mu.
    eta <- slice_update(eta, function(e) collapsed_log_density(e,w))
    tau <- exp(eta)

    # BLOCK 2: sample mu, beta jointly (via exact conditional draws).
    draw <- sample_mu_and_beta(tau,w)
    mu <- draw$mu
    beta <- draw$beta

    # BLOCK 3: sample local scales conditional on sampled beta,mu,tau.
    if (model == "student_t") {
      shape <- (t_df + 1) / 2
      rate <- (t_df + (beta-mu)^2/(tau^2*t_base_w)) / 2
      lambda <- rgamma(K, shape = shape, rate = rate)
      w <- t_base_w / lambda
    } else {
      log_narrow <- log1p(-mix_prob) +
        dnorm(beta, mean = mu, sd = tau*sqrt(narrow_w), log = TRUE)
      log_wide <- log(mix_prob) +
        dnorm(beta, mean = mu, sd = tau*sqrt(wide_w), log = TRUE)
      p_wide <- plogis(log_wide - log_narrow)
      w <- ifelse(runif(K) < p_wide, wide_w, narrow_w)
    }

    if (it > burnin && ((it-burnin-1L) %% thin == 0L)) {
      idx <- idx + 1L
      effects[idx,] <- beta
      mu_trace[idx] <- mu
      tau_trace[idx] <- tau
    }
  }
  list(beta = effects, mu = mu_trace, tau = tau_trace)
}

# --------- Diagnostics in base R -------------------------------------
# Classical split-Rhat (not rank-normalized): useful screening statistic.
split_rhat <- function(chain_list) {
  half <- floor(min(lengths(chain_list)) / 2)
  split <- do.call(rbind, lapply(chain_list, function(v) {
    rbind(v[1:half], tail(v, half))
  }))
  m <- nrow(split)
  n <- ncol(split)
  means <- rowMeans(split)
  W <- mean(apply(split,1,var))
  B <- n * var(means)
  var_plus <- ((n-1)/n)*W + B/n
  if (W <= 1e-14) return(NA_real_)
  sqrt(var_plus / W)
}

# A conservative, simple autocorrelation-based effective sample size
# estimate, summed over chains. Uses the initial positive-pair rule.
approx_ess <- function(chain_list) {
  n <- min(lengths(chain_list))
  lagmax <- min(500L, n-1L)
  acfs <- vapply(chain_list, function(v) {
    as.vector(acf(v, plot = FALSE, lag.max = lagmax)$acf)[-1]
  }, numeric(lagmax))
  rho <- rowMeans(acfs)
  if (length(rho) < 2L) return(length(chain_list)*n)
  pair_sums <- rho[seq.int(1L,length(rho)-1L,by=2L)] +
    rho[seq.int(2L,length(rho),by=2L)]
  first_nonpositive <- which(pair_sums <= 0)
  if (length(first_nonpositive))
    pair_sums <- head(pair_sums, first_nonpositive[1] - 1L)
  inefficiency <- max(1, 1 + 2 * sum(pair_sums))
  min(length(chain_list)*n,
      length(chain_list)*n / inefficiency)
}

# Pick two intervention indices based on the ORIGINAL data, not on
# any MCMC posterior ranking (avoids cherry-picking diagnostics).
idx_raw <- order(y, decreasing = TRUE)
bonus_ix <- which(labels == "Bonus for Returning after Missed Workouts b")
gain_ix <- which(labels == "Choice of Gain- or Loss-Framed Micro-Incentives")
tracked <- if (length(bonus_ix) == 1L && length(gain_ix) == 1L)
  c(bonus_ix, gain_ix) else idx_raw[1:2]
cat("Tracked interventions:\n")
print(data.frame(index = tracked, intervention = labels[tracked]))

models <- c("student_t", "mixture")
all_chains <- list()
diagnostic_rows <- list()
comparison_rows <- list()

for (model in models) {
  cat("\nRunning repaired", model, "posterior sampler...\n")
  chains <- vector("list", n_chains)
  for (ch in seq_len(n_chains)) {
    cat("  Chain", ch, "of", n_chains, "(seed", seeds[ch], ")\n")
    chains[[ch]] <- run_chain(model, seeds[ch])
  }
  all_chains[[model]] <- chains

  # Include contrasts of the two leading original intervention estimates
  traces <- list(
    mu = lapply(chains, `[[`, "mu"),
    tau = lapply(chains, `[[`, "tau"),
    winner_raw = lapply(chains, function(z) z$beta[,tracked[1]]),
    runner_up_raw = lapply(chains, function(z) z$beta[,tracked[2]]),
    raw_top_difference = lapply(chains, function(z)
      z$beta[,tracked[1]] - z$beta[,tracked[2]])
  )
  # Check all 53 effects as well, not only the two main contenders.
  for (j in seq_len(K)) {
    nm <- paste0("beta_", j)
    traces[[nm]] <- lapply(chains, function(z) z$beta[,j])
  }
  for (nm in names(traces)) {
    diagrow <- data.frame(model = model, parameter = nm,
      rhat = split_rhat(traces[[nm]]),
      approx_ess = approx_ess(traces[[nm]]),
      pooled_mean = mean(unlist(traces[[nm]])),
      chain_mean_range =
        diff(range(vapply(traces[[nm]],mean,numeric(1)))))
    diagnostic_rows[[length(diagnostic_rows)+1L]] <- diagrow
  }

  # Each chain's top 3 and leading comparison; saved for interpretation.
  for (ch in seq_len(n_chains)) {
    avg <- colMeans(chains[[ch]]$beta)
    winners <- order(avg, decreasing = TRUE)[1:3]
    for (rank_id in 1:3) {
      comparison_rows[[length(comparison_rows)+1L]] <- data.frame(
        model = model, chain = ch, rank = rank_id,
        index = winners[rank_id],
        intervention = labels[winners[rank_id]],
        posterior_mean = avg[winners[rank_id]],
        stringsAsFactors = FALSE
      )
    }
  }

  # Save combined posterior means and posterior uncertainty.
  all_effects <- do.call(rbind, lapply(chains,`[[`,"beta"))
  out <- data.frame(intervention = labels,
    original_effect = y,
    posterior_mean = colMeans(all_effects),
    posterior_sd = apply(all_effects,2,sd),
    posterior_rank = rank(-colMeans(all_effects),ties.method="first"))
  out <- out[order(out$posterior_rank),]
  write.csv(out, paste0(prefix,"_",model,"_treatments.csv"),
            row.names=FALSE)

  # Traces of mu, tau, and original two strongest effects.
  png(paste0(prefix,"_",model,"_traces.png"),
      width = 1550, height = 1120, res = 150)
  oldpar <- par(mfrow=c(2,2), mar=c(4,4,3,1))
  colors <- c("#287c74","#b17e39","#555b9f")
  for (nm in c("mu","tau","winner_raw","runner_up_raw")) {
    X <- traces[[nm]]
    ylim <- range(unlist(X))
    plot(seq_along(X[[1]]), X[[1]], type="l",
         col=colors[1], ylim=ylim, xlab="Retained iteration",
         ylab=nm, main=paste(model,nm))
    for(ch in 2:n_chains) lines(X[[ch]],col=colors[ch])
  }
  par(oldpar)
  dev.off()
}

diagnostics <- do.call(rbind, diagnostic_rows)
chain_winners <- do.call(rbind, comparison_rows)
write.csv(diagnostics, paste0(prefix,"_diagnostics.csv"),
          row.names=FALSE)
write.csv(chain_winners, paste0(prefix,"_chain_top3.csv"),
          row.names=FALSE)

cat("\n===== DIAGNOSTIC SUMMARY =====\n")
print(diagnostics, row.names=FALSE, digits=4)
cat("\n===== SUMMARY ACROSS ALL 53 EFFECTS =====\n")
for (mod in models) {
  z <- subset(diagnostics, model == mod & grepl("^beta_", parameter))
  cat(mod, ": max effect Rhat =", max(z$rhat, na.rm=TRUE),
      "; min effect ESS =", min(z$approx_ess), "\n")
}
cat("\n===== TOP THREE IN EACH CHAIN =====\n")
print(chain_winners, row.names=FALSE, digits=5)

cat("\n===== AUTOMATED REVIEW =====\n")
if (anyNA(diagnostics$rhat) ||
    any(diagnostics$rhat > 1.01) ||
    any(diagnostics$approx_ess < 400)) {
  cat("NOT YET STABLE by screening criteria: Rhat <= 1.01, ESS >= 400.\n")
  cat("Inspect traces; extend chains or revisit sampler if necessary.\n")
} else {
  cat("SCREENING CHECKS PASSED (classical split Rhat, approximate ESS).\n")
  cat("These checks do not prove the sampler is mathematically correct.\n")
}
cat("\nOutputs saved in", getwd(), "\n")
