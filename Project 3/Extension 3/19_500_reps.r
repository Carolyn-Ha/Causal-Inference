# =====================================================================
# Milkman (2021) Extension 3 — FINAL 500-repetition robust-prior simulation
# Four true-effect scenarios x Normal Bayes, Student-t Bayes,
# Scale-mixture Bayes (plus raw regression baseline).
#
# Fix vs script 13: collapsed log(tau) slice-sampling; conditional
# Gaussian draws; Rao-Blackwell averages for posterior effect means.
# Uses SAME priors and truth distributions as script 13.
#
# Requires: milkman_beta_covariance.rds (53 effects and 53x53 Sigma)
# Base R. New step9 output names; no earlier results overwritten.
# =====================================================================

# ------------ SETTINGS -----------------------------------------------
set.seed(6188)
num_reps <- 500L             # final: 500 independent studies per scenario
n_chains <- 2L              # independent chains per robust-model fit
n_iterations <- 2000L       # per chain
burnin <- 700L             # retained: 1300 per chain
thin <- 1L
# Each study has independent deterministic seeds for data and chains.
# Changing MCMC lengths will not change simulated datasets.

baseline <- 0.163
true_sd <- 0.05
m0 <- 0
sd_mu <- 0.5
sd_tau <- 0.15
t_df <- 4
mix_prob <- 0.10
mix_sd_ratio <- 4

tau_grid <- seq(0.0005, 0.5005, by = 0.001)
eta_lower <- log(1e-6)
eta_upper <- log(1.5)
slice_width <- 0.32
slice_steps_out <- 30L
prefix <- "step9_robust_priors_500"

# Checkpoint configuration
checkpoint_dir <- paste0(prefix, "_checkpoints")
auto_refit_flagged <- TRUE
refit_chains <- 3L
refit_iterations <- 6500L
refit_burnin <- 2000L
rhat_cutoff <- 1.01
# Set TRUE for raw per-intervention CSV in addition to compact RDS.
write_intervention_csv <- TRUE

scenarios <- c("Normal truth", "Student-t truth",
               "Scale-mixture truth", "Three standouts")
methods <- c("Raw regression", "Normal Bayes",
             "Student-t Bayes", "Scale-mixture Bayes")
stopifnot(num_reps > 0, n_chains >= 2, n_iterations > burnin,
          thin >= 1, t_df > 2, mix_prob > 0, mix_prob < 1)

# --------- LOAD SAMPLING COVARIANCE ---------------------------------
obj <- readRDS("milkman_beta_covariance.rds")
S <- as.matrix(obj$Sigma)
K <- length(obj$beta)
stopifnot(K == 53L, all(dim(S) == c(K, K)),
          all(is.finite(S)), max(abs(S - t(S))) < 1e-8)
chol_S <- chol(S)
S_inv <- chol2inv(chol_S)
eig <- eigen(S, symmetric=TRUE)
Q <- eig$vectors
lam <- eig$values
stopifnot(min(lam) > 0)
one <- rep(1, K)
q_one <- as.vector(crossprod(Q,one))

# --------- NORMAL FULL BAYES via 1D grid ----------------------------
tau2 <- tau_grid^2
Vgrid <- outer(lam, tau2, "+")
invV <- 1 / Vgrid
logdetV <- colSums(log(Vgrid))
a_grid <- colSums(sweep(invV,1,q_one^2,"*"))
prec_mu <- 1 / sd_mu^2 + a_grid
logdet_marg <- logdetV + log1p(sd_mu^2*a_grid)
gain_grid <- sweep(invV,2,tau2,"*")
logprior_tau <- -0.5*(tau_grid/sd_tau)^2

normal_bayes_mean <- function(y) {
  q_y <- as.vector(crossprod(Q,y))
  q_r <- q_y - m0*q_one
  h <- as.vector(crossprod(q_one*q_r,invV))
  quad <- as.vector(crossprod(q_r^2,invV)) - h^2/prec_mu
  logw <- -0.5*(logdet_marg+quad)+logprior_tau
  w <- exp(logw-max(logw)); w <- w/sum(w)
  mu_grid <- (m0/sd_mu^2 +
    as.vector(crossprod(q_one*q_y,invV)))/prec_mu
  g <- as.vector(gain_grid %*% w)
  remaining <- as.vector((1-gain_grid) %*% (w*mu_grid))
  list(mean=as.vector(Q %*% (g*q_y+remaining*q_one)),
       upper_edge_mass=sum(tail(w,5L)))
}

# --------- COLLAPSED ROBUST SAMPLER ---------------------------------
# Conditional beta_j | mu,tau,w_j ~ N(mu,tau^2*w_j)
# Student-t: w_j = ((df-2)/df)/lambda_j,
#     lambda_j ~ Gamma(df/2,rate=df/2).
# Mixture: w_j in {narrow_w,wide_w}, with Pr(wide)=mix_prob.
# E(w_j)=1 for both, so tau is marginal true-effect SD.

t_base_w <- (t_df-2)/t_df
narrow_w <- 1/((1-mix_prob)+mix_prob*mix_sd_ratio^2)
wide_w <- narrow_w*mix_sd_ratio^2

# We keep the same collapsed density and slice update as script 14.
# The complete likelihood for a simulated study is y | beta ~ MVN(beta,S).
# For fixed local scales w, integrate out beta and mu to obtain
# y | tau,w ~ N(m0*1, S + diag(tau^2*w) + sd_mu^2*11').
make_robust_fitter <- function(y) {
  r0 <- y - m0*one
  S_inv_y <- as.vector(S_inv %*% y)

  collapsed_log_density <- function(eta,w) {
    if (!is.finite(eta) || eta <= eta_lower || eta >= eta_upper)
      return(-Inf)
    tau <- exp(eta)
    V <- S
    diag(V) <- diag(S) + tau^2*w
    U <- chol(V)
    solveV <- function(x) backsolve(U,forwardsolve(t(U),x))
    a <- sum(solveV(one))
    h <- sum(solveV(r0))
    quad <- sum(r0*solveV(r0)) - h^2/(1/sd_mu^2+a)
    logdet <- 2*sum(log(diag(U)))+log1p(sd_mu^2*a)
    -0.5*(logdet+quad) - tau^2/(2*sd_tau^2) + eta
  }

  slice_update <- function(x,logf) {
    level <- logf(x)-rexp(1)
    left <- x-runif(1)*slice_width
    right <- left+slice_width
    j <- floor(runif(1)*slice_steps_out)
    k <- slice_steps_out-1L-j
    while(j>0L && left>eta_lower && logf(left)>level) {
      left <- left-slice_width; j <- j-1L
    }
    while(k>0L && right<eta_upper && logf(right)>level) {
      right <- right+slice_width; k <- k-1L
    }
    left <- max(left,eta_lower)
    right <- min(right,eta_upper)
    for(z in seq_len(300L)) {
      proposal <- runif(1,left,right)
      if(logf(proposal)>=level) return(proposal)
      if(proposal<x) left <- proposal else right <- proposal
    }
    stop("Slice sampler failed to find a draw")
  }

  run_chain <- function(model,seed) {
    set.seed(seed)
    eta <- log(0.05)
    tau <- exp(eta)
    beta <- y
    mu <- mean(y)
    w <- if(model=="student_t") rep(t_base_w,K) else rep(narrow_w,K)
    n_keep <- length(seq.int(burnin+1L,n_iterations,by=thin))
    effect_sum <- numeric(K)
    # Retain conditional posterior means (Rao-Blackwell estimator)
    top_contrast <- mu_trace <- tau_trace <- numeric(n_keep)
    retained <- 0L

    for(it in seq_len(n_iterations)) {
      eta <- slice_update(eta,function(e)collapsed_log_density(e,w))
      tau <- exp(eta)

      V <- S
      diag(V) <- diag(S)+tau^2*w
      U_V <- chol(V)
      solveV <- function(x) backsolve(U_V,forwardsolve(t(U_V),x))
      a <- sum(solveV(one))
      mu_var <- 1/(1/sd_mu^2+a)
      mu_mean <- mu_var*(m0/sd_mu^2+sum(solveV(y)))
      mu <- rnorm(1,mu_mean,sqrt(mu_var))

      prior_prec <- 1/(tau^2*w)
      P <- S_inv
      diag(P) <- diag(S_inv)+prior_prec
      U_P <- chol(P)
      rhs <- S_inv_y+prior_prec*mu
      conditional_mean <- as.vector(backsolve(U_P,
                                forwardsolve(t(U_P),rhs)))
      beta <- conditional_mean+as.vector(backsolve(U_P,rnorm(K)))

      if(model=="student_t") {
        shape <- (t_df+1)/2
        rate <- (t_df+(beta-mu)^2/(tau^2*t_base_w))/2
        lambda <- rgamma(K,shape=shape,rate=rate)
        w <- t_base_w/lambda
      } else {
        ln <- log1p(-mix_prob)+
          dnorm(beta,mu,tau*sqrt(narrow_w),log=TRUE)
        lw <- log(mix_prob)+
          dnorm(beta,mu,tau*sqrt(wide_w),log=TRUE)
        prob_wide <- plogis(lw-ln)
        w <- ifelse(runif(K)<prob_wide,wide_w,narrow_w)
      }

      if(it>burnin && (it-burnin-1L)%%thin==0L) {
        retained <- retained+1L
        effect_sum <- effect_sum+conditional_mean
        mu_trace[retained] <- mu
        tau_trace[retained] <- tau
        # Track the two ORIGINAL highest estimates of this simulation
        # for a meaningful chain-difference diagnostic.
        ix <- order(y,decreasing=TRUE)[1:2]
        top_contrast[retained] <- beta[ix[1]]-beta[ix[2]]
      }
    }
    list(mean=effect_sum/retained,mu=mu_trace,tau=tau_trace,
         contrast=top_contrast)
  }
  run_chain
}

# ----- Simple classical split Rhat; approximation, not rank-normalized
split_rhat <- function(chains) {
  n <- floor(min(lengths(chains))/2)
  x <- do.call(rbind,lapply(chains,function(z)
    rbind(z[seq_len(n)],tail(z,n))))
  W <- mean(apply(x,1,var))
  if(W<=0) return(NA_real_)
  B <- n*var(rowMeans(x))
  sqrt((((n-1)/n)*W+B/n)/W)
}

# ----- True distributions same as original script 13 ---------------
generate_truth <- function(scenario) {
  if(scenario=="Normal truth")
    return(rnorm(K,baseline,true_sd))
  if(scenario=="Student-t truth")
    return(baseline + true_sd*sqrt((t_df-2)/t_df)*rt(K,t_df))
  if(scenario=="Scale-mixture truth") {
    is_wide <- runif(K)<mix_prob
    w <- ifelse(is_wide,wide_w,narrow_w)
    return(baseline+true_sd*rnorm(K)*sqrt(w))
  }
  if(scenario=="Three standouts") {
    b <- rep(baseline,K)
    idx <- sample.int(K,3L,replace=FALSE)
    b[idx] <- baseline+c(0.16,0.12,0.08)
    return(b)
  }
  stop("Unknown scenario")
}

# ================================================================
# 500-repetition final simulation, checkpointed + paired analyses.
# Study draws differ from the first 60-run pilot: each study has its
# own deterministic seed, so 500 repetitions may be resumed safely.
# Do NOT merge these results with the 60-run results.
# ================================================================

stopifnot(num_reps == 500L, n_chains >= 2L,
          refit_iterations > refit_burnin,
          refit_chains >= 2L)
if (!dir.exists(checkpoint_dir)) dir.create(checkpoint_dir, recursive=TRUE)
if (!dir.exists(checkpoint_dir)) stop("Cannot create checkpoint directory")

# A config signature ensures that old checkpoints cannot silently be
# reused after settings/models have changed.
config <- list(K=K, num_reps=num_reps, scenarios=scenarios, methods=methods,
               S=S, baseline=baseline, true_sd=true_sd,
               m0=m0, sd_mu=sd_mu, sd_tau=sd_tau,
               t_df=t_df, mix_prob=mix_prob, mix_sd_ratio=mix_sd_ratio,
               tau_grid=tau_grid, n_chains=n_chains,
               n_iterations=n_iterations, burnin=burnin, thin=thin,
               refit_chains=refit_chains, refit_iterations=refit_iterations,
               refit_burnin=refit_burnin, rhat_cutoff=rhat_cutoff,
               auto_refit_flagged=auto_refit_flagged,
               sampler_version="collapsed_slice_RB_v15")
config_file <- file.path(checkpoint_dir,"config.rds")
if (file.exists(config_file)) {
  prior_config <- readRDS(config_file)
  if (!identical(config,prior_config))
    stop("Checkpoint settings differ from this script. Use a NEW prefix/checkpoint_dir for changed settings.")
} else saveRDS(config,config_file)

# Keep pseudo-random streams independent across scenarios/repetitions.
# Fixed seeds also make targeted regeneration possible.
data_seed <- function(scenario_idx,rep_id) 1000000L+scenario_idx*10000L+rep_id
chain_seed <- function(study_id,model_idx,chain_idx,attempt_idx) {
  as.integer(2000000L+study_id*100L+model_idx*20L+attempt_idx*7L+chain_idx)
}

study_file <- function(scenario_idx,rep_id) file.path(
  checkpoint_dir,sprintf("study_%d_%04d.rds",scenario_idx,rep_id))

save_checkpoint <- function(value, filename) {
  tmp <- paste0(filename,".tmp")
  saveRDS(value,tmp,compress="gzip")
  if (!file.rename(tmp,filename)) {
    unlink(tmp)
    stop("Unable to commit checkpoint: ",filename)
  }
}

# MCMC checks for a single robust fit.
fit_robust <- function(fitter,model,study_id,model_idx,
                       attempt=0L) {
  nch <- if (attempt == 0L) n_chains else refit_chains
  ni <- if (attempt == 0L) n_iterations else refit_iterations
  bi <- if (attempt == 0L) burnin else refit_burnin
  # fitter is built using original global n_iterations/burnin.  Refits
  # temporarily set these globals and reliably restore on exit.
  old_iter <- n_iterations; old_burn <- burnin
  on.exit({n_iterations <<- old_iter; burnin <<- old_burn},add=TRUE)
  n_iterations <<- ni; burnin <<- bi
  chains <- lapply(seq_len(nch),function(ch) fitter(model,
                      chain_seed(study_id,model_idx,ch,attempt)))
  per_chain_means <- do.call(cbind,lapply(chains,`[[`,"mean"))
  mean_est <- rowMeans(per_chain_means)
  mean_range <- max(apply(per_chain_means,1,function(v) diff(range(v))))
  r_mu <- split_rhat(lapply(chains,`[[`,"mu"))
  r_tau <- split_rhat(lapply(chains,`[[`,"tau"))
  r_contrast <- split_rhat(lapply(chains,`[[`,"contrast"))
  rhats <- c(r_mu,r_tau,r_contrast)
  stable <- all(is.finite(rhats)) && all(rhats <= rhat_cutoff)
  list(mean=mean_est,
       diagnostic=data.frame(model=if(model=="student_t") "student_t" else "mixture",
        attempt=attempt,n_chains=nch,iterations=ni,burnin=bi,
        rhat_mu=r_mu,rhat_tau=r_tau,rhat_top_contrast=r_contrast,
        max_chain_mean_range=mean_range,stable=stable,
        stringsAsFactors=FALSE))
}

# Important: if an attempt fails, the study is NOT lost.  We save the
# posterior estimates but clearly flag unresolved convergence.
run_one_study <- function(si,rep_id) {
  sc <- scenarios[si]
  study_id <- (si-1L)*num_reps+rep_id
  set.seed(data_seed(si,rep_id))
  truth <- generate_truth(sc)
  y <- truth + as.vector(rnorm(K)%*%chol_S)
  normal_fit <- normal_bayes_mean(y)
  fitter <- make_robust_fitter(y)
  fits <- list()
  diagnostics <- list()
  for(mi in seq_along(c("student_t","mixture"))) {
    model <- c("student_t","mixture")[mi]
    first <- fit_robust(fitter,model,study_id,mi,attempt=0L)
    ans <- first
    if (!first$diagnostic$stable && auto_refit_flagged) {
      cat("  Refit flagged:",sc,"study",rep_id,model,"\n")
      ans <- fit_robust(fitter,model,study_id,mi,attempt=1L)
    }
    fits[[model]] <- ans$mean
    diagnostics[[mi]] <- ans$diagnostic
    diagnostics[[mi]]$initially_flagged <- !first$diagnostic$stable
    diagnostics[[mi]]$initial_rhat_max <- suppressWarnings(
      max(unlist(first$diagnostic[c("rhat_mu","rhat_tau","rhat_top_contrast")]),na.rm=TRUE))
  }
  estimates <- cbind(y,normal_fit$mean,fits$student_t,fits$mixture)
  colnames(estimates) <- methods
  stopifnot(all(dim(estimates)==c(K,length(methods))),
            all(is.finite(estimates)), all(is.finite(truth)))
  diagnostic_table <- do.call(rbind,diagnostics)
  diagnostic_table$scenario <- sc
  diagnostic_table$repetition <- rep_id
  diagnostic_table <- diagnostic_table[,c("scenario","repetition",
     setdiff(names(diagnostic_table),c("scenario","repetition")))]
  list(scenario=sc,repetition=rep_id,scenario_idx=si,
       truth=truth,y=y,estimates=estimates,
       diagnostic=diagnostic_table,
       normal_edge_mass=normal_fit$upper_edge_mass)
}

# ----------------------- RUN / RESUME -------------------------------
# Checkpoint is written only after ALL four methods finish for a study.
# A partially written .tmp file is ignored at resume.
cat("500-repetition simulation (4 scenarios, 2000 studies)\n")
cat("Study checkpoints:",normalizePath(checkpoint_dir),"\n")
completed <- 0L
for (si in seq_along(scenarios)) {
  for (rep_id in seq_len(num_reps)) {
    path <- study_file(si,rep_id)
    if (file.exists(path)) {
      # Validate that the existing checkpoint really belongs here.
      saved <- readRDS(path)
      if (!identical(saved$scenario,scenarios[si]) ||
          !identical(saved$repetition,as.integer(rep_id)) ||
          !all(dim(saved$estimates)==c(K,length(methods))))
        stop("Invalid checkpoint: ",path)
    } else {
      ans <- run_one_study(si,rep_id)
      save_checkpoint(ans,path)
    }
    completed <- completed+1L
    if (completed %% 10L == 0L)
      cat("Completed",completed,"/",num_reps*length(scenarios),
          "studies (scenario:",scenarios[si],
          ", repetition:",rep_id,")\n")
  }
}

# ----------------------- MERGE RESULTS ------------------------------
# Metrics derived directly from the saved per-intervention posterior
# estimates, including true winner's bias and near-optimal selection.
# No additional fitting is needed for any later summary/chart.

all_study_results <- vector("list",num_reps*length(scenarios))
repetition_rows <- vector("list",num_reps*length(scenarios))
diagnostic_rows <- vector("list",num_reps*length(scenarios))
thresholds <- c(0,0.01,0.02,0.05)

for (si in seq_along(scenarios)) for (rep_id in seq_len(num_reps)) {
  ix <- (si-1L)*num_reps+rep_id
  d <- readRDS(study_file(si,rep_id))
  all_study_results[[ix]] <- list(scenario=d$scenario,
      repetition=d$repetition, truth=d$truth, estimates=d$estimates)
  diagnostic_rows[[ix]] <- d$diagnostic
  truth <- d$truth
  ord <- order(truth,decreasing=TRUE)
  top5 <- ord[1:5]
  rest <- setdiff(seq_len(K),top5)
  # In exact three-standouts truth there are 3 high-effect arms.
  is_three <- d$scenario == "Three standouts"
  standout <- if(is_three) which(truth > baseline+1e-10) else integer(0)
  ordinary <- if(is_three) setdiff(seq_len(K),standout) else integer(0)
  per_method <- vector("list",length(methods))
  for (mi in seq_along(methods)) {
    z <- d$estimates[,mi]
    selected <- which.max(z)
    winner <- ord[1]
    reg <- max(truth)-truth[selected]
    vals <- data.frame(
       scenario=d$scenario,repetition=rep_id,method=methods[mi],
       mse=mean((z-truth)^2),
       mse_true_top5=mean((z[top5]-truth[top5])^2),
       mse_other48=mean((z[rest]-truth[rest])^2),
       mse_three_standouts=if(is_three) mean((z[standout]-truth[standout])^2) else NA_real_,
       mse_fifty_ordinary=if(is_three) mean((z[ordinary]-truth[ordinary])^2) else NA_real_,
       true_winner_bias=z[winner]-truth[winner],
       regret=reg,
       accuracy=as.numeric(selected==winner),
       selected_top5=as.numeric(selected %in% top5),
       selected_bias=z[selected]-truth[selected],
       top_two_correct_order=as.numeric(z[ord[1]]>z[ord[2]]),
       normal_edge_mass=d$normal_edge_mass,
       stringsAsFactors=FALSE)
    for (tol in thresholds) {
      col <- paste0("near_",sprintf("%02d",round(tol*100)))
      vals[[col]] <- as.numeric(reg <= tol+1e-10)
    }
    per_method[[mi]] <- vals
  }
  repetition_rows[[ix]] <- do.call(rbind,per_method)
}
reps <- do.call(rbind,repetition_rows)
diag <- do.call(rbind,diagnostic_rows)
stopifnot(nrow(reps)==num_reps*length(scenarios)*length(methods),
          nrow(diag)==num_reps*length(scenarios)*2L,
          all(abs(reps$mse-(5*reps$mse_true_top5+
                       48*reps$mse_other48)/53)<1e-9),
          all(reps$regret>=-1e-12))

# Save complete intervention-level data efficiently (truth and all
# model estimates for every study).  With this, no future reruns for
# decompositions or alternative near-optimal thresholds are needed.
saveRDS(all_study_results,paste0(prefix,"_intervention_level.rds"),compress="gzip")
if(write_intervention_csv) {
  intervention_rows <- vector("list",length(all_study_results))
  for (ix in seq_along(all_study_results)) {
    d <- all_study_results[[ix]]
    intervention_rows[[ix]] <- data.frame(
      scenario=d$scenario,repetition=d$repetition,
      intervention=seq_len(K),truth=d$truth,
      raw=d$estimates[,1],normal=d$estimates[,2],
      student_t=d$estimates[,3],mixture=d$estimates[,4])
  }
  write.csv(do.call(rbind,intervention_rows),
     paste0(prefix,"_intervention_level.csv"),row.names=FALSE)
}
write.csv(reps,paste0(prefix,"_repetitions.csv"),row.names=FALSE)
write.csv(diag,paste0(prefix,"_diagnostics.csv"),row.names=FALSE)

# -------------------- SUMMARIES + MCSE ------------------------------
metric_cols <- c("mse","mse_true_top5","mse_other48",
                 "true_winner_bias","regret","accuracy","selected_top5",
                 "selected_bias","top_two_correct_order",
                 "near_00","near_01","near_02","near_05")
metric_summary <- function(z) {
  a <- z[1,c("scenario","method")]
  a$n_reps <- nrow(z)
  for(nm in metric_cols) {
    a[[nm]] <- mean(z[[nm]])
    a[[paste0("mcse_",nm)]] <- sd(z[[nm]])/sqrt(nrow(z))
  }
  if(z$scenario[1]=="Three standouts") {
    for(nm in c("mse_three_standouts","mse_fifty_ordinary")) {
      a[[nm]] <- mean(z[[nm]])
      a[[paste0("mcse_",nm)]] <- sd(z[[nm]])/sqrt(nrow(z))
    }
  } else {
    for(nm in c("mse_three_standouts","mse_fifty_ordinary")) {
      a[[nm]] <- NA_real_
      a[[paste0("mcse_",nm)]] <- NA_real_
    }
  }
  a
}
ss <- split(reps,interaction(reps$scenario,reps$method,drop=TRUE))
summary_table <- do.call(rbind,lapply(ss,metric_summary))
summary_table <- summary_table[order(match(summary_table$scenario,scenarios),
                                     match(summary_table$method,methods)),]
rownames(summary_table) <- NULL
write.csv(summary_table,paste0(prefix,"_summary.csv"),row.names=FALSE)

# Paired study-by-study comparisons. Positive = alternative better,
# except true_winner_bias: compare ABSOLUTE bias per study.
comparisons <- list(); ci <- 0L
for (sc in scenarios) {
  z <- reps[reps$scenario==sc,]
  normal <- z[z$method=="Normal Bayes",]
  normal <- normal[order(normal$repetition),]
  for (alt in methods[c(1,3,4)]) {
    other <- z[z$method==alt,]
    other <- other[order(other$repetition),]
    stopifnot(identical(normal$repetition,other$repetition))
    dlist <- list(
      mse_reduction=normal$mse-other$mse,
      top5_mse_reduction=normal$mse_true_top5-other$mse_true_top5,
      other48_mse_reduction=normal$mse_other48-other$mse_other48,
      regret_reduction=normal$regret-other$regret,
      accuracy_gain=other$accuracy-normal$accuracy,
      top5_selection_gain=other$selected_top5-normal$selected_top5,
      near_01_gain=other$near_01-normal$near_01,
      near_02_gain=other$near_02-normal$near_02,
      near_05_gain=other$near_05-normal$near_05)
    for(metric in names(dlist)) {
      x <- dlist[[metric]]
      ci <- ci+1L
      avg <- mean(x); se <- sd(x)/sqrt(length(x))
      comparisons[[ci]] <- data.frame(
        scenario=sc,baseline_method="Normal Bayes",alternative=alt,
        metric=metric,n_reps=length(x),difference=avg,mcse=se,
        lower95=avg-1.96*se,upper95=avg+1.96*se)
    }
  }
}
paired_table <- do.call(rbind,comparisons)
write.csv(paired_table,paste0(prefix,"_paired.csv"),row.names=FALSE)

# -------------- DIAGNOSTICS / REPORT --------------------------------
flags <- diag[!diag$stable | is.na(diag$stable),]
write.csv(flags,paste0(prefix,"_unresolved_mcmc.csv"),row.names=FALSE)
cat("\nFINAL 500-REPETITION SIMULATION COMPLETE\n")
cat("Rows in summary:",nrow(summary_table),
    " | total robust fits:",nrow(diag),"\n")
cat("Initial MCMC flags:",sum(diag$initially_flagged),
    " | unresolved after refits:",nrow(flags),"\n")
cat("Maximum final monitored split Rhat:",
    max(diag[,c("rhat_mu","rhat_tau","rhat_top_contrast")],na.rm=TRUE),"\n")
cat("Maximum chain-mean range:",max(diag$max_chain_mean_range),"\n")
cat("Maximum normal tau-grid upper edge mass:",max(reps$normal_edge_mass),"\n")
cat("\nSummary:\n")
print(summary_table[,c("scenario","method","mse","mse_true_top5",
                      "mse_other48","regret","accuracy","near_05")],
      row.names=FALSE,digits=4)
cat("\nPaired robustness comparisons:\n")
print(subset(paired_table,alternative %in% methods[3:4] &
             metric %in% c("mse_reduction","regret_reduction","near_05_gain")),
      row.names=FALSE,digits=4)
if(nrow(flags)>0L)
  cat("\nWARNING:",nrow(flags),
      "robust fits remain flagged; inspect *_unresolved_mcmc.csv.\n")
cat("\nOutputs saved with prefix:",prefix,"\n")
