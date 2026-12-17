# ============================================================================
# MILKMAN EXTENSION: two-MEAN Gaussian mixture prior
# Paired comparison against completed Step 19 (500 studies per scenario)
# Scenarios: Normal truth and Three standouts only.
# One new Bayesian model is fit; all four old estimates are REUSED as given.
#
# Likelihood: y | beta ~ N_53(beta, Sigma) (full correlated Sigma)
# Prior: beta_j | z_j, mu0,mu1,tau ~ N(mu[z_j], tau^2)
#        z_j | pi ~ Bernoulli(pi), pi ~ Beta(2,18)
#        mu0 ~ N(0,0.5^2), mu1 ~ N(0,0.5^2), mu0 < mu1
#        tau ~ HalfNormal(0.15)
# Both latent groups have the SAME within-group SD; their MEANS differ.
# Here z=1 means a higher-mean class, NOT a known standout assignment.
#
# Sampler: Gibbs for ordered group means, pi, latent labels (collapsed
#          over beta); slice for tau (collapsed over beta); posterior
#          beta means Rao-Blackwellized analytically.
#
# Run from the project directory containing:
#  - milkman_beta_covariance.rds
#  - step9_robust_priors_500_intervention_level.csv
#
# Resumable per-study checkpoint files. Run entire script again to resume.
# Requires BASE R only. No model from Step 19 is refitted.
# ============================================================================

# --------------------------- SETTINGS -------------------------------------
scenarios <- c("Normal truth", "Three standouts")
n_reps <- 500L
n_chains <- 2L
n_iter <- 2000L
burn <- 700L
rhat_limit <- 1.01
refit_flagged <- TRUE
refit_n_chains <- 3L
refit_n_iter <- 6500L
refit_burn <- 2000L

# Keep these settings fixed when resuming checkpoints.
prior_mu_sd <- 0.5
prior_tau_sd <- 0.15
pi_a <- 2
pi_b <- 18
slice_width <- 0.30
slice_max_steps <- 30L
eta_bounds <- log(c(1e-5, 1.5))

prefix <- "step10_two_mean_mixture_500"
ckpt_dir <- paste0(prefix, "_checkpoints")
source_csv <- "step9_robust_priors_500_intervention_level.csv"
stopifnot(n_reps == 500L, n_iter > burn, refit_n_iter > refit_burn,
          n_chains >= 2L, refit_n_chains >= 2L)

# --------------------------- INPUT DATA -----------------------------------
if (!file.exists(source_csv)) stop("Cannot find ", source_csv,
                                    ". Put this script in your project folder.")
if (!file.exists("milkman_beta_covariance.rds"))
  stop("Cannot find milkman_beta_covariance.rds")
obj <- readRDS("milkman_beta_covariance.rds")
S <- as.matrix(obj$Sigma)
K <- length(obj$beta)
stopifnot(K == 53L, identical(dim(S),c(K,K)),
          max(abs(S-t(S))) < 1e-8, all(is.finite(S)))
eig <- eigen(S, symmetric=TRUE)
stopifnot(min(eig$values)>0)
Q <- eig$vectors
lam <- eig$values
ones <- rep(1,K)

input <- read.csv(source_csv, stringsAsFactors=FALSE)
required <- c("scenario","repetition","intervention","truth","raw",
              "normal","student_t","mixture")
if(!all(required %in% names(input)))
  stop("Missing CSV columns: ",paste(setdiff(required,names(input)),collapse=", "))
input <- input[input$scenario %in% scenarios,,drop=FALSE]
input <- input[order(match(input$scenario,scenarios),input$repetition,
                     input$intervention),,drop=FALSE]
if (nrow(input)!=length(scenarios)*n_reps*K)
  stop("Unexpected input row count: ",nrow(input))
if (any(!is.finite(as.matrix(input[,c("truth","raw","normal","student_t","mixture")]))))
  stop("Nonfinite values in Step 19 input")
for(sc in scenarios) {
  z <- input[input$scenario==sc,,drop=FALSE]
  if(!identical(sort(unique(z$repetition)),seq_len(n_reps)))
    stop("Missing repetitions for ",sc)
  for(r in seq_len(n_reps)) {
    d <- z[z$repetition==r,,drop=FALSE]
    if(!identical(as.integer(d$intervention),seq_len(K)))
      stop("Malformed intervention IDs: ",sc," repetition ",r)
  }
}
# The data are already the EXACT paired simulated observations from Step 19.
# We do not call generate_truth() or regenerate sampling errors.

# --------------------------- UTILITIES ------------------------------------
split_rhat <- function(chains) {
  n <- floor(min(lengths(chains))/2)
  if(n < 4L) return(NA_real_)
  halves <- do.call(rbind,lapply(chains,function(x)
    rbind(x[seq_len(n)],tail(x,n))))
  W <- mean(apply(halves,1,var))
  if(!is.finite(W)) return(NA_real_)
  if(W<=0) {
    # A constant discrete trace has no conventional variance ratio.
    # Agreement across all halves is harmless; disagreement is flagged.
    return(if(max(halves)==min(halves)) 1.0 else Inf)
  }
  B <- n*var(rowMeans(halves))
  sqrt((((n-1)/n)*W+B/n)/W)
}

slice1d <- function(x,logf) {
  lev <- logf(x)-rexp(1)
  left <- x-runif(1)*slice_width
  right <- left+slice_width
  j <- floor(runif(1)*slice_max_steps)
  k <- slice_max_steps-1L-j
  while(j>0L && left>eta_bounds[1] && logf(left)>lev) {
    left <- left-slice_width; j <- j-1L
  }
  while(k>0L && right<eta_bounds[2] && logf(right)>lev) {
    right <- right+slice_width; k <- k-1L
  }
  left <- max(left,eta_bounds[1]); right <- min(right,eta_bounds[2])
  for(a in seq_len(300L)) {
    p <- runif(1,left,right)
    if(logf(p)>=lev) return(p)
    if(p<x) left <- p else right <- p
  }
  stop("Slice-sampling update did not find acceptable point")
}

# Draw ordered mu0 < mu1 from a 2D Gaussian, exactly (no rejection loops).
# If d=mu1-mu0, draw d~truncated normal above 0; then mu0|d.
draw_ordered_means <- function(post_mean,post_cov) {
  dm <- post_mean[2]-post_mean[1]
  vd <- post_cov[1,1]+post_cov[2,2]-2*post_cov[1,2]
  sd_d <- sqrt(max(vd,1e-16))
  # Conditional d>0, with a numerically stable left-tail construction.
  pleft <- pnorm(dm/sd_d)
  if(pleft<=0) {
    # Extreme tails: use exponential rejection on a standardized normal
    # truncated above a large positive threshold (Robert 1995 scheme).
    a <- -dm/sd_d
    alpha <- (a+sqrt(a^2+4))/2
    repeat {
      e <- rexp(1,rate=alpha)+a
      if(runif(1)<=exp(-0.5*(e-alpha)^2)) break
    }
    d <- dm+sd_d*e
  } else {
    d <- dm-sd_d*qnorm(runif(1,min=.Machine$double.eps,max=1)*pleft)
  }
  if (!is.finite(d) || d<=0) stop("Nonpositive mean separation")
  cov0d <- post_cov[1,2]-post_cov[1,1]
  cmean <- post_mean[1]+cov0d/vd*(d-dm)
  cvar <- max(post_cov[1,1]-cov0d^2/vd,0)
  mu0 <- rnorm(1,cmean,sqrt(cvar))
  c(mu0,mu0+d)
}

# ---------------------- TWO-MEAN POSTERIOR SAMPLER -----------------------
# Integrating beta gives y | z,mu,tau ~ N(X_z mu, S + tau^2 I).
# Eigenstructure of S makes tau slice updates cheap and avoids a fresh
# Cholesky decomposition for each density evaluation.
make_fitter <- function(y) {
  qy <- as.vector(crossprod(Q,y))
  function(seed,iters,discard) {
    set.seed(seed)
    n_kept <- iters-discard
    if(n_kept<=0L) stop("No retained MCMC draws")
    z <- as.integer(rank(y,ties.method="first")>K*0.9)
    pi <- 0.1
    mu <- c(mean(y),mean(y)+0.06)
    tau <- 0.05
    eta <- log(tau)
    effect_sum <- numeric(K)
    p_high_sum <- numeric(K)
    trace <- matrix(NA_real_,nrow=n_kept,ncol=6L,
                    dimnames=list(NULL,c("mu0","gap","tau","pi",
                                         "n_high","top_contrast")))
    top_idx <- order(y,decreasing=TRUE)[1:2]

    for(it in seq_len(iters)) {
      # Gibbs: tau | z,mu,y; beta has been integrated out.
      means <- mu[1]+z*(mu[2]-mu[1])
      qr <- qy-as.vector(crossprod(Q,means))
      log_density_eta <- function(e) {
        if(!is.finite(e) || e<=eta_bounds[1] || e>=eta_bounds[2])
          return(-Inf)
        t2 <- exp(2*e)
        v <- lam+t2
        -0.5*(sum(log(v))+sum(qr^2/v))-
          t2/(2*prior_tau_sd^2)+e
      }
      eta <- slice1d(eta,log_density_eta)
      tau <- exp(eta)
      inv_eig <- 1/(lam+tau^2)

      # Gaussian posterior of mu=(mu0,mu1) before enforcing mu0<mu1.
      X <- cbind(1-z,z)
      qX <- crossprod(Q,X)
      WX <- Q %*% sweep(qX,1,inv_eig,"*")
      G <- crossprod(X,WX)+diag(1/prior_mu_sd^2,2L)
      C <- solve(G)
      m <- as.vector(C %*% crossprod(X,Q %*% (inv_eig*qy)))
      mu <- draw_ordered_means(m,C)
      gap <- mu[2]-mu[1]

      # Latent assignments z_j | y,z_-j,mu,pi,tau, integrating beta.
      # V^{-1} is the SAME for all allocations because shared within-SD.
      # Efficiently update q = V^{-1}(y - current_mean) after each flip.
      W <- tcrossprod(sweep(Q,2,inv_eig,"*"),Q)
      means <- mu[1]+z*gap
      q <- as.vector(W %*% (y-means))
      ww <- diag(W)
      for(j in sample.int(K)) {
        # Residual if z_j is temporarily set to zero:
        q0 <- q[j]+z[j]*gap*ww[j]
        log_odds <- qlogis(pi)+gap*q0-0.5*gap^2*ww[j]
        new_z <- as.integer(runif(1)<plogis(log_odds))
        if(new_z!=z[j]) {
          q <- q-(new_z-z[j])*gap*W[,j]
          z[j] <- new_z
        }
      }
      pi <- rbeta(1,pi_a+sum(z),pi_b+K-sum(z))

      # Rao-Blackwell posterior effect mean conditional on (z,mu,tau,y).
      # beta|y,z,mu,tau has expectation:
      #   mean + tau^2*(S+tau^2 I)^-1*(y-mean).
      means <- mu[1]+z*gap
      if(it>discard) {
        post_beta <- as.vector(means+tau^2*(W %*% (y-means)))
        idx <- it-discard
        effect_sum <- effect_sum+post_beta
        p_high_sum <- p_high_sum+z
        trace[idx,] <- c(mu[1],gap,tau,pi,sum(z),
                         post_beta[top_idx[1]]-post_beta[top_idx[2]])
      }
    }
    list(beta_mean=effect_sum/n_kept,
         p_high=p_high_sum/n_kept,trace=trace)
  }
}

fit_study <- function(y,sc_index,rep_id) {
  fit <- make_fitter(y)
  do_attempt <- function(attempt) {
    n <- if(attempt==0L) n_chains else refit_n_chains
    ni <- if(attempt==0L) n_iter else refit_n_iter
    burn_i <- if(attempt==0L) burn else refit_burn
    chains <- lapply(seq_len(n),function(ch) {
      # Unique seed for every scenario/study/chain/attempt.
      seed <- as.integer(5000000L+sc_index*100000L+rep_id*100L+
                           attempt*10L+ch)
      fit(seed,ni,burn_i)
    })
    means <- do.call(cbind,lapply(chains,`[[`,"beta_mean"))
    probs <- do.call(cbind,lapply(chains,`[[`,"p_high"))
    rhat <- vapply(seq_len(6L),function(i)
      split_rhat(lapply(chains,function(c)c$trace[,i])),numeric(1))
    names(rhat) <- colnames(chains[[1]]$trace)
    max_diff <- max(apply(means,1,function(v) diff(range(v))))
    stable <- all(is.finite(rhat)) && all(rhat<=rhat_limit)
    list(estimate=rowMeans(means),p_high=rowMeans(probs),
         diagnostic=data.frame(attempt=attempt,chains=n,iterations=ni,
           burnin=burn_i,rhat_mu0=rhat["mu0"],rhat_gap=rhat["gap"],
           rhat_tau=rhat["tau"],rhat_pi=rhat["pi"],
           rhat_n_high=rhat["n_high"],
           rhat_top_contrast=rhat["top_contrast"],
           max_chain_mean_range=max_diff,stable=stable,
           row.names=NULL))
  }
  first <- do_attempt(0L)
  last <- first
  if(!first$diagnostic$stable && refit_flagged) {
    cat("  Refit flagged: ",scenarios[sc_index]," study ",rep_id,"\n",sep="")
    last <- do_attempt(1L)
  }
  last$diagnostic$initially_flagged <- !first$diagnostic$stable
  last$diagnostic$initial_max_rhat <- if(all(is.finite(
    unlist(first$diagnostic[grep("^rhat_",names(first$diagnostic))],use.names=FALSE))))
    max(unlist(first$diagnostic[grep("^rhat_",names(first$diagnostic))],use.names=FALSE)) else NA_real_
  last
}

# -------------------- CHECKPOINT VALIDATION -------------------------------
if(!dir.exists(ckpt_dir)) dir.create(ckpt_dir,recursive=TRUE)
config <- list(scenarios=scenarios,n_reps=n_reps,S=S,
  prior_mu_sd=prior_mu_sd,prior_tau_sd=prior_tau_sd,
  pi_a=pi_a,pi_b=pi_b,
  n_chains=n_chains,n_iter=n_iter,burn=burn,
  refit_n_chains=refit_n_chains,refit_n_iter=refit_n_iter,
  refit_burn=refit_burn,rhat_limit=rhat_limit,
  refit_flagged=refit_flagged,slice_width=slice_width,
  slice_max_steps=slice_max_steps,eta_bounds=eta_bounds,
  sampler_version="two_mean_collapsed_v1")
conf_path <- file.path(ckpt_dir,"config.rds")
if(file.exists(conf_path)) {
  if(!identical(readRDS(conf_path),config))
    stop("Checkpoint configuration mismatch. Choose a fresh prefix/folder.")
} else saveRDS(config,conf_path)

study_file <- function(si,r) file.path(ckpt_dir,
                                     sprintf("study_%d_%04d.rds",si,r))
save_atomic <- function(x,path) {
  tmp <- paste0(path,".tmp")
  saveRDS(x,tmp)
  if(!file.rename(tmp,path)) stop("Unable to save checkpoint: ",path)
}

# --------------------------- RUN / RESUME ---------------------------------
cat("Two-mean mixture paired study: ",length(scenarios)*n_reps,
    " datasets, one NEW Bayesian model.\n",sep="")
cat("All previously fitted models are loaded from Step 19.\n")
completed <- 0L
for(si in seq_along(scenarios)) {
  sc <- scenarios[si]
  for(r in seq_len(n_reps)) {
    f <- study_file(si,r)
    if(!file.exists(f)) {
      d <- input[input$scenario==sc & input$repetition==r,,drop=FALSE]
      y <- d$raw
      ans <- fit_study(y,si,r)
      stopifnot(length(ans$estimate)==K,all(is.finite(ans$estimate)))
      ans$scenario <- sc; ans$repetition <- r
      save_atomic(ans,f)
    } else {
      z <- readRDS(f)
      if(!identical(z$scenario,sc) || z$repetition != r ||
         length(z$estimate)!=K) stop("Bad checkpoint: ",f)
    }
    completed <- completed+1L
    if(completed%%10L==0L) cat("Completed ",completed," / ",
      length(scenarios)*n_reps," paired studies\n",sep="")
  }
}

# --------------------------- MERGE OUTPUTS -------------------------------
methods <- c("Raw regression","Normal Bayes","Student-t Bayes",
             "Scale-mixture Bayes","Two-mean mixture Bayes")
metric_names <- c("mse","mse_true_top5","mse_other48",
  "mse_three_standouts","mse_fifty_ordinary","true_winner_bias",
  "regret","accuracy","selected_top5","selected_bias",
  "top_two_correct_order","near_00","near_01","near_02","near_05")
rows <- vector("list",length(scenarios)*n_reps*length(methods))
effect_rows <- vector("list",length(scenarios)*n_reps)
diag_rows <- vector("list",length(scenarios)*n_reps)
idx <- 0L; di <- 0L
for(si in seq_along(scenarios)) for(r in seq_len(n_reps)) {
  sc <- scenarios[si]
  d <- input[input$scenario==sc & input$repetition==r,,drop=FALSE]
  new <- readRDS(study_file(si,r))
  truth <- d$truth
  estimates <- cbind(d$raw,d$normal,d$student_t,d$mixture,new$estimate)
  colnames(estimates) <- methods
  ord <- order(truth,decreasing=TRUE)
  top5 <- ord[1:5]
  other48 <- setdiff(seq_len(K),top5)
  standouts <- if(sc=="Three standouts") which(truth>0.163+1e-10) else integer(0)
  ordinary <- if(sc=="Three standouts") setdiff(seq_len(K),standouts) else integer(0)
  if(sc=="Three standouts") stopifnot(length(standouts)==3L)
  di <- di+1L
  effect_rows[[di]] <- data.frame(scenario=sc,repetition=r,
    intervention=d$intervention,truth=truth,raw=d$raw,normal=d$normal,
    student_t=d$student_t,mixture=d$mixture,
    two_mean=new$estimate,prob_high_group=new$p_high)
  dd <- new$diagnostic; dd$scenario <- sc; dd$repetition <- r
  diag_rows[[di]] <- dd
  for(j in seq_along(methods)) {
    z <- estimates[,j]
    sel <- which.max(z)
    reg <- max(truth)-truth[sel]
    idx <- idx+1L
    rows[[idx]] <- data.frame(scenario=sc,repetition=r,method=methods[j],
      mse=mean((z-truth)^2),
      mse_true_top5=mean((z[top5]-truth[top5])^2),
      mse_other48=mean((z[other48]-truth[other48])^2),
      mse_three_standouts=if(length(standouts)) mean((z[standouts]-truth[standouts])^2) else NA_real_,
      mse_fifty_ordinary=if(length(ordinary)) mean((z[ordinary]-truth[ordinary])^2) else NA_real_,
      true_winner_bias=z[ord[1]]-truth[ord[1]],
      regret=reg,accuracy=as.numeric(sel==ord[1]),
      selected_top5=as.numeric(sel %in% top5),
      selected_bias=z[sel]-truth[sel],
      top_two_correct_order=as.numeric(z[ord[1]]>z[ord[2]]),
      near_00=as.numeric(reg<=1e-10),
      near_01=as.numeric(reg<=0.01+1e-10),
      near_02=as.numeric(reg<=0.02+1e-10),
      near_05=as.numeric(reg<=0.05+1e-10))
  }
}
reps <- do.call(rbind,rows)
diags <- do.call(rbind,diag_rows)
effects <- do.call(rbind,effect_rows)
stopifnot(nrow(reps)==length(scenarios)*n_reps*length(methods),
 nrow(diags)==length(scenarios)*n_reps,
 all(abs(reps$mse-(5*reps$mse_true_top5+48*reps$mse_other48)/53)<1e-9))

write.csv(reps,paste0(prefix,"_repetitions.csv"),row.names=FALSE)
write.csv(effects,paste0(prefix,"_intervention_level.csv"),row.names=FALSE)
write.csv(diags,paste0(prefix,"_diagnostics.csv"),row.names=FALSE)
write.csv(diags[!diags$stable,,drop=FALSE],
          paste0(prefix,"_unresolved_mcmc.csv"),row.names=FALSE)

summarize_method <- function(d) {
  ret <- d[1,c("scenario","method")]
  ret$n_reps <- nrow(d)
  for(nm in metric_names) {
    x <- d[[nm]]
    ret[[nm]] <- if(all(is.na(x))) NA_real_ else mean(x,na.rm=TRUE)
    ret[[paste0("mcse_",nm)]] <- if(all(is.na(x))) NA_real_ else
      sd(x,na.rm=TRUE)/sqrt(sum(is.finite(x)))
  }
  ret
}
split_groups <- split(reps,interaction(reps$scenario,reps$method,drop=TRUE))
summary_table <- do.call(rbind,lapply(split_groups,summarize_method))
summary_table <- summary_table[order(match(summary_table$scenario,scenarios),
                                     match(summary_table$method,methods)),]
rownames(summary_table) <- NULL
write.csv(summary_table,paste0(prefix,"_summary.csv"),row.names=FALSE)

# Paired normal-Bayes vs new model, and scale-mixture vs new model.
# Positive d favors the NEW model, except for bias where lower absolute
# individual-study estimation error is preferred.
paired <- list(); zidx <- 0L
metrics <- c("mse","mse_true_top5","mse_other48",
             "mse_three_standouts","mse_fifty_ordinary",
             "regret","accuracy","selected_top5","near_05",
             "true_winner_bias")
for(sc in scenarios) for(ref in methods[2:4]) {
  old <- subset(reps,scenario==sc & method==ref)
  new <- subset(reps,scenario==sc & method=="Two-mean mixture Bayes")
  old <- old[order(old$repetition),]
  new <- new[order(new$repetition),]
  stopifnot(identical(old$repetition,new$repetition))
  for(metric in metrics) {
    if(all(is.na(old[[metric]]))) next
    if(metric=="true_winner_bias") {
      delta <- abs(old[[metric]])-abs(new[[metric]])
    } else if(metric %in% c("accuracy","selected_top5","near_05")) {
      delta <- new[[metric]]-old[[metric]]
    } else delta <- old[[metric]]-new[[metric]]
    avg <- mean(delta); se <- sd(delta)/sqrt(length(delta))
    zidx <- zidx+1L
    paired[[zidx]] <- data.frame(scenario=sc,old_model=ref,
      new_model="Two-mean mixture Bayes",metric=metric,
      improvement=avg,mcse=se,lower95=avg-1.96*se,
      upper95=avg+1.96*se,n_reps=length(delta))
  }
}
paired_table <- do.call(rbind,paired)
write.csv(paired_table,paste0(prefix,"_paired.csv"),row.names=FALSE)

cat("\nTWO-MEAN MIXTURE SIMULATION FINISHED\n")
cat("Initial MCMC flags: ",sum(diags$initially_flagged),"\n",sep="")
cat("Unresolved fits: ",sum(!diags$stable),"\n",sep="")
cat("Largest final split Rhat: ",
    max(unlist(diags[grep("^rhat_",names(diags))]),na.rm=TRUE),"\n",sep="")
cat("Largest between-chain effect-mean range: ",
    max(diags$max_chain_mean_range),"\n",sep="")
cat("\nSummary:\n")
print(summary_table[,c("scenario","method","mse","mse_three_standouts",
  "mse_fifty_ordinary","true_winner_bias","accuracy","regret","near_05")],
  row.names=FALSE,digits=5)
cat("\nPaired differences (positive favors the new two-mean model):\n")
print(subset(paired_table,old_model=="Normal Bayes" &
  metric %in% c("mse","mse_three_standouts","accuracy","regret","near_05")),
  row.names=FALSE,digits=5)
cat("\nOutputs saved with prefix: ",prefix,"\n",sep="")
