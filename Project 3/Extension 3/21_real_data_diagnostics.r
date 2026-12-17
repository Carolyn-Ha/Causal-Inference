# ============================================================
# 21_real_data_decisions_and_ppc.R
# Milkman et al. (2021) extension: three real-data investigations
#   A. Pairwise comparisons among top 5 interventions
#   B. Posterior expected regret + near-optimal probabilities
#   C. Posterior predictive checks of the normal hierarchy
# Base R only. Uses exactly the original 53-effect covariance.
# Output prefix: step11_real_data_*
# ============================================================

set.seed(6165)
input_rds <- 'milkman_beta_covariance.rds'
input_csv <- 'milkman_exact_treatment_effects.csv'
existing_draws <- 'full_bayes_posterior_draws.rds'
new_draws <- 'step11_normal_posterior_draws.rds'

if (!file.exists(input_rds) || !file.exists(input_csv)) {
  stop('Put milkman_beta_covariance.rds and milkman_exact_treatment_effects.csv in your working directory: ', getwd())
}
obj <- readRDS(input_rds)
b <- as.numeric(obj$beta)
terms <- names(obj$beta)
S <- as.matrix(obj$Sigma)
d <- read.csv(input_csv, check.names = FALSE, stringsAsFactors = FALSE)
d <- d[match(terms, d$term), , drop = FALSE]
n <- length(b)
stopifnot(n == 53L, !anyNA(d$term), !anyDuplicated(terms),
          identical(dim(S), c(n,n)), all(is.finite(S)),
          max(abs(S-t(S))) < 1e-8, max(abs(b-d$beta_hat)) < 1e-7)
Uobs <- chol(S)
name <- d$intervention

# -----------------------------------------------
# Load existing joint full-Bayes posterior draws if available.
# Otherwise regenerate using same full-normal hierarchy:
# mu ~ N(0,.5^2), tau ~ half-N(.15), beta_j|mu,tau ~ N(mu,tau^2).
# tau is integrated numerically; beta and mu drawn conditionally.
# -----------------------------------------------
load_valid <- function(path) {
  if (!file.exists(path)) return(NULL)
  x <- readRDS(path)
  if (is.null(x$beta_draws) || is.null(x$term) ||
      !identical(as.character(x$term), terms) ||
      !is.matrix(x$beta_draws) || ncol(x$beta_draws) != n ||
      nrow(x$beta_draws) < 5000L ||
      length(x$mu_draws) != nrow(x$beta_draws) ||
      length(x$tau_draws) != nrow(x$beta_draws) ||
      !all(is.finite(x$beta_draws))) return(NULL)
  # Avoid silently reusing a different model's draws.
  if (!is.null(x$prior)) {
    if (!isTRUE(all.equal(x$prior$m0, 0)) ||
        !isTRUE(all.equal(x$prior$sd_mu, .5)) ||
        !isTRUE(all.equal(x$prior$sd_tau, .15))) return(NULL)
  }
  x
}
post <- load_valid(new_draws)
if (is.null(post)) post <- load_valid(existing_draws)

if (is.null(post)) {
  cat('No compatible posterior draws found. Generating 20,000 joint draws...\n')
  N <- 20000L; m0 <- 0; sd_mu <- .5; sd_tau <- .15
  I <- diag(n); one <- rep(1,n)
  grid <- seq(.0005, .5005, by=.001)
  cholsolve <- function(U,x) backsolve(U,forwardsolve(t(U),x))
  lmarg <- vapply(grid, function(tau) {
    C <- S + tau^2*I + sd_mu^2*tcrossprod(one)
    U <- chol(C)
    z <- b-m0*one
    -.5*(2*sum(log(diag(U))) + sum(z*cholsolve(U,z)))
  }, numeric(1))
  lp <- lmarg-.5*(grid/sd_tau)^2
  w <- exp(lp-max(lp)); w <- w/sum(w)
  if (sum(tail(w,5)) > .001) stop('Tau grid truncation: increase its upper bound')
  chosen <- sample.int(length(grid),N,replace=TRUE,prob=w)
  mu_draws <- numeric(N)
  draws <- matrix(NA_real_,N,n)
  for (g in unique(chosen)) {
    ii <- which(chosen == g)
    tau <- grid[g]
    U <- chol(S+tau^2*I)
    ain1 <- cholsolve(U,one)
    ainb <- cholsolve(U,b)
    vm <- 1/(1/sd_mu^2+sum(ain1))
    mm <- vm*(m0/sd_mu^2+sum(ainb))
    mu_draws[ii] <- rnorm(length(ii),mm,sqrt(vm))
    ainv <- cholsolve(U,I)
    V <- tau^2*I-tau^4*ainv
    V <- (V+t(V))/2
    Ub <- chol(V)
    means <- outer(mu_draws[ii],rep(1,n)) +
      tau^2*(matrix(ainb,length(ii),n,byrow=TRUE)-outer(mu_draws[ii],ain1))
    draws[ii,] <- means + matrix(rnorm(length(ii)*n),length(ii),n)%*%Ub
  }
  post <- list(beta_draws=draws,mu_draws=mu_draws,
               tau_draws=grid[chosen], term=terms,
               intervention=name,
               prior=list(m0=m0,sd_mu=sd_mu,sd_tau=sd_tau))
  saveRDS(post,new_draws)
  cat('Saved new draws:',new_draws,'\n')
} else {
  cat('Reusing existing compatible full-Bayes draws.\n')
}
B <- as.matrix(post$beta_draws)
N <- nrow(B)
stopifnot(ncol(B)==n)
postmean <- colMeans(B)
raw_winner <- which.max(b)
ord <- order(-postmean)
top5 <- ord[seq_len(5)]
top10 <- ord[seq_len(10)]
cat('Posterior joint draws:',N,'\n')
cat('Original winner:',name[raw_winner],'\n')
cat('Posterior-mean winner:',name[top5[1]],'\n')

# A. PAIRWISE comparisons among 5 highest posterior means
# P(beta_i > beta_j), posterior mean difference and 95% CrI.
P <- matrix(NA_real_,5,5,dimnames=list(name[top5],name[top5]))
for (i in 1:5) for (j in 1:5) {
  P[i,j] <- if (i==j) NA_real_ else mean(B[,top5[i]] > B[,top5[j]])
}
pairs <- list()
for (i in 1:4) for (j in (i+1):5) {
  delta <- B[,top5[i]] - B[,top5[j]]
  pairs[[length(pairs)+1]] <- data.frame(
    first=name[top5[i]],second=name[top5[j]],
    difference_mean=mean(delta),
    difference_lower95=unname(quantile(delta,.025)),
    difference_upper95=unname(quantile(delta,.975)),
    probability_first_better=mean(delta>0))
}
pair_table <- do.call(rbind,pairs)
write.csv(pair_table,'step11_real_data_pairwise_top5.csv',row.names=FALSE)
write.csv(data.frame(intervention=name[top5],P,check.names=FALSE),
          'step11_real_data_pairwise_matrix.csv',row.names=FALSE)

# Compact colored matrix with numbers for the 5 top interventions.
png('step11_real_data_pairwise_top5.png',width=1250,height=1050,res=145)
par(mar=c(13,16,4,3))
Z <- P; diag(Z) <- .5
image(seq_len(5),seq_len(5),t(Z[5:1,,drop=FALSE]),
      zlim=c(0,1),col=colorRampPalette(c('#ba4c49','white','#24766d'))(101),
      axes=FALSE,xlab='',ylab='',main='Posterior P(row intervention > column intervention)')
axis(1,at=1:5,labels=paste0(1:5,'. ',substr(name[top5],1,23)),las=2,cex.axis=.73)
axis(2,at=1:5,labels=paste0(5:1,'. ',substr(name[top5[5:1]],1,29)),las=2,cex.axis=.75)
for (i in 1:5) for (j in 1:5) {
  text(j,6-i,if (i==j) '\u2014' else sprintf('%.2f',P[i,j]),cex=1.05)
}
mtext('Row wins versus column; 0.50 means roughly even odds',side=1,line=10,cex=.85)
dev.off()

# B. Posterior decision metrics (simultaneous JOINT draws)
max_each <- apply(B,1,max)
winner_each <- max.col(B,ties.method='first')
eps <- c(0,.01,.02,.05)
regret <- -sweep(B,1,max_each,'-')  # max(beta) - beta_j, not beta_j - max(beta)
stopifnot(min(regret) >= -1e-10)
res <- data.frame(intervention=name,term=terms,
                  raw_effect=b,posterior_mean=postmean,
                  raw_rank=rank(-b,ties.method='min'),
                  bayes_rank=rank(-postmean,ties.method='min'),
                  probability_best=tabulate(winner_each,nbins=n)/N,
                  expected_regret=colMeans(regret),
                  posterior_regret_lower95=apply(regret,2,quantile,.025),
                  posterior_regret_upper95=apply(regret,2,quantile,.975))
for (e in eps) {
  lbl <- paste0('p_within_',sprintf('%02d',round(e*100)))
  res[[lbl]] <- colMeans(regret <= e+1e-12)
}
# For any posterior distribution, expected regrets differ only by posterior means.
stopifnot(max(abs(res$expected_regret-(mean(max_each)-postmean)))<1e-8)
res <- res[order(-res$posterior_mean),,drop=FALSE]
write.csv(res,'step11_real_data_posterior_decisions.csv',row.names=FALSE)

# Regret vs probability within 0.05 for top 10 by posterior mean.
top <- res[seq_len(10),,drop=FALSE]
png('step11_real_data_decisions.png',width=1450,height=930,res=145)
par(mfrow=c(1,2),mar=c(5,14,4,1),oma=c(0,0,0,0))
barplot(rev(top$expected_regret),names.arg=rev(substr(top$intervention,1,31)),
        horiz=TRUE,las=1,col='gray55',border=NA,cex.names=.7,
        main='Posterior expected regret',xlab='Additional weekly visits lost')
barplot(rev(top$p_within_05),names.arg=rev(substr(top$intervention,1,31)),
        horiz=TRUE,las=1,col='#337e85',border=NA,cex.names=.7,
        main='Probability within 0.05 of best',xlab='Posterior probability',xlim=c(0,1))
dev.off()

# C. Posterior predictive checks.
# Generate new noisy estimates yrep using the fitted posterior:
#    beta_rep | mu,tau ~ iid N(mu,tau^2)
#    yrep | beta_rep ~ N(beta_rep, S)
# The observed data are the original y=b (not shrinkage estimates).
# Statistics are pre-specified global features of the 53 estimates.
stat_fun <- function(x) {
  xs <- sort(x,decreasing=TRUE)
  c(sd=sd(x),maximum=max(x),max_minus_second=xs[1]-xs[2],
    top5_average=mean(xs[1:5]), range=max(x)-min(x))
}
obs_stat <- stat_fun(b)
M <- min(3000L,N)
ind <- sample.int(N,M,replace=FALSE)
rep_stat <- matrix(NA_real_,M,length(obs_stat),dimnames=list(NULL,names(obs_stat)))
for (i in seq_len(M)) {
  k <- ind[i]
  beta_rep <- rnorm(n,mean=post$mu_draws[k],sd=post$tau_draws[k])
  yrep <- beta_rep + as.numeric(rnorm(n)%*%Uobs)
  rep_stat[i,] <- stat_fun(yrep)
}
ppc <- data.frame(statistic=names(obs_stat),observed=as.numeric(obs_stat),
  predictive_mean=colMeans(rep_stat),
  predictive_lower95=apply(rep_stat,2,quantile,.025),
  predictive_upper95=apply(rep_stat,2,quantile,.975),
  ppc_upper_tail=colMeans(sweep(rep_stat,2,obs_stat,'>=') == TRUE),
  row.names=NULL)
# posterior predictive p-values here are model checks, not classical p-values.
write.csv(ppc,'step11_real_data_posterior_predictive_checks.csv',row.names=FALSE)
png('step11_real_data_ppc.png',width=1450,height=1120,res=145)
par(mfrow=c(2,3),mar=c(4.5,4.5,3,1))
for (j in seq_along(obs_stat)) {
  hist(rep_stat[,j],breaks=35,col='gray80',border='white',
       main=gsub('_',' ',names(obs_stat)[j]),xlab='Replicated noisy coefficient statistic')
  abline(v=obs_stat[j],col='#bb442f',lwd=2.5)
  legend('topright',legend='Observed',col='#bb442f',lwd=2,bty='n',cex=.8)
}
plot.new();text(.5,.6,'Posterior predictive checks',cex=1.3)
text(.5,.43,'Observed statistic = red line',cex=.9)
dev.off()

cat('\nPART A: Top-five pairwise comparisons\n')
print(pair_table,row.names=FALSE,digits=3)
cat('\nPART B: Decision quantities (top 10)\n')
print(top[,c('intervention','posterior_mean','probability_best',
             'expected_regret','p_within_02','p_within_05')],row.names=FALSE,digits=4)
cat('\nOriginal raw winner\n')
print(res[res$term==terms[raw_winner],c('intervention','posterior_mean',
                 'probability_best','expected_regret','p_within_05')],row.names=FALSE)
cat('\nPART C: Posterior predictive checks\n')
print(ppc,row.names=FALSE,digits=4)
cat('\nInterpret PPC upper-tail proportions descriptively, not as formal hypothesis-test p-values.\n')
cat('All Step 11 outputs saved in:',normalizePath(getwd()),'\n')
