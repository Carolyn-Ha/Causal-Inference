# ================================================================
# 22_presentation_figures.R
# Milkman et al. (2021) extension: revised six-slide figures
# Base R only. No model fitting and no MCMC needed.
# Run from the Milkman Extension folder in Positron, or setwd() there.
# Outputs: presentation_figures/slide1...slide6, ranking CSV,
#          and bonus decision/simulation-design figures. No model fits.
# ================================================================

# ---- 0. Input files and style ----------------------------------
needed <- c(
  'milkman_exact_treatment_effects.csv',
  'step11_real_data_posterior_decisions.csv',
  'step11_real_data_pairwise_matrix.csv',
  'step8_repaired_mcmc_student_t_treatments.csv',
  'step8_repaired_mcmc_mixture_treatments.csv',
  'step9_robust_priors_500_summary.csv',
  'step10_two_mean_mixture_500_summary.csv'
)
missing <- needed[!file.exists(needed)]
if (length(missing)) {
  stop('Missing files in ', getwd(), ':\n  ', paste(missing, collapse='\n  '),
       '\nSet your working directory to your Milkman Extension folder.')
}

out <- 'presentation_figures'
dir.create(out, showWarnings=FALSE, recursive=TRUE)
navy <- '#21364B'; muted <- '#5D6B78'; gridcol <- '#E8EDF0'
raw_col <- '#909AA4'; normal_col <- '#2D6991'; t_col <- '#D39B4F'
scale_col <- '#359A91'; two_col <- '#8668AA'
method_order <- c('Raw regression', 'Normal Bayes', 'Student-t Bayes',
                  'Scale-mixture Bayes','Two-mean mixture Bayes')
short_method <- c('Raw regression'='Raw', 'Normal Bayes'='Normal Bayes',
                  'Student-t Bayes'='Student-t',
                  'Scale-mixture Bayes'='Variance mixture',
                  'Two-mean mixture Bayes'='Two-mean mixture')
method_cols <- setNames(c(raw_col,normal_col,t_col,scale_col,two_col),method_order)
scenarios <- c('Normal truth','Student-t truth','Scale-mixture truth','Three standouts')
short_scenario <- c('Normal truth'='Normal', 'Student-t truth'='Student-t',
                    'Scale-mixture truth'='Variance mixture',
                    'Three standouts'='Three standouts')
read_data <- function(x) read.csv(x,stringsAsFactors=FALSE,check.names=FALSE)

raw <- read_data('milkman_exact_treatment_effects.csv')
dec <- read_data('step11_real_data_posterior_decisions.csv')
pair <- read_data('step11_real_data_pairwise_matrix.csv')
tfit <- read_data('step8_repaired_mcmc_student_t_treatments.csv')
mfit <- read_data('step8_repaired_mcmc_mixture_treatments.csv')
sum9 <- read_data('step9_robust_priors_500_summary.csv')
sum10 <- read_data('step10_two_mean_mixture_500_summary.csv')

# Add ONLY the new model from Step 10, since Step 10 repeats Step 9
# benchmark rows verbatim. Do not double-count benchmarks.
new_only <- sum10[sum10$method=='Two-mean mixture Bayes',,drop=FALSE]
summary_all <- rbind(sum9[,names(sum9)],new_only[,names(sum9)])
stopifnot(!anyDuplicated(paste(summary_all$scenario,summary_all$method)),
          all(c('intervention','beta_hat','se') %in% names(raw)),
          all(c('intervention','posterior_mean') %in% names(dec)))

# Consistent abbreviated labels; prevents duplicated prefixes.
short_name <- function(x) {
  y <- as.character(x)
  y <- sub('^Choice of Gain- or Loss-Framed Micro-Incentives.*$',
           'Gain/loss incentive choice', y)
  y <- sub('^Bonus for Returning after Missed Workouts b$',
           'Missed-workout bonus (b)',y)
  y <- sub('^Bonus for Returning after Missed Workouts a$',
           'Missed-workout bonus (a)',y)
  y <- sub('^Exercise Social Norms Shared.*$',
           'High/increasing social norms',y)
  y <- sub('^Higher Incentives a$', 'Higher incentives (a)',y)
  y
}

png_slide <- function(filename, width=1800, height=1000) {
  png(file.path(out,filename),width=width,height=height,res=160,bg='white')
}
heading <- function(main,sub=NULL) {
  title(main=main,col.main=navy,cex.main=1.38,font.main=2,adj=0)
  if(!is.null(sub)) mtext(sub,side=3,line=.1,adj=0,col=muted,cex=.82)
}

# ---- Slide 1: raw top ten + multiple testing -----------------------
# Counts are recalculated from the original 53 two-sided p-values;
# NOT based on the hierarchical posterior or pairwise tests.
raw <- raw[order(-raw$beta_hat),,drop=FALSE]
stopifnot(nrow(raw)==53,all(is.finite(raw$p_value)))
counts <- c('Unadjusted'=sum(raw$p_value < .05),
            'BH (FDR)'=sum(p.adjust(raw$p_value,'BH') < .05),
            'BY (FDR)'=sum(p.adjust(raw$p_value,'BY') < .05),
            'Holm (FWER)'=sum(p.adjust(raw$p_value,'holm') < .05),
            'Bonferroni (FWER)'=sum(p.adjust(raw$p_value,'bonferroni') < .05))
topraw <- raw[seq_len(10),,drop=FALSE]
lab <- short_name(topraw$intervention)
lab <- ifelse(nchar(lab)>37,paste0(substr(lab,1,34),'...'),lab)
y <- rev(seq_len(nrow(topraw)))
lo <- topraw$beta_hat-1.96*topraw$se
hi <- topraw$beta_hat+1.96*topraw$se
png_slide('slide1_raw_and_multiple_testing.png',width=2100,height=1020)
layout(matrix(c(1,2),nrow=1),widths=c(1.65,1))
par(mar=c(6,12.7,5.4,2),xaxs='i')
plot(NA,xlim=range(c(0,lo,hi)) + c(-.025,.025),ylim=c(.4,10.6),
     axes=FALSE,xlab='OLS effect: additional weekly visits vs placebo',
     ylab='',cex.lab=1.03)
abline(v=0,col=muted,lty=2)
abline(v=pretty(range(c(lo,hi))),col=gridcol,lty=3)
segments(lo,y,hi,y,col='#9BA6AF',lwd=2.5)
segments(lo,y-.11,lo,y+.11,col='#9BA6AF',lwd=1.4)
segments(hi,y-.11,hi,y+.11,col='#9BA6AF',lwd=1.4)
points(topraw$beta_hat,y,pch=19,cex=1.6,
       col=c('#BF6D46',rep(normal_col,9)))
axis(2,at=y,labels=lab,las=1,tick=FALSE,cex.axis=.82)
axis(1,cex.axis=.9)
box(bty='l',col=muted)
title(main='Largest raw estimates',col.main=navy,cex.main=1.2)
mtext('Top ten of 53; marginal 95% intervals',side=3,line=.25,cex=.8,col=muted)

par(mar=c(6,7.4,5.4,3))
barpos <- barplot(rev(counts),horiz=TRUE,las=1,
                 names.arg=rev(names(counts)),
                 col=rev(c(raw_col,scale_col,normal_col,t_col,two_col)),
                 border=NA,cex.names=.78,xlim=c(0,29),
                 xlab='Significant vs placebo (of 53)',
                 main='Multiplicity corrections')
text(rev(counts)+.7,barpos,labels=rev(counts),adj=0,cex=1.07,col=navy,font=2)
mtext('All methods at 0.05; different error control',side=3,line=.25,cex=.76,col=muted)
layout(1)
dev.off()

# ---- Slide 2: original vs Bayesian posterior mean ----------------
# Show original top ten interventions and highlight movement of the
# Bayesian winner (which was raw rank 7). Separate coordinates by row.
merged <- merge(raw,dec[,c('intervention','posterior_mean','bayes_rank')],
                by='intervention',all.x=TRUE,sort=FALSE)
stopifnot(!anyNA(merged$posterior_mean),nrow(merged)==53)
merged <- merged[order(-merged$beta_hat),,drop=FALSE]
sub <- merged[1:10,,drop=FALSE]
labels <- short_name(sub$intervention)
labels <- ifelse(nchar(labels)>37,paste0(substr(labels,1,34),'...'),labels)
y <- rev(seq_len(10))
png_slide('slide2_shrinkage.png')
par(mar=c(5.3,13.3,5,2))
plot(NA,xlim=c(min(0,min(sub$posterior_mean)-.03),
                max(sub$beta_hat)+.045),ylim=c(.4,10.6),axes=FALSE,
     xlab='Additional weekly gym visits vs placebo',ylab='',cex.lab=1.1)
abline(v=seq(0,.45,.05),col=gridcol,lty=3)
segments(sub$posterior_mean,y,sub$beta_hat,y,col='#B7C3CB',lwd=2.5)
points(sub$beta_hat,y,pch=16,col=raw_col,cex=1.55)
points(sub$posterior_mean,y,pch=19,col=normal_col,cex=1.55)
axis(2,at=y,labels=labels,las=1,tick=FALSE,cex.axis=.85)
axis(1)
box(bty='l',col=muted)
heading('Shrinkage changes estimated effects and rankings',
        'Ten largest raw estimates; original OLS versus normal-hierarchy posterior means')
legend('bottomright',legend=c('Original OLS estimate','Bayesian posterior mean'),
       col=c(raw_col,normal_col),pch=16,bty='n',cex=.9)
# Annotate the original winner's shrinkage.
text(sub$beta_hat[1],y[1]+.3,sprintf('%.3f',sub$beta_hat[1]),
     cex=.8,col=muted,pos=4,xpd=NA)
text(sub$posterior_mean[1],y[1]+.3,sprintf('%.3f',sub$posterior_mean[1]),
     cex=.8,col=normal_col,pos=2,xpd=NA)
dev.off()

# ---- Slide 3: real-data ranking heatmap, original top ten ---------
# These are FULL 53-intervention ranks, not ranks recalculated among
# the displayed ten. Repaired Student-t/mixture posterior estimates
# were fit to the real dataset. Two-mean mixture is simulation-only.
rank_tbl <- data.frame(intervention=raw$intervention,
                       Raw=seq_len(nrow(raw)),stringsAsFactors=FALSE)
add_ranks <- function(tab,source,name) {
  stopifnot(!anyDuplicated(source$intervention),
            all(tab$intervention %in% source$intervention))
  v <- source$posterior_mean[match(tab$intervention,source$intervention)]
  stopifnot(length(v)==53,!anyNA(v))
  tab[[name]] <- rank(-v,ties.method='first')
  tab
}
rank_tbl <- add_ranks(rank_tbl,dec,'Normal Bayes')
rank_tbl <- add_ranks(rank_tbl,tfit,'Student-t Bayes')
rank_tbl <- add_ranks(rank_tbl,mfit,'Variance-mixture Bayes')
write.csv(rank_tbl,file.path(out,'slide3_real_data_full_rankings.csv'),row.names=FALSE)
rank_top <- rank_tbl[seq_len(10),,drop=FALSE]
lab <- short_name(rank_top$intervention)
lab <- ifelse(nchar(lab)>42,paste0(substr(lab,1,39),'...'),lab)
cols <- names(rank_top)[-1]
K <- as.matrix(rank_top[,-1,drop=FALSE]);storage.mode(K)<-'numeric'
# Shade 1...15 on the color scale but always print the ACTUAL rank.
heat <- colorRampPalette(c('#DDEFE8','#FBF7E7','#E9B7AF'))(15)
png_slide('slide3_real_data_rankings_top10.png',width=2050,height=1110)
par(mar=c(6.2,15.5,5,1.8))
plot.new();plot.window(xlim=c(.5,4.5),ylim=c(.5,10.5))
for (i in seq_len(10)) for (j in seq_len(4)) {
  v <- K[i,j]
  yy <- 11-i
  rect(j-.47,yy-.45,j+.47,yy+.45,
       col=heat[pmax(1,pmin(15,as.integer(v)))],border='white',lwd=2)
  text(j,yy,as.character(v),col=navy,cex=1.18,
       font=if(v<=3) 2 else 1)
}
axis(2,at=10:1,labels=lab,las=1,tick=FALSE,cex.axis=.85)
axis(1,at=1:4,labels=c('Raw OLS','Normal Bayes','Student-t','Variance mixture'),
     tick=FALSE,cex.axis=.92,line=0)
heading('How do the top-ten original interventions move in rank?',
        'Each cell shows rank among ALL 53 interventions; darker peach = lower ranking')
box(bty='n')
dev.off()

# Optional slide-3 alternative: posterior regret and near-optimal
# probabilities for top five, with full labels and a shared order.
sub <- dec[order(dec$bayes_rank),,drop=FALSE][1:5,,drop=FALSE]
labs <- short_name(sub$intervention)
y <- rev(seq_len(5))
png_slide('bonus_real_data_decisions.png')
par(mfrow=c(1,2),mar=c(5.6,10.2,4,2),oma=c(0,0,1.5,0))
barplot(rev(sub$expected_regret),names.arg=rev(labs),horiz=TRUE,las=1,
        col=normal_col,border=NA,cex.names=.85,
        main='Posterior expected regret',
        xlab='Expected weekly visits lost',xlim=c(0,max(sub$expected_regret)*1.2))
barplot(rev(sub$p_within_05),names.arg=rev(labs),horiz=TRUE,las=1,
        col=scale_col,border=NA,cex.names=.85,
        main='Probability within 0.05 of best',
        xlab='Posterior probability',xlim=c(0,1))
mtext('Real-data decisions under the normal hierarchy',side=3,
      outer=TRUE,cex=1.2,font=2,col=navy)
dev.off()

# ---- Bonus: conceptual simulation design diagram -----------------
png_slide('bonus_simulation_design.png')
par(mar=c(2,1,5,1))
plot.new();plot.window(xlim=c(0,10),ylim=c(0,10))
heading('How we evaluated estimation and selection',
        '500 independent studies per scenario; original 53 x 53 observation covariance')
boxtext <- function(x0,y0,x1,y1,title,caption,bg) {
  rect(x0,y0,x1,y1,col=bg,border='#B9C6CE',lwd=1.4)
  text((x0+x1)/2,(y0+y1)/2+.22,title,cex=1.14,col=navy,font=2)
  text((x0+x1)/2,(y0+y1)/2-.35,caption,cex=.84,col=muted)
}
boxtext(.7,7.5,9.3,9.05,'Generate 53 TRUE intervention effects',
        'Normal / Student-t / variance mixture / three standouts','#EAF2F7')
boxtext(.7,5.45,9.3,6.9,'Add correlated estimation noise',
        'Simulated OLS estimates ~ N(true effects, observed covariance)','#EDF5F3')
boxtext(.7,3.4,9.3,4.85,'Estimate treatment effects with competing models',
        'Raw / normal Bayes / Student-t / variance mixture / two-mean mixture','#F7F2E8')
boxtext(.7,1.0,9.3,2.8,'Compare estimation and decision quality',
        'MSE   |   exact winner   |   top-five selection   |   near-optimal   |   regret','#F0EFF7')
for (yy in c(7.45,5.4,3.35)) arrows(5,yy,5,yy-.43,length=.12,lwd=2,col=muted)
text(5,.33,'Two-mean mixture was evaluated only for normal and three-standout truth',
     cex=.81,col=muted)
dev.off()

# ---- Slide 4: real-data comparison and decision uncertainty -------
# The 5x5 pairwise display shows P(row > col), NOT P(best of all 53).
# Right-hand plot shows expected regret and P(within 0.05 of best).
pnames <- pair$intervention
P <- as.matrix(pair[,-1,drop=FALSE]);storage.mode(P)<-'numeric'
stopifnot(nrow(P)==5,ncol(P)==5,
          identical(colnames(P),pnames),
          max(abs(P+t(P)-1),na.rm=TRUE) < .001)
sub <- dec[match(pnames,dec$intervention),,drop=FALSE]
stopifnot(!anyNA(sub$expected_regret),!anyNA(sub$p_within_05))
label_key <- short_name(pnames)
png_slide('slide4_real_data_uncertainty_and_regret.png',width=2150,height=1160)
layout(matrix(c(1,2),nrow=1),widths=c(1.05,1.15))
par(mar=c(8.3,6.5,5.3,1.8))
plot.new();plot.window(xlim=c(.5,5.5),ylim=c(.5,5.5),asp=1)
palette <- colorRampPalette(c('#B45D59','#FFFFFF','#438E89'))(101)
for(i in 1:5) for(j in 1:5) {
  val <- if (i==j) .5 else P[i,j]
  rect(j-.49,6-i-.49,j+.49,6-i+.49,
       col=palette[1+round(100*val)],border='white',lwd=2)
  text(j,6-i,if(i==j) '\u2014' else sprintf('%.0f%%',100*P[i,j]),
       col=navy,cex=1.04,font=2)
}
axis(2,at=5:1,labels=paste0(1:5),las=1,tick=FALSE,cex.axis=1)
axis(1,at=1:5,labels=paste0(1:5),tick=FALSE,cex.axis=1)
title(main='P(row effect > column effect)',col.main=navy,cex.main=1.06)
mtext('50% = no clear pairwise advantage',side=1,line=3.2,col=muted,cex=.82)

par(mar=c(8.3,6.5,5.3,3.3))
y <- rev(seq_len(5))
plot(NA,xlim=c(0,max(sub$expected_regret)*1.7),ylim=c(.5,5.5),
     axes=FALSE,xlab='Posterior expected regret (weekly visits)',
     ylab='',cex.lab=.9)
abline(v=pretty(c(0,max(sub$expected_regret))),col=gridcol,lty=3)
segments(0,y,sub$expected_regret,y,col=normal_col,lwd=9,lend=2)
points(sub$expected_regret,y,col=normal_col,pch=19,cex=1.35)
axis(2,at=y,labels=paste0('Treatment ',1:5),las=1,tick=FALSE,cex.axis=.92)
axis(1,cex.axis=.91)
text(sub$expected_regret+.002,y,
     labels=sprintf('%.3f  |  %.0f%% within 0.05',
                    sub$expected_regret,100*sub$p_within_05),
     pos=4,offset=0,cex=.82,col=navy,xpd=NA)
title(main='Decision cost for each choice',col.main=navy,cex.main=1.06)
mtext('Lower expected regret is better',side=3,line=.3,col=muted,cex=.82)
layout(1)
dev.off()
write.csv(data.frame(treatment=seq_along(label_key),intervention=pnames,
                     posterior_mean=sub$posterior_mean,
                     expected_regret=sub$expected_regret,
                     p_within_05=sub$p_within_05),
          file.path(out,'slide4_treatment_key.csv'),row.names=FALSE)

# ---- Slide 5: scorecard (4 scenarios x 4/5 fitted models) --------
# One column per objective. Cell color indicates performance relative
# to the OTHER MODELS IN THE SAME SCENARIO for that metric.
# Numbers report absolute values; colors cannot compare scenarios.
metric <- c('mse','accuracy','regret')
metric_title <- c('Overall effect MSE\n(lower better)',
                  'Exact-winner accuracy\n(higher better)',
                  'Selection regret\n(lower better)')
methods <- method_order
rows <- unlist(lapply(scenarios,function(s) paste(s,methods,sep='|||')))
cell <- function(s,m) {
  z <- summary_all[summary_all$scenario==s & summary_all$method==m,,drop=FALSE]
  if(nrow(z)==0) return(NULL)
  z[1,,drop=FALSE]
}
png_slide('slide5_model_scorecard.png',width=2000,height=1450)
par(mar=c(2.7,13.7,5.7,1.4))
plot.new();plot.window(xlim=c(0,3),ylim=c(0,20))
for (g in seq_along(scenarios)) {
  s <- scenarios[g]
  for (k in seq_along(metric)) {
    vals <- vapply(methods,function(m) {
      r<-cell(s,m);if(is.null(r)) NA_real_ else as.numeric(r[[metric[k]]])
    }, numeric(1))
    rr <- range(vals,na.rm=TRUE)
    good <- if(diff(rr)<1e-12) rep(.5,length(vals)) else {
      z <- (vals-rr[1])/diff(rr)
      if (metric[k]=='accuracy') z else 1-z
    }
    for (j in seq_along(methods)) {
      y <- 20-((g-1)*5+j)
      v<-vals[j]
      color<-if (is.na(v)) '#EFF1F2' else
        colorRampPalette(c('#F1DEDA','#FAFAFA','#C0E5DB'))(101)[1+round(100*good[j])]
      rect(k-1,y,k,y+1,col=color,border='white',lwd=2)
      label <- if(is.na(v)) '\u2014' else if(metric[k]=='accuracy')
        sprintf('%.1f%%',100*v) else sprintf('%.4f',v)
      text(k-.5,y+.5,label,cex=1,col=navy,font=if(!is.na(v)&&good[j]>.97) 2 else 1)
    }
  }
}
# Row names are methods; group labels are shown in a separate margin.
for(g in seq_along(scenarios)) {
  for(j in seq_along(methods)) {
    y <- 20-((g-1)*5+j)+.5
    text(-.09,y,unname(short_method[methods[j]]),adj=1,cex=.81,col=navy,xpd=NA)
  }
  if(g<4) segments(-2.3,20-5*g,3,20-5*g,lwd=2.2,col='#C8D3D9',xpd=NA)
  text(-2.24,20-(g-1)*5-2.5,short_scenario[scenarios[g]],
       adj=0,cex=.94,col=normal_col,font=2,xpd=NA)
}
for(k in seq_along(metric))
  text(k-.5,20.8,metric_title[k],cex=1.0,font=2,col=navy,xpd=NA)
heading('Estimation and intervention selection are different objectives',
        '500 studies/scenario; cell shading compares methods only within the same scenario and metric')
mtext('Two-mean mixture not fitted for Student-t or variance-mixture truth',
      side=1,line=1.3,col=muted,cex=.8)
dev.off()

# ---- Slide 6: ordinary vs standout estimation --------------------
z <- summary_all[summary_all$scenario=='Three standouts',,drop=FALSE]
z <- z[match(method_order,z$method),,drop=FALSE]
stopifnot(nrow(z)==5,!anyNA(z$method),
          !anyNA(z$mse_fifty_ordinary),!anyNA(z$mse_three_standouts))
labels <- unname(short_method[method_order])
cc <- unname(method_cols[method_order])
png_slide('slide6_ordinary_vs_standouts.png')
par(mfrow=c(1,2),mar=c(6.5,9.4,4.8,1.1),oma=c(0,0,1.3,0))
barplot(rev(z$mse_fifty_ordinary),names.arg=rev(labels),las=1,horiz=TRUE,
        col=rev(cc),border=NA,cex.names=.92,
        xlab='MSE (50 ordinary effects)',main='Ordinary interventions',
        xlim=c(0,max(z$mse_fifty_ordinary)*1.13))
barplot(rev(z$mse_three_standouts),names.arg=rev(labels),las=1,horiz=TRUE,
        col=rev(cc),border=NA,cex.names=.92,
        xlab='MSE (3 exceptional effects)',main='Genuine standouts',
        xlim=c(0,max(z$mse_three_standouts)*1.13))
mtext('Shrinkage helps typical effects but can over-shrink true standouts',
      side=3,outer=TRUE,cex=1.16,col=navy,font=2)
dev.off()

cat('\nAll figures created in: ',normalizePath(out),'\n',sep='')
cat(paste0('  ',list.files(out,pattern='\\.png$'),collapse='\n'),'\n')






# Slide 5 scorecard — rebuilt with non-overlapping title/header/table bands.
# Run from the Milkman Extension folder.
# Requires only base R + the built-in 'grid' package.

main_path <- 'step9_robust_priors_500_summary.csv'
two_path  <- 'step10_two_mean_mixture_500_summary.csv'
stopifnot(file.exists(main_path), file.exists(two_path))
main <- read.csv(main_path, stringsAsFactors = FALSE)
two  <- read.csv(two_path, stringsAsFactors = FALSE)

scenarios <- c('Normal truth', 'Student-t truth',
               'Scale-mixture truth', 'Three standouts')
method_keys <- c('Raw regression', 'Normal Bayes', 'Student-t Bayes',
                 'Scale-mixture Bayes', 'Two-mean mixture Bayes')
method_labels <- c('Raw', 'Normal Bayes', 'Student-t',
                   'Variance mixture', 'Two-mean mixture')

# From the paired new-model experiment, use only the TWO-MEAN model rows.
# All other method results come from the original 500-repetition study.
two_new <- two[two$method == 'Two-mean mixture Bayes', , drop = FALSE]
needed <- c('scenario', 'method', 'mse', 'accuracy', 'regret')
stopifnot(all(needed %in% names(main)), all(needed %in% names(two_new)))
dat <- rbind(main[,needed], two_new[,needed])
stopifnot(!anyDuplicated(dat[c('scenario', 'method')]))

# Locate one result per scenario-method pairing.
get_row <- function(s, m) {
  z <- dat[dat$scenario == s & dat$method == m, , drop = FALSE]
  if (!nrow(z)) return(c(mse = NA_real_, accuracy = NA_real_, regret = NA_real_))
  stopifnot(nrow(z) == 1)
  unlist(z[1, c('mse', 'accuracy', 'regret')], use.names = TRUE)
}

# Construct the 4 x 5 x 3 scorecard.
values <- array(NA_real_, dim = c(4, 5, 3),
                dimnames = list(scenarios, method_keys,
                                c('mse', 'accuracy', 'regret')))
for (i in seq_along(scenarios)) {
  for (j in seq_along(method_keys)) {
    values[i,j,] <- get_row(scenarios[i], method_keys[j])
  }
}
stopifnot(sum(is.na(values)) == 6L)  # Two-mean: absent in two scenarios, 3 metrics each

library(grid)

dir.create('presentation_figures', showWarnings = FALSE)
out <- 'presentation_figures/slide5_model_scorecard.png'
png(out, width = 2200, height = 1420, res = 180, bg = 'white')
grid.newpage()

navy <- '#293B50'
muted <- '#637284'
gray <- '#ECF0F2'
low <- '#F3DEDA'
high <- '#C2E7DE'
white <- '#FFFFFF'

# All positions are in page coordinates (0–1). The heading band never overlaps table.
label <- function(txt, x, y, size = 12, bold = FALSE, just = 'center', col = navy) {
  grid.text(txt, x = x, y = y, default.units = 'npc',
            just = just, gp = gpar(fontsize = size,
                                   fontface = if (bold) 'bold' else 'plain', col = col))
}
block <- function(xleft, xright, ybottom, ytop, col) {
  grid.rect(x = (xleft+xright)/2, y = (ybottom+ytop)/2,
            width = xright-xleft, height = ytop-ybottom,
            default.units = 'npc', gp = gpar(fill = col, col = white, lwd = 1.5))
}

# TITLE BAND: title (.957), subtitle (.911). Headers are much lower (.829).
label('Estimation accuracy and intervention selection are different objectives',
      .5, .963, size = 23, bold = TRUE)
label('500 simulated studies per scenario  |  Shading compares methods within each scenario and metric',
      .5, .917, size = 12, col = muted)

# Table geometry: scenario group left, methods, then 3 metric columns.
met_left <- c(.355, .560, .765)
met_right <- c(.553, .758, .963)
met_center <- (met_left + met_right)/2
label('Overall MSE', met_center[1], .845, 15, TRUE)
label('(lower is better)', met_center[1], .817, 11, FALSE, col = muted)
label('Exact-winner accuracy', met_center[2], .845, 15, TRUE)
label('(higher is better)', met_center[2], .817, 11, FALSE, col = muted)
label('Selection regret', met_center[3], .845, 15, TRUE)
label('(lower is better)', met_center[3], .817, 11, FALSE, col = muted)

# TABLE BAND .775 to .115: 20 equally spaced data rows and 3 small group gaps.
row_h <- .0295
group_gap <- .022
first_top <- .777
for (i in seq_along(scenarios)) {
  group_top <- first_top - (i-1) * (5*row_h+group_gap)
  group_bottom <- group_top - 5*row_h
  label(scenarios[i], .032, (group_top+group_bottom)/2,
        size = 12.3, bold = TRUE, just = 'left')

  for (j in seq_along(method_keys)) {
    yt <- group_top - (j-1)*row_h
    yb <- yt - row_h
    yc <- (yt+yb)/2
    label(method_labels[j], .335, yc, size = 12.5, just = 'right')

    for (k in 1:3) {
      v <- values[i,j,k]
      metric_values <- values[i,,k]
      valid <- metric_values[is.finite(metric_values)]
      if (is.na(v)) {
        background <- gray
        formatted <- '\u2014'
        is_best <- FALSE
      } else {
        if (diff(range(valid)) < 1e-12) {
          goodness <- .5
        } else if (k == 2) {
          goodness <- (v-min(valid))/diff(range(valid))
        } else {
          goodness <- (max(valid)-v)/diff(range(valid))
        }
        ramp <- grDevices::colorRampPalette(c(low, '#F9FAFA', high))(101)
        background <- ramp[1 + round(100*goodness)]
        formatted <- if (k == 2) sprintf('%.1f%%',100*v) else sprintf('%.4f',v)
        is_best <- if (k == 2) v == max(valid) else v == min(valid)
      }
      block(met_left[k], met_right[k], yb, yt, background)
      label(formatted, met_center[k], yc, size = 13,
            bold = is_best)
    }
  }
  if (i < length(scenarios)) {
    grid.lines(x = c(.03,.965), y = rep(group_bottom-.011,2),
               default.units = 'npc', gp = gpar(col = '#C7D1D7', lwd = 1.5))
  }
}

# FOOTNOTE BAND: separated from last data row.
label('Two-mean mixture was fitted only under normal and three-standouts truth.',
      .5, .048, size = 11, col = muted)

dev.off()
message('Saved: ', normalizePath(out))




