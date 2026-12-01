suppressMessages({library(data.table); library(pROC); library(metafor)})
q <- readRDS("results/tcga_qc.rds"); B <- q$beta; meta <- q$meta; ann <- q$ann
P <- readRDS("results/panel.rds"); pan <- P$panel; el <- P$eligible; ext <- readRDS("results/external.rds")
r <- readRDS("results/dmp_g3_full.rds"); s144 <- r$samples; r <- r$res; eff <- r[FDR<0.05 & abs(delta_beta)>=0.15]
refs <- list(all295=meta$sample, g3_171=meta$sample[meta$grade==3], g3_144=s144)
for (n in names(refs)) { md <- apply(B[pan$cpg, refs[[n]]], 1, mad, constant=1); cat(n, "1/MAD range", round(range(1/md),2), "ratio", round(max(md)/min(md),1), "\n") }
REF <- "all295"   # set after inspecting
fz <- data.table(cpg=pan$cpg, gene=pan$gene, coef=sign(pan$delta_beta), median=apply(B[pan$cpg, refs[[REF]]],1,median), mad=apply(B[pan$cpg, refs[[REF]]],1,mad,constant=1))
score <- function(beta, mode, cpgs=pan$cpg, coef=rep(1,length(cpgs)), center=NULL, scale=NULL){ X <- beta[cpgs,,drop=FALSE]
  if (mode=="cohort") { center <- apply(X,1,median,na.rm=TRUE); scale <- apply(X,1,mad,constant=1,na.rm=TRUE) }
  if (mode=="raw") Z <- X*coef else { Z <- (X-center)/scale*coef; Z[scale==0,] <- NA }
  ok <- colMeans(is.finite(Z)) >= 0.8; sc <- colMeans(Z, na.rm=TRUE); sc[!ok] <- NA; list(s=sc, nzero=sum(scale==0), Z=Z) }
aucf <- function(sc, idh, boot=TRUE){ k <- is.finite(sc); ro <- roc(factor(idh[k], levels=c("IDH-wildtype","IDH-mutant")), sc[k], levels=c("IDH-wildtype","IDH-mutant"), direction="<", quiet=TRUE)
  a <- as.numeric(auc(ro)); ci <- c(NA,NA); if (boot) { set.seed(20260822); ci <- as.numeric(ci.auc(ro, method="bootstrap", boot.n=2000, boot.stratified=TRUE, progress="none"))[c(1,3)] }
  c(auc=a, lo=ci[1], hi=ci[2], n=sum(k)) }
res <- list(); contrib <- list()
for (n in names(ext)) { e <- ext[[n]]
  sc_c <- score(e$beta, "cohort"); sc_f <- score(e$beta, "frozen", center=fz$median, scale=fz$mad); sc_u <- score(e$beta, "raw")
  top1 <- e$beta[pan$cpg[which.max(abs(pan$delta_beta))],]; best_el <- el[which.max(abs(delta_beta))]; top_el <- e$beta[best_el$cpg,]*sign(best_el$delta_beta)
  res[[n]] <- rbind(data.table(cohort=n, method="cohort-normalized 15-CpG", t(aucf(sc_c$s, e$idh)), zeroMAD=sc_c$nzero),
    data.table(cohort=n, method="frozen TCGA-scaled 15-CpG", t(aucf(sc_f$s, e$idh)), zeroMAD=0),
    data.table(cohort=n, method="unweighted mean beta 15-CpG", t(aucf(sc_u$s, e$idh)), zeroMAD=NA),
    data.table(cohort=n, method=paste0("single panel CpG ", pan$cpg[which.max(abs(pan$delta_beta))]), t(aucf(top1, e$idh)), zeroMAD=NA),
    data.table(cohort=n, method=paste0("single top eligible CpG ", best_el$cpg), t(aucf(top_el, e$idh)), zeroMAD=NA))
  set.seed(20260822); ra <- replicate(1000, { i <- sample(nrow(el), 15); aucf(score(e$beta, "raw", cpgs=el$cpg[i], coef=sign(el$delta_beta[i]))$s, e$idh, boot=FALSE)[1] })
  ra_f <- { set.seed(20260822); replicate(1000, { i <- sample(nrow(el), 15); cc <- el$cpg[i]; aucf(score(e$beta, "frozen", cpgs=cc, coef=sign(el$delta_beta[i]), center=apply(B[cc,refs[[REF]]],1,median), scale=apply(B[cc,refs[[REF]]],1,mad,constant=1))$s, e$idh, boot=FALSE)[1] }) }
  pa_f <- res[[n]][method=="frozen TCGA-scaled 15-CpG"]$auc; pa_u <- res[[n]][method=="unweighted mean beta 15-CpG"]$auc
  res[[n]] <- rbind(res[[n]], data.table(cohort=n, method="1000 random 15-CpG sets, unweighted (median; 2.5-97.5 pct)", auc=median(ra), lo=quantile(ra,.025), hi=quantile(ra,.975), n=mean(ra>=pa_u), zeroMAD=NA),
                    data.table(cohort=n, method="1000 random 15-CpG sets, frozen (median; 2.5-97.5 pct)", auc=median(ra_f), lo=quantile(ra_f,.025), hi=quantile(ra_f,.975), n=mean(ra_f>=pa_f), zeroMAD=NA))
  m <- e$idh=="IDH-mutant"; contrib[[n]] <- data.table(cohort=n, cpg=pan$cpg, gene=pan$gene, missing=rowSums(is.na(e$beta[pan$cpg,])),
     mean_mut=rowMeans(e$beta[pan$cpg,m],na.rm=TRUE), mean_wt=rowMeans(e$beta[pan$cpg,!m],na.rm=TRUE),
     contrib_frozen_mut=rowMeans(sc_f$Z[,m],na.rm=TRUE), contrib_frozen_wt=rowMeans(sc_f$Z[,!m],na.rm=TRUE))
  ext[[n]]$score_frozen <- sc_f$s; ext[[n]]$score_cohort <- sc_c$s; ext[[n]]$score_raw <- sc_u$s }
res <- rbindlist(res); contrib <- rbindlist(contrib); contrib[, delta := mean_mut-mean_wt]
fwrite(res, "results/external_auc.tsv", sep="\t"); fwrite(contrib, "results/external_marker_contrib.tsv", sep="\t"); fwrite(fz, "results/locked_panel_frozen.tsv", sep="\t"); saveRDS(ext, "results/external_scored.rds")
options(width=220); print(res[, .(cohort, method, auc=round(auc,4), lo=round(lo,4), hi=round(hi,4), n_or_frac=round(n,3), zeroMAD)])
print(contrib[cohort=="CGGA", .(cpg, gene, missing, mean_mut=round(mean_mut,3), mean_wt=round(mean_wt,3), delta=round(delta,3))])
cat("panel direction concordance:", sapply(names(ext), function(n) sum(contrib[cohort==n]$delta>0)), "\n")
# TCGA worked example + contributions
zt <- (B[pan$cpg,]-fz$median)/fz$mad; tsc <- colMeans(zt); meta$score <- tsc
fz$weight <- 1/fz$mad; fz$mean_abs_contrib <- rowMeans(abs(zt))/15; fz$share <- fz$mean_abs_contrib/sum(fz$mean_abs_contrib); print(fz[, .(cpg, gene, median=round(median,4), mad=round(mad,4), weight=round(weight,1), share=round(share,3))])
ex <- meta$sample[which(meta$idh=="IDH-mutant" & meta$grade==3)[1]]; cat("worked example", ex, "score", round(tsc[ex],3), "\n"); print(data.table(cpg=pan$cpg, beta=round(B[pan$cpg,ex],4), z=round(zt[,ex],3)))
cat("TCGA score by IDH: median mut", round(median(tsc[meta$idh=="IDH-mutant"]),2), "wt", round(median(tsc[meta$idh=="IDH-wildtype"]),2), " TCGA apparent AUC", round(aucf(tsc, as.character(meta$idh), FALSE)[1],4), "\n")
saveRDS(list(fz=fz, tcga_score=tsc, example=ex), "results/frozen_score.rds")
# full-DMP replication by direction
rep_ <- rbindlist(lapply(names(ext), function(n){ e <- ext[[n]]; cc <- intersect(eff$cpg, rownames(e$beta)); m <- e$idh=="IDH-mutant"; X <- e$beta[cc,]
  n1 <- rowSums(!is.na(X[,m])); n0 <- rowSums(!is.na(X[,!m])); d <- rowMeans(X[,m],na.rm=TRUE)-rowMeans(X[,!m],na.rm=TRUE)
  se <- sqrt(matrixStats::rowVars(X[,m],na.rm=TRUE)/n1 + matrixStats::rowVars(X[,!m],na.rm=TRUE)/n0)
  data.table(cohort=n, cpg=cc, d=d, se=se, disc=eff$delta_beta[match(cc, eff$cpg)]) }))
rep_ <- rep_[is.finite(d)]; saveRDS(rep_, "results/external_dmp_effects.rds")
print(rep_[, .(tested=.N, conc=sum(sign(d)==sign(disc)), pct=round(100*mean(sign(d)==sign(disc)),2), hyper_n=sum(disc>0), hyper_pct=round(100*mean(sign(d[disc>0])==1),2), hypo_n=sum(disc<0), hypo_pct=round(100*mean(sign(d[disc<0])==-1),2), rho=round(cor(d,disc,method="spearman"),4)), by=cohort])
# meta-analysis
w <- dcast(rep_[se>0], cpg ~ cohort, value.var=c("d","se")); w <- w[complete.cases(w)]; cat("meta CpGs", nrow(w), "\n")
ma <- rbindlist(lapply(seq_len(nrow(w)), function(i){ yi <- unlist(w[i, .(d_GSE123678, d_GSE58218, d_CGGA)]); sei <- unlist(w[i, .(se_GSE123678, se_GSE58218, se_CGGA)]); wn <- NULL
  f <- withCallingHandlers(tryCatch(rma(yi, sei=sei, method="REML", control=list(stepadj=0.5, maxiter=1000)), error=function(e) NULL), warning=function(x){ wn <<- conditionMessage(x); invokeRestart("muffleWarning") })
  fe <- rma(yi, sei=sei, method="FE"); f2 <- function(j){ g <- rma(yi[-j], sei=sei[-j], method="FE"); c(g$b, g$I2) }
  o <- sapply(1:3, f2)
  data.table(cpg=w$cpg[i], re=if(is.null(f)) NA else f$b[1], I2=if(is.null(f)) NA else f$I2, tau2=if(is.null(f)) NA else f$tau2, fe=fe$b[1], QEp=fe$QEp, warn=if(is.null(wn)) "" else wn,
    fe_noGSE123678=o[1,1], fe_noGSE58218=o[1,2], fe_noCGGA=o[1,3], I2_noGSE123678=o[2,1], I2_noGSE58218=o[2,2], I2_noCGGA=o[2,3]) }))
ma$disc <- eff$delta_beta[match(ma$cpg, eff$cpg)]; fwrite(ma, "results/meta.tsv", sep="\t")
cat("median I2", round(median(ma$I2,na.rm=TRUE),2), "I2>50:", sum(ma$I2>50,na.rm=TRUE), "warnings:", sum(ma$warn!=""), "failed:", sum(is.na(ma$re)), "\n"); print(table(ma$warn[ma$warn!=""]))
wi <- ma$warn!=""; cat("excluding warned fits: median I2", round(median(ma$I2[!wi],na.rm=TRUE),2), "I2>50:", sum(ma$I2[!wi]>50,na.rm=TRUE), "of", sum(!wi), "\n")
cat("RE direction concordant with TCGA:", round(100*mean(sign(ma$re)==sign(ma$disc),na.rm=TRUE),2), "\n")
for (k in c("GSE123678","GSE58218","CGGA")) cat("omit", k, ": two-cohort FE concordant with TCGA", round(100*mean(sign(ma[[paste0("fe_no",k)]])==sign(ma$disc)),2), "% ; median I2", round(median(ma[[paste0("I2_no",k)]]),2), "; I2>50:", sum(ma[[paste0("I2_no",k)]]>50), "\n")
# ---- paired AUC differences (panel, frozen scaling, minus comparator) with stratified bootstrap percentile intervals
pd <- rbindlist(lapply(names(ext), function(n){ e <- ext[[n]]; y <- e$idh=="IDH-mutant"; best_el <- el[which.max(abs(delta_beta))]
  comp <- list("cohort-normalized 15-CpG"=e$score_cohort, "unweighted mean beta 15-CpG"=e$score_raw, "single panel CpG cg18877506"=e$beta["cg18877506",], "single top eligible CpG"=e$beta[best_el$cpg,]*sign(best_el$delta_beta))
  a <- function(s, i) { r <- rank(s[i]); n1 <- sum(y[i]); n0 <- sum(!y[i]); (sum(r[y[i]]) - n1*(n1+1)/2)/(n1*n0) }
  set.seed(20260822); i1 <- which(y); i0 <- which(!y); idx <- replicate(2000, c(sample(i1, replace=TRUE), sample(i0, replace=TRUE)))
  rbindlist(lapply(names(comp), function(k){ ok <- is.finite(e$score_frozen) & is.finite(comp[[k]]); stopifnot(all(ok)); all_i <- seq_along(y)
    d0 <- a(e$score_frozen, all_i) - a(comp[[k]], all_i); db <- apply(idx, 2, function(i) a(e$score_frozen, i) - a(comp[[k]], i))
    data.table(cohort=n, comparator=k, auc_panel_frozen=a(e$score_frozen, all_i), auc_comparator=a(comp[[k]], all_i), difference=d0, lo=quantile(db,.025), hi=quantile(db,.975)) })) }))
fwrite(pd, "results/external_auc_paired_differences.tsv", sep="\t"); print(pd[, .(cohort, comparator, panel=round(auc_panel_frozen,4), comp=round(auc_comparator,4), diff=round(difference,4), lo=round(lo,4), hi=round(hi,4))])
