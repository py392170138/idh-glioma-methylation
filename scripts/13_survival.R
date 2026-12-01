suppressMessages({library(data.table); library(survival); library(coxphf)})
q <- readRDS("results/tcga_qc.rds"); meta <- q$meta; fs <- readRDS("results/frozen_score.rds"); meta$score <- fs$tcga_score[meta$sample]
meta$os <- as.numeric(meta$OS_MONTHS); meta$ev <- as.integer(sub(":.*","",meta$OS_STATUS))
d <- meta[is.finite(meta$os) & meta$os>0 & meta$ev %in% 0:1,]; cat("TCGA n", nrow(d), "events", sum(d$ev), "\n")
fmt <- function(f, term="score"){ s <- summary(f); c(HR=s$conf.int[term,1], lo=s$conf.int[term,3], hi=s$conf.int[term,4], P=s$coefficients[term,"Pr(>|z|)"], n=f$n, ev=f$nevent) }
out <- list(); add <- function(tag, f, z=NULL){ r <- fmt(f); zz <- if (is.null(z)) tryCatch(cox.zph(f), error=function(e) NULL) else z
  out[[tag]] <<- data.table(model=tag, t(r), df=length(coef(f)), ph_score=if(!is.null(zz) && "score" %in% rownames(zz$table)) zz$table["score","p"] else NA, ph_global=if(!is.null(zz)) zz$table["GLOBAL","p"] else NA); zz }
z0 <- add("TCGA univariable", coxph(Surv(os,ev)~score, d, ties="efron"))
dc <- d[complete.cases(d[,c("age","gradef","idh","mgmt","sex")]),]
zf <- add("TCGA full (score+age+grade+IDH+MGMT+sex)", coxph(Surv(os,ev)~score+age+gradef+idh+mgmt+sex, dc)); print(round(zf$table,5))
zr <- add("TCGA reduced (score+age+IDH)", coxph(Surv(os,ev)~score+age+idh, d)); print(round(zr$table,5))
# stratified handling of covariates failing PH
bad <- setdiff(rownames(zf$table)[zf$table[,"p"]<0.05], c("score","GLOBAL")); cat("covariates failing PH in full model:", bad, "\n")
dc$age_g <- cut(dc$age, quantile(dc$age, 0:3/3), include.lowest=TRUE)
fst <- coxph(Surv(os,ev)~score+sex+strata(gradef, idh, mgmt, age_g), dc); zs <- add("TCGA stratified (grade, IDH, MGMT, age tertile)", fst); print(round(zs$table,5))
fst2 <- coxph(Surv(os,ev)~score+age+sex+mgmt+strata(gradef, idh), dc); zs2 <- add("TCGA stratified (grade, IDH)", fst2); print(round(zs2$table,5))
# time-varying score, joint 2-df Wald
ft <- coxph(Surv(os,ev)~score+tt(score)+age+gradef+idh+mgmt+sex, dc, tt=function(x,t,...) x*log(t+1)); b <- coef(ft)[1:2]; V <- vcov(ft)[1:2,1:2]
W <- as.numeric(t(b)%*%solve(V)%*%b); cat("score + score*log(t+1): joint 2-df Wald chi2", round(W,3), "P", signif(pchisq(W,2,lower.tail=FALSE),3), "; interaction P", signif(summary(ft)$coefficients[2,"Pr(>|z|)"],3), "\n")
for (t in c(12,24,60)) { L <- c(1, log(t+1)); est <- sum(L*b); se <- sqrt(t(L)%*%V%*%L); cat(" HR at", t, "mo:", round(exp(est),3), round(exp(est-1.96*se),3), round(exp(est+1.96*se),3), "P", signif(2*pnorm(-abs(est/se)),3), "\n") }
fts <- coxph(Surv(os,ev)~score+tt(score)+age+sex+mgmt+strata(gradef, idh), dc, tt=function(x,t,...) x*log(t+1)); b2 <- coef(fts)[1:2]; V2 <- vcov(fts)[1:2,1:2]; W2 <- as.numeric(t(b2)%*%solve(V2)%*%b2)
cat("stratified(grade,IDH) + tt: joint Wald P", signif(pchisq(W2,2,lower.tail=FALSE),3), "interaction P", signif(summary(fts)$coefficients[2,"Pr(>|z|)"],3), "\n")
for (g in c("IDH-mutant","IDH-wildtype")) { dd <- dc[dc$idh==g,]; add(paste("TCGA", g, "full (score+age+grade+MGMT+sex)"), coxph(Surv(os,ev)~score+age+gradef+mgmt+sex, dd)); d2 <- d[d$idh==g,]; add(paste("TCGA", g, "reduced (score+age)"), coxph(Surv(os,ev)~score+age, d2))
  ff <- coxphf(Surv(os,ev)~score+age, d2); out[[paste("TCGA", g, "Firth (score+age)")]] <- data.table(model=paste("TCGA", g, "Firth (score+age)"), HR=exp(ff$coefficients[1]), lo=ff$ci.lower[1], hi=ff$ci.upper[1], P=ff$prob[1], n=ff$n, ev=sum(d2$ev), df=length(ff$coefficients), ph_score=NA, ph_global=NA) }
# CGGA
ext <- readRDS("results/external_scored.rds")$CGGA; c <- as.data.frame(ext$ph); c$score <- ext$score_frozen; c$score_c <- ext$score_cohort; c$os <- as.numeric(c$os)/30.4375; c$ev <- as.integer(c$event); c$age <- as.numeric(c$age)
c$idh <- factor(c$idh, levels=c("IDH-wildtype","IDH-mutant")); cc <- c[is.finite(c$os) & c$os>0 & c$ev %in% 0:1,]; fwrite(as.data.table(cc)[, .(n=.N, events=sum(ev)), by=idh], "results/survival_cgga_strata.tsv", sep="\t"); cat("CGGA n", nrow(cc), "events", sum(cc$ev), " complete for 5-cov:", sum(complete.cases(cc[,c("age","idh","mgmt","sex")])), "\n")
c5 <- cc[complete.cases(cc[,c("age","idh","mgmt","sex")]),]
add("CGGA original 5-covariate, cohort-normalized score", { c5$score <- c5$score_c; coxph(Surv(os,ev)~score+age+idh+mgmt+sex, c5) })
c5$score <- ext$score_frozen[match(c5$id, ext$ph$id)]
add("CGGA 5-covariate, frozen score", coxph(Surv(os,ev)~score+age+idh+mgmt+sex, c5))
add("CGGA univariable, frozen score", coxph(Surv(os,ev)~score, cc)); add("CGGA reduced (score+IDH), frozen score", coxph(Surv(os,ev)~score+idh, cc))
for (fm in list(c("CGGA Firth univariable", "Surv(os,ev)~score"), c("CGGA Firth (score+IDH)", "Surv(os,ev)~score+idh"))) { ff <- coxphf(as.formula(fm[2]), cc); out[[fm[1]]] <- data.table(model=fm[1], HR=exp(ff$coefficients[1]), lo=ff$ci.lower[1], hi=ff$ci.upper[1], P=ff$prob[1], n=ff$n, ev=sum(cc$ev), df=length(ff$coefficients), ph_score=NA, ph_global=NA) }
o <- rbindlist(out, fill=TRUE); fwrite(o, "results/survival_models.tsv", sep="\t"); options(width=220)
print(o[, .(model, HR=round(HR,3), lo=round(lo,3), hi=round(hi,3), P=signif(P,3), n, ev, ph_score=signif(ph_score,3), ph_global=signif(ph_global,3))])
cat("missing panel values in 293 TCGA:", sum(is.na(q$beta[fs$fz$cpg, d$sample])), "(after probe-median imputation); raw NA:", sum(q$na[fs$fz$cpg, d$sample]), "\n")
med <- median(meta$score); cat("TCGA median cutoff", round(med,3), "\n")
# ---- exports used by Table 6 and Supplementary Figure 12 (no hard-coded values downstream)
tvf <- function(fit, tag){ b <- coef(fit)[1:2]; V <- vcov(fit)[1:2,1:2]; rbindlist(lapply(c(12,24,60), function(t){ L <- c(1, log(t+1)); est <- sum(L*b); se <- sqrt(as.numeric(t(L)%*%V%*%L)); data.table(model=tag, month=t, HR=exp(est), lo=exp(est-qnorm(.975)*se), hi=exp(est+qnorm(.975)*se), P=2*pnorm(-abs(est/se)), n=fit$n, ev=fit$nevent) })) }
jt <- function(fit, tag){ b <- coef(fit)[1:2]; V <- vcov(fit)[1:2,1:2]; W <- as.numeric(t(b)%*%solve(V)%*%b); data.table(model=tag, wald_chisq_2df=W, P_joint=pchisq(W,2,lower.tail=FALSE), P_interaction=summary(fit)$coefficients[2,"Pr(>|z|)"], n=fit$n, ev=fit$nevent) }
fwrite(rbind(tvf(ft, "TCGA unstratified, score x log(time+1)"), tvf(fts, "TCGA strata(grade, IDH), score x log(time+1)")), "results/survival_timevarying.tsv", sep="\t")
fwrite(rbind(jt(ft, "TCGA unstratified, score x log(time+1)"), jt(fts, "TCGA strata(grade, IDH), score x log(time+1)")), "results/survival_joint_tests.tsv", sep="\t")
zt <- cox.zph(coxph(Surv(os,ev)~score+age+gradef+idh+mgmt+sex, dc))$table; fwrite(data.table(term=rownames(zt), zt), "results/survival_ph_full_model.tsv", sep="\t")
# ---- incremental value: prespecified baseline (age + grade + IDH + MGMT + sex) with and without the score
m0 <- coxph(Surv(os,ev)~age+gradef+idh+mgmt+sex, dc); m1 <- coxph(Surv(os,ev)~score+age+gradef+idh+mgmt+sex, dc); cx <- function(m) unname(concordance(m)$concordance)
lr <- anova(m0, m1); set.seed(20260822)
bs <- replicate(2000, { i <- sample(nrow(dc), replace=TRUE); b <- dc[i,]; r <- tryCatch(c(cx(coxph(Surv(os,ev)~age+gradef+idh+mgmt+sex, b)), cx(coxph(Surv(os,ev)~score+age+gradef+idh+mgmt+sex, b))), error=function(e) c(NA,NA), warning=function(w) c(NA,NA)); r })
# optimism-corrected difference (Harrell bootstrap): apparent - mean(bootstrap apparent - bootstrap model evaluated on original data)
set.seed(20260822); opt <- replicate(500, { i <- sample(nrow(dc), replace=TRUE); b <- dc[i,]; tryCatch({ f0 <- coxph(Surv(os,ev)~age+gradef+idh+mgmt+sex, b); f1 <- coxph(Surv(os,ev)~score+age+gradef+idh+mgmt+sex, b)
  c0 <- concordance(Surv(os,ev)~predict(f0, newdata=dc), dc, reverse=TRUE)$concordance; c1 <- concordance(Surv(os,ev)~predict(f1, newdata=dc), dc, reverse=TRUE)$concordance; (cx(f1)-cx(f0)) - (c1-c0) }, error=function(e) NA, warning=function(w) NA) })
inc <- data.table(model=c("baseline: age + grade + IDH + MGMT + sex","baseline + score","difference (apparent)","difference (optimism-corrected)"), c_index=c(cx(m0), cx(m1), cx(m1)-cx(m0), cx(m1)-cx(m0)-mean(opt, na.rm=TRUE)),
  lo=c(quantile(bs[1,],.025,na.rm=TRUE), quantile(bs[2,],.025,na.rm=TRUE), quantile(bs[2,]-bs[1,],.025,na.rm=TRUE), NA), hi=c(quantile(bs[1,],.975,na.rm=TRUE), quantile(bs[2,],.975,na.rm=TRUE), quantile(bs[2,]-bs[1,],.975,na.rm=TRUE), NA),
  LR_chisq=c(NA,NA,lr$Chisq[2],NA), LR_P=c(NA,NA,lr$`Pr(>|Chi|)`[2],NA), n=nrow(dc), events=sum(dc$ev))
fwrite(inc, "results/survival_incremental_value.tsv", sep="\t"); print(inc[, lapply(.SD, function(v) if (is.numeric(v)) signif(v,4) else v)]); cat("bootstrap failures:", sum(is.na(bs[1,])), sum(is.na(opt)), "\n")
