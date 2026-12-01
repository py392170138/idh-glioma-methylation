suppressMessages({library(data.table); library(limma); library(pROC)})
q <- readRDS("results/tcga_qc.rds"); B <- q$beta; meta <- q$meta; na <- q$na; r0 <- readRDS("results/dmp_g3_full.rds"); s144 <- r0$samples; r0 <- r0$res
P <- readRDS("results/panel.rds"); pan <- P$panel; f20 <- readRDS("results/feature20.rds")
cat("panel CpGs with imputed values:", sum(rowSums(na[pan$cpg,])>0), "; 20-CpG feature:", sum(rowSums(na[f20$cpg,])>0), "; effect-filtered DMPs with any imputed value:", sum(rowSums(na[r0[FDR<0.05 & abs(delta_beta)>=0.15]$cpg,])>0), "\n")
# QC outliers
v <- order(-matrixStats::rowVars(B))[1:10000]; pc <- prcomp(t(B[v,])); cat("PC1/PC2 %:", round(100*summary(pc)$importance[2,1:2],1), "\n")
set.seed(1); cm <- cor(B[seq(1, nrow(B), length.out=20000),]); diag(cm) <- NA; mc <- matrixStats::rowMedians(cm, na.rm=TRUE); fence <- quantile(mc,.25)-1.5*IQR(mc); out <- meta$sample[mc<fence]
cat("Tukey outliers (20k grid):", length(out), "\n"); cmf <- cor(B); diag(cmf) <- NA; mcf <- matrixStats::rowMedians(cmf, na.rm=TRUE); outf <- meta$sample[mcf < quantile(mcf,.25)-1.5*IQR(mcf)]; cat("Tukey outliers (all probes):", length(outf), "\n")
print(meta[meta$sample %in% outf, c("sample","proj","grade","idh")]); 
M <- log2((B+1e-6)/(1-B+1e-6)); ef <- function(r) r$FDR<0.05 & abs(r$delta_beta)>=0.15
fit <- function(s, Mx, Bx, tag){ d <- meta[match(s, meta$sample),]; X <- model.matrix(~idh+age+sex+purity+mgmt, d); tt <- topTable(eBayes(lmFit(Mx[,s], X)), coef=2, number=Inf, sort.by="none")
  db <- rowMeans(Bx[,s[d$idh=="IDH-mutant"]], na.rm=TRUE) - rowMeans(Bx[,s[d$idh=="IDH-wildtype"]], na.rm=TRUE); r <- data.table(cpg=rownames(tt), FDR=tt$adj.P.Val, delta_beta=db)
  cat(tag, "n", length(s), "mut", sum(d$idh=="IDH-mutant"), "| FDR", sum(r$FDR<0.05), "eff", sum(ef(r)), "hyper", sum(ef(r)&r$delta_beta>0), "hypo", sum(ef(r)&r$delta_beta<0), "| overlap with primary", sum(ef(r)&ef(r0)), "Jaccard", round(sum(ef(r)&ef(r0))/sum(ef(r)|ef(r0)),4), "| panel retained", sum(pan$cpg %in% r$cpg[ef(r)]), "\n"); r }
Bn <- B; Bn[na] <- NA; Mn <- log2((Bn+1e-6)/(1-Bn+1e-6))
r_noimp <- fit(s144, Mn, Bn, "no imputation")
r_noout <- fit(setdiff(s144, outf), M, B, "without flagged outliers")
# plate / TSS
meta$tss <- substr(meta$sample, 6, 7); cat("TSS n:", length(unique(meta$tss)), "\n")
t5 <- as.data.table(meta)[, .(n=.N), by=.(tss, proj, grade, idh)]; t5w <- dcast(t5, tss + proj ~ grade + idh, value.var="n", fill=0); t5w$total <- rowSums(t5w[,-(1:2)]); t5w <- t5w[order(-total)]; fwrite(t5w, "results/SuppTable5_TSS_by_IDH_grade.tsv", sep="\t"); print(head(t5w, 8))
g3 <- as.data.table(meta)[grade==3]; tb <- table(g3$tss, g3$idh); cat("grade-3 TSS x IDH: sites", nrow(tb), "; sites with both groups", sum(tb[,1]>0 & tb[,2]>0), "; Fisher sim P", signif(fisher.test(tb, simulate.p.value=TRUE, B=1e5)$p.value,3), "\n")
cat("grade 4 from GBM project:", sum(meta$grade==4 & meta$proj=="GBM"), "; grade 3 from LGG:", sum(meta$grade==3 & meta$proj=="LGG"), "\n")
# TSS-adjusted sensitivity: add tss as blocking via duplicateCorrelation is heavy; use limma with TSS fixed effects for sites with >=5 grade-3 tumors
d <- meta[match(s144, meta$sample),]; big <- names(which(table(d$tss)>=5)); d$tssf <- factor(ifelse(d$tss %in% big, d$tss, "other")); X <- model.matrix(~idh+age+sex+purity+mgmt+tssf, d)
tt <- topTable(eBayes(lmFit(M[,s144], X)), coef=2, number=Inf, sort.by="none"); rt <- data.table(cpg=rownames(tt), FDR=tt$adj.P.Val, delta_beta=r0$delta_beta)
cat("TSS-adjusted (", length(big), "sites + other): FDR", sum(rt$FDR<0.05), "eff", sum(ef(rt)), "of primary retained", sum(ef(rt)&ef(r0)), "; panel", sum(pan$cpg %in% rt$cpg[ef(rt)]), "; logFC cor", round(cor(tt$logFC, r0$logFC),4), "\n")
# included vs excluded grade-3 (144 vs 27)
g <- meta[meta$grade==3,]; g$inc <- g$sample %in% s144
t6 <- rbind(data.table(var="n", inc=sum(g$inc), exc=sum(!g$inc), P=NA), data.table(var="IDH-mutant, n (%)", inc=sprintf("%d (%.1f)", sum(g$idh[g$inc]=="IDH-mutant"), 100*mean(g$idh[g$inc]=="IDH-mutant")), exc=sprintf("%d (%.1f)", sum(g$idh[!g$inc]=="IDH-mutant"), 100*mean(g$idh[!g$inc]=="IDH-mutant")), P=fisher.test(table(g$inc,g$idh))$p.value),
  data.table(var="Age, median (IQR)", inc=sprintf("%.0f (%.0f-%.0f)", median(g$age[g$inc]), quantile(g$age[g$inc],.25), quantile(g$age[g$inc],.75)), exc=sprintf("%.0f (%.0f-%.0f)", median(g$age[!g$inc]), quantile(g$age[!g$inc],.25), quantile(g$age[!g$inc],.75)), P=wilcox.test(age~inc, g)$p.value),
  data.table(var="Female, n (%)", inc=sprintf("%d (%.1f)", sum(g$sex[g$inc]=="Female"), 100*mean(g$sex[g$inc]=="Female")), exc=sprintf("%d (%.1f)", sum(g$sex[!g$inc]=="Female"), 100*mean(g$sex[!g$inc]=="Female")), P=fisher.test(table(g$inc,g$sex))$p.value),
  data.table(var="MGMT methylated, n/known (%)", inc=sprintf("%d/%d (%.1f)", sum(g$mgmt[g$inc]=="Methylated",na.rm=T), sum(!is.na(g$mgmt[g$inc])), 100*mean(g$mgmt[g$inc]=="Methylated",na.rm=T)), exc=sprintf("%d/%d (%.1f)", sum(g$mgmt[!g$inc]=="Methylated",na.rm=T), sum(!is.na(g$mgmt[!g$inc])), 100*mean(g$mgmt[!g$inc]=="Methylated",na.rm=T)), P=fisher.test(table(g$inc,g$mgmt))$p.value),
  data.table(var="Missing purity / MGMT, n", inc="0 / 0", exc=sprintf("%d / %d", sum(is.na(g$purity[!g$inc])), sum(is.na(g$mgmt[!g$inc]))), P=NA), fill=TRUE)
print(t6); fwrite(t6, "results/SuppTable6_included_vs_excluded.tsv", sep="\t"); print(levels(g$sex)); print(table(g$mgmt, useNA="a"))
# external cohort definition sensitivities
fz <- readRDS("results/frozen_score.rds")$fz; raw <- readRDS("results/GSE58218_raw.rds"); ph <- copy(raw$pheno); setnames(ph, c("gsm","title","codel","idh","cimp","tissue"))
au <- function(ids, lab, beta){ Z <- (beta[fz$cpg, ids]-fz$median)/fz$mad; s <- colMeans(Z, na.rm=TRUE); ro <- roc(factor(lab, levels=c("wt","mut")), s, direction="<", quiet=TRUE); set.seed(20260822); ci <- as.numeric(ci.auc(ro, method="bootstrap", boot.n=2000, boot.stratified=TRUE)); sprintf("AUC %.4f (%.4f-%.4f), %d mut / %d wt", ci[2], ci[1], ci[3], sum(lab=="mut"), sum(lab=="wt")) }
k <- ph[idh %in% c("mut","wt")]
cat("GSE58218 primary (intact, non-CIMP-O):", { z <- k[codel=="intact" & cimp!="CIMP-O"]; au(z$gsm, z$idh, raw$beta) }, "\n")
cat("GSE58218 non-methylation fields only (1p/19q intact):", { z <- k[codel=="intact"]; au(z$gsm, z$idh, raw$beta) }, "\n")
cat("GSE58218 no 1p/19q exclusion, all known IDH:", { z <- k; au(z$gsm, z$idh, raw$beta) }, "\n")
cl <- fread("data/cgga/CGGA.Methyl_array_159_clinical.20200506.txt"); setnames(cl, c("id","prs","hist","grade","sex","age","os","event","radio","chemo","idh","codel","mgmt")); cg <- fread("data/cgga/CGGA.Methyl_array_159_probe_level.20200506.txt"); CB <- as.matrix(cg[,-(1:2)]); rownames(CB) <- cg$Probe_ID
z <- cl[grade=="WHO III" & prs=="Primary" & idh %in% c("Mutant","Wildtype")]; cat("CGGA primary grade 3, no histology/1p19q exclusion:", au(z$id, ifelse(z$idh=="Mutant","mut","wt"), CB), "\n")
