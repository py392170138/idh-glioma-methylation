suppressMessages({library(data.table); library(pROC); library(minfi); library(IlluminaHumanMethylation450kanno.ilmn12.hg19)})
q <- readRDS("results/tcga_qc.rds"); B <- q$beta; meta <- q$meta; ann <- q$ann
P <- readRDS("results/panel.rds"); pan <- P$panel; el <- P$eligible; fz <- readRDS("results/frozen_score.rds")$fz
cl <- fread("data/cgga/CGGA.Methyl_array_159_clinical.20200506.txt"); setnames(cl, c("id","prs","hist","grade","sex","age","os","event","radio","chemo","idh","codel","mgmt"))
cg <- fread("data/cgga/CGGA.Methyl_array_159_probe_level.20200506.txt"); CB <- as.matrix(cg[,-(1:2)]); rownames(CB) <- cg$Probe_ID
cat("clinical ids in matrix:", sum(cl$id %in% colnames(CB)), "of", nrow(cl), "; matrix cols", ncol(CB), "dup ids", anyDuplicated(cl$id), "\n")
cat("probes:", nrow(CB), "cg-prefixed", sum(grepl("^cg", rownames(CB))), "in HM450 manifest", sum(rownames(CB) %in% rownames(getAnnotation(IlluminaHumanMethylation450kanno.ilmn12.hg19))), "in TCGA retained", sum(rownames(CB) %in% rownames(B)), "\n")
sh <- intersect(rownames(CB), rownames(B)); tum <- cl[hist!="Normal"]$id
cat("beta orientation: Spearman of probe means CGGA tumors vs TCGA:", round(cor(rowMeans(CB[sh,tum],na.rm=TRUE), rowMeans(B[sh,]), method="spearman"),3), "\n")
cat("beta units: range", range(CB,na.rm=TRUE), "median", median(CB,na.rm=TRUE), "NA", sum(is.na(CB)), "\n")
sc <- function(ids){ Z <- (CB[pan$cpg, ids]-fz$median)/fz$mad; colMeans(Z) }
au <- function(d){ ro <- roc(factor(d$idh, levels=c("Wildtype","Mutant")), d$score, direction="<", quiet=TRUE); set.seed(20260822); ci <- as.numeric(ci.auc(ro, method="bootstrap", boot.n=2000, boot.stratified=TRUE, progress="none")); c(auc=ci[2], lo=ci[1], hi=ci[3], mut=sum(d$idh=="Mutant"), wt=sum(d$idh=="Wildtype")) }
k <- cl[hist!="Normal" & idh %in% c("Mutant","Wildtype")]; k$score <- sc(k$id); k$raw <- colMeans(CB[pan$cpg, k$id])
sub <- list(all_tumors=k, primary=k[prs=="Primary"], grade2=k[grade=="WHO II"], grade3_all=k[grade=="WHO III"], grade3_AA_primary=k[grade=="WHO III" & hist=="AA"], grade3_oligo=k[grade=="WHO III" & hist %in% c("AO","AOA","rAO")], grade4=k[grade=="WHO IV"])
o <- rbindlist(lapply(names(sub), function(n) data.table(subset=n, t(round(au(sub[[n]]),4))))); print(o); fwrite(o, "results/cgga_audit_auc.tsv", sep="\t")
# cohort-wide IDH effect across eligible CpGs, all tumors
m <- k$idh=="Mutant"; d_all <- rowMeans(CB[el$cpg, k$id[m]]) - rowMeans(CB[el$cpg, k$id[!m]])
cat("all CGGA tumors (", sum(m), "mut /", sum(!m), "wt ): direction concordance over 3,416 DMPs", round(100*mean(sign(d_all)==sign(el$delta_beta)),2), "%; Spearman with TCGA delta", round(cor(d_all, el$delta_beta, method="spearman"),3), "; panel concordant", sum(d_all[match(pan$cpg, el$cpg)]>0), "/15; median |delta|", round(median(abs(d_all)),3), "vs TCGA", round(median(abs(el$delta_beta)),3), "\n")
for (g in c("WHO II","WHO III","WHO IV")) { kk <- k[grade==g]; mm <- kk$idh=="Mutant"; dd <- rowMeans(CB[el$cpg, kk$id[mm]]) - rowMeans(CB[el$cpg, kk$id[!mm]]); cat(g, sum(mm), "/", sum(!mm), ": concordance", round(100*mean(sign(dd)==sign(el$delta_beta)),2), "rho", round(cor(dd, el$delta_beta, method="spearman"),3), "\n") }
# normals as negative control and G-CIMP bimodality
nrm <- cl[hist=="Normal"]$id; cat("panel mean beta: normals", round(mean(CB[pan$cpg,nrm]),3), "| mut", round(mean(k$raw[m]),3), "| wt", round(mean(k$raw[!m]),3), "\n")
# unsupervised: does CGGA show a G-CIMP axis at all? PC1 of top-variable probes vs IDH
v <- order(-matrixStats::rowVars(CB[,k$id]))[1:2000]; pc <- prcomp(t(CB[v,k$id]), scale.=FALSE); pv <- summary(pc)$importance[2,1:2]
cat("CGGA PCA top-2000 variable probes: PC1 var", round(100*pv[1],1), "% AUC of PC1 for IDH", round(max(auc(roc(k$idh, pc$x[,1], quiet=TRUE)), 1-auc(roc(k$idh, pc$x[,1], quiet=TRUE))),3), "; PC2 var", round(100*pv[2],1), "AUC", round(as.numeric(auc(roc(k$idh, pc$x[,2], quiet=TRUE))),3), "\n")
# best achievable in CGGA among eligible (apparent, for context only)
bst <- sapply(el$cpg, function(c) as.numeric(auc(roc(k$idh, CB[c,k$id], quiet=TRUE, direction="<", levels=c("Wildtype","Mutant"))))); cat("per-CpG apparent AUC over eligible in all CGGA tumors: median", round(median(bst),3), "max", round(max(bst),3), "n>0.8:", sum(bst>0.8), "\n")
# TCGA restricted to the 27K-shared probes: is G-CIMP visible there?
cat("TCGA on the same 3,416 CpGs: median |delta-beta|", round(median(abs(el$delta_beta)),3), "\n")
print(table(k$idh, k$mgmt, useNA="a"))
# ---- cohort-wide single-CpG discrimination by stratum (all 3,416 shared DMPs, oriented by discovery sign)
strata <- list("all tumors"=k, "grade 2"=k[grade=="WHO II"], "grade 3"=k[grade=="WHO III"], "grade 3 primary AA (validation set)"=k[prs=="Primary" & grade=="WHO III" & hist=="AA" & (is.na(codel) | codel!="Codel")], "grade 4"=k[grade=="WHO IV"])
pc_ <- rbindlist(lapply(names(strata), function(n){ d <- strata[[n]]; y <- d$idh=="Mutant"; X <- CB[el$cpg, d$id]*sign(el$delta_beta)
  au <- apply(X, 1, function(v){ r <- rank(v); (sum(r[y]) - sum(y)*(sum(y)+1)/2)/(sum(y)*sum(!y)) })
  data.table(stratum=n, mut=sum(y), wt=sum(!y), median_auc=median(au), q25=quantile(au,.25), q75=quantile(au,.75), max_auc=max(au), n_auc_ge_0.8=sum(au>=0.8), n_auc_ge_0.7=sum(au>=0.7), panel_median_auc=median(au[match(pan$cpg, el$cpg)]), panel_max_auc=max(au[match(pan$cpg, el$cpg)])) }))
fwrite(pc_, "results/cgga_audit_single_cpg_by_stratum.tsv", sep="\t"); print(pc_[, lapply(.SD, function(v) if (is.numeric(v)) round(v,3) else v)])
vs <- strata[["grade 3 primary AA (validation set)"]]; cat("validation IDs:", nrow(vs), "all Primary:", all(vs$prs=="Primary"), table(vs$idh), "\n"); fwrite(vs[, .(id, prs, hist, grade, idh, codel)], "results/cgga_validation_ids.tsv", sep="\t")
