suppressMessages({library(data.table); library(pROC)})
fz <- readRDS("results/frozen_score.rds")$fz
au <- function(ids, lab, beta){ Z <- (beta[fz$cpg, ids, drop=FALSE]-fz$median)/fz$mad; s <- colMeans(Z, na.rm=TRUE); ro <- roc(factor(lab, levels=c("wt","mut")), s, direction="<", quiet=TRUE); set.seed(20260822); ci <- suppressWarnings(as.numeric(ci.auc(ro, method="bootstrap", boot.n=2000, boot.stratified=TRUE)))
  data.table(auc=round(as.numeric(auc(ro)),4), lo=round(ci[1],4), hi=round(ci[3],4), mut=sum(lab=="mut"), wt=sum(lab=="wt")) }
raw <- readRDS("results/GSE58218_raw.rds"); ph <- copy(raw$pheno); setnames(ph, c("gsm","title","codel","idh","cimp","tissue")); k <- ph[idh %in% c("mut","wt")]
cl <- fread("data/cgga/CGGA.Methyl_array_159_clinical.20200506.txt"); setnames(cl, c("id","prs","hist","grade","sex","age","os","event","radio","chemo","idh","codel","mgmt")); cg <- fread("data/cgga/CGGA.Methyl_array_159_probe_level.20200506.txt"); CB <- as.matrix(cg[,-(1:2)]); rownames(CB) <- cg$Probe_ID
c2 <- cl[hist!="Normal" & idh %in% c("Mutant","Wildtype")]; c2[, lab := ifelse(idh=="Mutant","mut","wt")]
S <- list("GSE58218 primary definition (1p/19q intact, non-CIMP-O)"=list(k[codel=="intact" & cimp!="CIMP-O"], raw$beta), "GSE58218 non-methylation fields only (1p/19q intact)"=list(k[codel=="intact"], raw$beta), "GSE58218 all tumors with known IDH (no 1p/19q exclusion)"=list(k, raw$beta))
o <- rbindlist(lapply(names(S), function(n) cbind(subset=n, au(S[[n]][[1]]$gsm, S[[n]][[1]]$idh, S[[n]][[2]]))))
C <- list("CGGA all tumors"=c2, "CGGA primary tumors"=c2[prs=="Primary"], "CGGA grade 2"=c2[grade=="WHO II"], "CGGA grade 3, all"=c2[grade=="WHO III"], "CGGA grade 3 primary, no histology or 1p/19q exclusion"=c2[grade=="WHO III" & prs=="Primary"], "CGGA grade 3 primary AA (validation set)"=c2[prs=="Primary" & grade=="WHO III" & hist=="AA" & (is.na(codel) | codel!="Codel")], "CGGA grade 4"=c2[grade=="WHO IV"])
o <- rbind(o, rbindlist(lapply(names(C), function(n) cbind(subset=n, au(C[[n]]$id, C[[n]]$lab, CB))))); fwrite(o, "results/subset_auc.tsv", sep="\t"); options(width=200); print(o)
