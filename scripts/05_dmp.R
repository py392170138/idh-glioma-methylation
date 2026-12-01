suppressMessages({library(data.table); library(limma); library(minfi); library(IlluminaHumanMethylation450kanno.ilmn12.hg19)})
x <- readRDS("results/tcga_beta_raw295.rds"); B <- x$beta; meta <- as.data.frame(x$meta)
ref <- readRDS("results/dmrcate_ref.rds")
ann <- as.data.frame(getAnnotation(IlluminaHumanMethylation450kanno.ilmn12.hg19))[rownames(B),]
badsnp <- unique(as.character(ref$snpsall$probe[ref$snpsall$distances <= 2 & ref$snpsall$mafs > 0.05]))
miss <- rowMeans(is.na(B))
keep <- miss <= 0.05 & !(ann$chr %in% c("chrX","chrY")) & !(rownames(B) %in% as.character(ref$crosshyb)) & !(rownames(B) %in% badsnp) & grepl("^cg", rownames(B))
B <- B[keep,]; ann <- ann[keep,]; cat("retained", dim(B), "\n")
na <- is.na(B); cat("imputed values", sum(na), "\n")
meta$idh <- factor(meta$idh, levels=c("IDH-wildtype","IDH-mutant"))
imp_by <- data.frame(group=c("IDH-mutant","IDH-wildtype","LGG","GBM","grade3","grade4"),
  n_samples=c(sum(meta$idh=="IDH-mutant"),sum(meta$idh=="IDH-wildtype"),sum(meta$proj=="LGG"),sum(meta$proj=="GBM"),sum(meta$grade==3),sum(meta$grade==4)),
  n_imputed=c(sum(na[,meta$idh=="IDH-mutant"]),sum(na[,meta$idh=="IDH-wildtype"]),sum(na[,meta$proj=="LGG"]),sum(na[,meta$proj=="GBM"]),sum(na[,meta$grade==3]),sum(na[,meta$grade==4])))
imp_by$per_sample <- imp_by$n_imputed/imp_by$n_samples; print(imp_by); fwrite(imp_by, "results/imputation_by_group.tsv", sep="\t")
cat("probes with any imputed value", sum(rowSums(na)>0), "\n")
Braw <- B
med <- matrixStats::rowMedians(B, na.rm=TRUE); idx <- which(na, arr.ind=TRUE); B[idx] <- med[idx[,1]]
M <- log2((B+1e-6)/(1-B+1e-6))
meta$age <- as.numeric(meta$AGE); meta$sex <- factor(meta$SEX); meta$purity <- as.numeric(meta$PURITY_ABSOLUTE); meta$mgmt <- factor(meta$MGMT_PROMOTER_STATUS)
meta$gradef <- factor(meta$grade)
print(sapply(meta[,c("age","sex","purity","mgmt")], function(v) sum(is.na(v))))
saveRDS(list(beta=B, na=na, meta=meta, ann=ann), "results/tcga_qc.rds")
fit1 <- function(sub, form, tag){
  d <- meta[sub,]; cc <- complete.cases(d[, all.vars(form)]); d <- d[cc,]; s <- d$sample
  X <- model.matrix(form, d); f <- eBayes(lmFit(M[,s], X))
  tt <- topTable(f, coef="idhIDH-mutant", number=Inf, sort.by="none")
  db <- rowMeans(B[,s[d$idh=="IDH-mutant"]]) - rowMeans(B[,s[d$idh=="IDH-wildtype"]])
  r <- data.table(cpg=rownames(tt), logFC=tt$logFC, t=tt$t, P=tt$P.Value, FDR=tt$adj.P.Val, delta_beta=db,
                  mean_mut=rowMeans(B[,s[d$idh=="IDH-mutant"]]), mean_wt=rowMeans(B[,s[d$idh=="IDH-wildtype"]]))
  cat(tag, "n", nrow(d), "mut", sum(d$idh=="IDH-mutant"), "wt", sum(d$idh=="IDH-wildtype"),
      "| FDR<.05", sum(r$FDR<0.05), "| eff", sum(r$FDR<0.05 & abs(r$delta_beta)>=0.15),
      "hyper", sum(r$FDR<0.05 & r$delta_beta>=0.15), "hypo", sum(r$FDR<0.05 & r$delta_beta<=-0.15), "\n")
  saveRDS(list(res=r, samples=s), sprintf("results/dmp_%s.rds", tag)); r
}
g3 <- meta$grade==3; all <- rep(TRUE, nrow(meta))
r_full <- fit1(g3, ~ idh + age + sex + purity + mgmt, "g3_full")
r_min  <- fit1(g3, ~ idh + age + sex, "g3_min")
r_b    <- fit1(all, ~ idh + gradef + age + sex + purity + mgmt, "g34_full")
r_bm   <- fit1(all, ~ idh + gradef + age + sex, "g34_min")
# minimal model restricted to the same 144 complete cases
s144 <- readRDS("results/dmp_g3_full.rds")$samples
r_min144 <- fit1(meta$sample %in% s144, ~ idh + age + sex, "g3_min144")
ef <- function(r) r$FDR<0.05 & abs(r$delta_beta)>=0.15
cat("overlap full vs min:", sum(ef(r_full)&ef(r_min)), "of full", sum(ef(r_full)), "min", sum(ef(r_min)), "\n")
cat("sign concord among full eff:", mean(sign(r_full$delta_beta[ef(r_full)])==sign(r_min$delta_beta[ef(r_full)])), "\n")
cat("cor delta-beta:", cor(r_full$delta_beta, r_min$delta_beta), " cor logFC:", cor(r_full$logFC, r_min$logFC), "\n")
for (c in c("cg24934561","cg07601542")) print(r_full[cpg==c])
