# Fully held-out repeated 5-fold cross-validation of the 20-CpG feature.
# Every data-dependent step is fitted in the training tumors and applied to the test tumors:
#   probe missingness filter, probe-median imputation, DMP model, coupling filter, ranking, and score standardization.
# Data-independent steps (sex-chromosome, cross-reactive, SNP, non-CpG probe exclusion; per-sample ssGSEA and MCP-counter scores) are computed once.
suppressMessages({library(data.table); library(limma); library(GSVA); library(MCPcounter); library(minfi); library(IlluminaHumanMethylation450kanno.ilmn12.hg19)})
x <- readRDS("results/tcga_beta_raw295.rds"); Braw <- x$beta; q <- readRDS("results/tcga_qc.rds"); meta <- q$meta; ref <- readRDS("results/dmrcate_ref.rds")
ann <- as.data.frame(getAnnotation(IlluminaHumanMethylation450kanno.ilmn12.hg19))[rownames(Braw),]
badsnp <- unique(as.character(ref$snpsall$probe[ref$snpsall$distances <= 2 & ref$snpsall$mafs > 0.05]))
indep <- !(ann$chr %in% c("chrX","chrY")) & !(rownames(Braw) %in% as.character(ref$crosshyb)) & !(rownames(Braw) %in% badsnp) & grepl("^cg", rownames(Braw))
Braw <- Braw[indep, meta$sample]; rm(x); cat("probes after data-independent filters:", nrow(Braw), "\n")
r0 <- readRDS("results/tcga_rna_paired.rds"); E <- r0$expr; pm <- r0$pm; pr <- readRDS("results/promoter_pairs.rds"); f0 <- readRDS("results/feature20.rds")
L <- strsplit(readLines("data/ref/h.all.v2026.1.Hs.symbols.gmt"), "\t"); gm <- lapply(L, function(z) z[-(1:2)]); names(gm) <- sapply(L, `[`, 1)
H5 <- c("HALLMARK_HYPOXIA","HALLMARK_INTERFERON_GAMMA_RESPONSE","HALLMARK_INFLAMMATORY_RESPONSE","HALLMARK_COMPLEMENT","HALLMARK_IL6_JAK_STAT3_SIGNALING")
ssr <- gsva(ssgseaParam(E, gm[H5], normalize=FALSE), verbose=FALSE)                      # per-sample statistic, no cohort-level normalization
mg <- fread("data/ref/mcp_genes.txt"); setnames(mg, c("sym","pop","entrez","ens"))
pops <- c("T cells","CD8 T cells","Cytotoxic lymphocytes","NK cells","B lineage","Monocytic lineage","Myeloid dendritic cells","Neutrophils","Endothelial cells","Fibroblasts")
mc <- MCPcounter.estimate(E, featuresType="HUGO_symbols", genes=data.frame(`HUGO symbols`=mg$sym, `Cell population`=mg$pop, check.names=FALSE))[pops,]   # per-sample mean of marker genes
RAW <- rbind(ssr, mc)
resid_mat <- function(Y, X){ Y - t(X %*% qr.coef(qr(X), t(Y))) }
rowcor_sp <- function(A, Bm){ ra <- t(apply(A,1,rank)); rb <- t(apply(Bm,1,rank)); ra <- ra-rowMeans(ra); rb <- rb-rowMeans(rb); rowSums(ra*rb)/sqrt(rowSums(ra^2)*rowSums(rb^2)) }
rr <- function(a,b) residuals(lm(rank(a) ~ b))
set.seed(20260822); fold_res <- list(); pooled <- list(); sel <- list(); audit <- list()
for (rep in 1:10) { fold <- integer(nrow(meta)); for (g in levels(meta$idh)) { i <- which(meta$idh==g); fold[i] <- sample(rep(1:5, length.out=length(i))) }
  heldF <- rep(NA_real_, nrow(pm)); names(heldF) <- pm$PATIENT_ID; heldS <- matrix(NA_real_, nrow(RAW), nrow(pm), dimnames=list(rownames(RAW), pm$PATIENT_ID))
  for (k in 1:5) { tr <- meta[fold!=k,]; te <- meta[fold==k,]
    keep <- rowMeans(is.na(Braw[, tr$sample])) <= 0.05; B <- Braw[keep,]; med <- matrixStats::rowMedians(B[, tr$sample], na.rm=TRUE)          # training-only filter and medians
    idx <- which(is.na(B), arr.ind=TRUE); B[idx] <- med[idx[,1]]; M <- log2((B+1e-6)/(1-B+1e-6))
    d <- tr[tr$grade==3,]; d <- d[complete.cases(d[,c("age","sex","purity","mgmt")]),]; X <- model.matrix(~idh+age+sex+purity+mgmt, d)
    tt <- topTable(eBayes(lmFit(M[,d$sample], X)), coef=2, number=Inf, sort.by="none")
    rk <- data.table(cpg=rownames(tt), FDR=tt$adj.P.Val, delta_beta=rowMeans(B[,d$sample[d$idh=="IDH-mutant"]]) - rowMeans(B[,d$sample[d$idh=="IDH-wildtype"]]))
    dp <- pm[pm$grade==3 & pm$PATIENT_ID %in% tr$PATIENT_ID & !is.na(pm$mgmt),]; Xc <- model.matrix(~age+sex+mgmt, dp); id <- dp$PATIENT_ID; nn <- length(id)
    prk <- pr[cpg %in% rownames(M)]; ME <- M[unique(prk$cpg), dp$sample]; colnames(ME) <- id
    rho <- rowcor_sp(resid_mat(ME, Xc)[prk$cpg,], resid_mat(E[unique(prk$gene), id], Xc)[prk$gene,]); p <- 2*pt(-abs(rho*sqrt((nn-2)/(1-rho^2))), nn-2); cpa <- data.table(prk, rho=rho, FDR=p.adjust(p,"BH"))
    st <- cpa[FDR<0.05 & abs(rho)>=0.30]; e <- rk[FDR<0.05 & abs(delta_beta)>=0.15 & cpg %in% st$cpg][order(FDR, -abs(delta_beta), cpg)][1:20]
    tp <- pm[pm$PATIENT_ID %in% te$PATIENT_ID,]; trp <- pm$PATIENT_ID[pm$PATIENT_ID %in% tr$PATIENT_ID]
    f <- colMeans(sign(e$delta_beta)*B[e$cpg, tp$sample, drop=FALSE]); names(f) <- tp$PATIENT_ID
    ftr <- colMeans(sign(e$delta_beta)*B[e$cpg, pm$sample[match(trp, pm$PATIENT_ID)], drop=FALSE]); fz <- (f-mean(ftr))/sd(ftr)                 # standardize with training mean and SD
    Sz <- (RAW[, tp$PATIENT_ID]-rowMeans(RAW[, trp]))/matrixStats::rowSds(RAW[, trp])
    heldF[tp$PATIENT_ID] <- fz; heldS[, tp$PATIENT_ID] <- Sz
    fold_res[[length(fold_res)+1]] <- data.table(rep=rep, fold=k, n_test=nrow(tp), score=rownames(RAW), rho=sapply(rownames(RAW), function(s) cor(f, RAW[s, tp$PATIENT_ID], method="spearman")),
      rho_adj=sapply(rownames(RAW), function(s) cor(rr(f, tp$idh), rr(RAW[s, tp$PATIENT_ID], tp$idh))))
    sel[[length(sel)+1]] <- data.table(rep=rep, fold=k, cpg=e$cpg); audit[[length(audit)+1]] <- data.table(rep=rep, fold=k, n_train=nrow(tr), n_test=nrow(te), probes_after_training_filter=sum(keep), train_dmp_n=nrow(d), train_pairs_n=nn, test_paired=nrow(tp), overlap_with_full_sample_20=sum(e$cpg %in% f0$cpg)) }
  pooled[[rep]] <- data.table(rep=rep, score=rownames(RAW), rho_pooled=sapply(rownames(RAW), function(s) cor(heldF, heldS[s,], method="spearman")), rho_pooled_adj=sapply(rownames(RAW), function(s) cor(rr(heldF, pm$idh), rr(heldS[s,], pm$idh))))
  cat("rep", rep, "done\n") }
fr <- rbindlist(fold_res); zc <- function(r, n) tanh(sum((n-3)*atanh(r))/sum(n-3))                                                         # Fisher-z combination across the five test folds
cv <- merge(fr[, .(rho=zc(rho, n_test), rho_adj=zc(rho_adj, n_test)), by=.(rep, score)], rbindlist(pooled), by=c("rep","score")); fwrite(cv, "results/feature20_cv.tsv", sep="\t"); fwrite(fr, "results/feature20_cv_by_fold.tsv", sep="\t")
au <- rbindlist(audit); fwrite(au, "results/feature20_cv_audit.tsv", sep="\t"); sl <- rbindlist(sel); fwrite(sl[, .(n_training_sets=.N), by=cpg][order(-n_training_sets)], "results/feature20_cv_selection_frequency.tsv", sep="\t")
options(width=220); print(cv[, .(foldwise=round(median(rho),3), lo=round(min(rho),3), hi=round(max(rho),3), foldwise_adj=round(median(rho_adj),3), lo_adj=round(min(rho_adj),3), hi_adj=round(max(rho_adj),3), pooled=round(median(rho_pooled),3), pooled_adj=round(median(rho_pooled_adj),3)), by=score])
cat("distinct CpGs:", uniqueN(sl$cpg), "| mean overlap with full-sample 20:", mean(au$overlap_with_full_sample_20), "| probes retained per training set: range", range(au$probes_after_training_filter), "\n")
