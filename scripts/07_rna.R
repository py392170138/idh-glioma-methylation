suppressMessages({library(data.table); library(limma)}); setDTthreads(8)
q <- readRDS("results/tcga_qc.rds"); B <- q$beta; meta <- q$meta; ann <- q$ann
rd <- function(f){ d <- fread(cmd=paste("gzip -dc", f)); m <- as.matrix(d[,-1]); g <- d[[1]]
  iq <- matrixStats::rowIQRs(m, na.rm=TRUE); o <- order(g, -iq, seq_along(g)); k <- o[!duplicated(g[o])]; k <- sort(k); m <- m[k,]; rownames(m) <- g[k]; m }
L <- rd("data/tcga/TCGA.LGG.sampleMap_HiSeqV2.gz"); G <- rd("data/tcga/TCGA.GBM.sampleMap_HiSeqV2.gz")
gs <- intersect(rownames(L), rownames(G)); E <- cbind(L[gs,], G[gs,]); cat("genes", nrow(E), "\n")
E <- E[, substr(colnames(E),14,15)=="01"]; E <- E[, !duplicated(substr(colnames(E),1,12))]; colnames(E) <- substr(colnames(E),1,12)
meta$has_rna <- meta$PATIENT_ID %in% colnames(E); pm <- meta[meta$has_rna,]; cat("pairs", nrow(pm), "g3", sum(pm$grade==3), "\n")
print(table(pm$grade, pm$idh)); cat("purity nonmissing frac", mean(!is.na(pm$purity)), " mgmt", mean(!is.na(pm$mgmt)), "\n")
E <- E[, pm$PATIENT_ID]; M <- log2((B[,pm$sample]+1e-6)/(1-B[,pm$sample]+1e-6)); colnames(M) <- pm$PATIENT_ID; rownames(pm) <- pm$PATIENT_ID
saveRDS(list(expr=E, pm=pm), "results/tcga_rna_paired.rds")
de <- function(sub, form, tag){ d <- pm[sub,]; d <- d[complete.cases(d[,all.vars(form)]),]; X <- model.matrix(form, d)
  f <- eBayes(lmFit(E[,d$PATIENT_ID], X), trend=TRUE, robust=TRUE); tt <- topTable(f, coef="idhIDH-mutant", number=Inf, sort.by="none")
  cat(tag, "n", nrow(d), "tested", nrow(tt), "FDR", sum(tt$adj.P.Val<0.05), "lfc1", sum(tt$adj.P.Val<0.05 & abs(tt$logFC)>=1), "\n"); saveRDS(tt, sprintf("results/de_%s.rds", tag)); d }
d3 <- de(pm$grade==3, ~ idh + age + sex + mgmt, "g3"); d34 <- de(rep(TRUE,nrow(pm)), ~ idh + gradef + age + sex + mgmt, "g34")
# promoter CpG-gene pairs
tok <- strsplit(ann$UCSC_RefGene_Group, ";"); gn <- strsplit(ann$UCSC_RefGene_Name, ";")
pr <- rbindlist(lapply(which(lengths(tok)>0), function(i) data.table(cpg=rownames(ann)[i], gene=gn[[i]], grp=tok[[i]])))
anyp <- pr[, .(p=any(grp %in% c("TSS200","TSS1500","5'UTR","1stExon"))), by=cpg][p==TRUE]$cpg
pr <- unique(pr[cpg %in% anyp, .(cpg, gene)]); pr <- pr[gene %in% rownames(E)]; cat("promoter pairs", nrow(pr), "\n")
saveRDS(pr, "results/promoter_pairs.rds")
resid_mat <- function(Y, X){ Y - t(X %*% qr.coef(qr(X), t(Y))) }
rowcor_sp <- function(A, Bm){ ra <- t(apply(A,1,rank)); rb <- t(apply(Bm,1,rank)); ra <- ra-rowMeans(ra); rb <- rb-rowMeans(rb); rowSums(ra*rb)/sqrt(rowSums(ra^2)*rowSums(rb^2)) }
couple <- function(d, form, tag){
  X <- model.matrix(form, d); id <- d$PATIENT_ID; n <- length(id)
  uc <- unique(pr$cpg); ug <- unique(pr$gene)
  RM <- resid_mat(M[uc,id], X); RE <- resid_mat(E[ug,id], X)
  sdm <- matrixStats::rowSds(M[uc,id]); sde <- matrixStats::rowSds(E[ug,id]); names(sdm) <- uc; names(sde) <- ug
  rho <- rowcor_sp(RM[pr$cpg,], RE[pr$gene,]); rho[sdm[pr$cpg]==0 | sde[pr$gene]==0 | !is.finite(rho)] <- NA
  tstat <- rho*sqrt((n-2)/(1-rho^2)); p <- 2*pt(-abs(tstat), n-2); fdr <- p.adjust(p, "BH")
  o <- data.table(pr, rho=rho, P=p, FDR=fdr); cat(tag, "n", n, "pairs", nrow(o), "finite", sum(is.finite(rho)), "inv", sum(o$FDR<0.05 & o$rho<=-0.30, na.rm=TRUE), "pos", sum(o$FDR<0.05 & o$rho>=0.30, na.rm=TRUE), "\n")
  saveRDS(o, sprintf("results/couple_%s.rds", tag)); o }
c3 <- couple(d3, ~ age + sex + mgmt, "g3")
c34 <- couple(d34, ~ gradef + age + sex + mgmt, "g34")
c3i <- couple(d3, ~ idh + age + sex + mgmt, "g3_idhadj")
c3m <- couple(d3[d3$idh=="IDH-mutant",], ~ age + sex + mgmt, "g3_mut")
c3w <- couple(d3[d3$idh=="IDH-wildtype",], ~ age + sex + mgmt, "g3_wt")
inv <- c3$FDR<0.05 & c3$rho<=-0.30; inv[is.na(inv)] <- FALSE
st <- function(o) o$FDR<0.05 & o$rho<=-0.30 & !is.na(o$rho)
cat("of", sum(inv), "pooled inverse pairs: remain after IDH adj", sum(inv & st(c3i)), "| in mut", sum(inv & st(c3m)), "| in wt", sum(inv & st(c3w)), "| both strata", sum(inv & st(c3m) & st(c3w)), "\n")
cat("median rho among pooled-inverse: pooled", median(c3$rho[inv]), "idhadj", median(c3i$rho[inv],na.rm=T), "mut", median(c3m$rho[inv],na.rm=T), "wt", median(c3w$rho[inv],na.rm=T), "\n")
cat("frac negative rho among pooled-inverse: idhadj", mean(c3i$rho[inv]<0,na.rm=T), "mut", mean(c3m$rho[inv]<0,na.rm=T), "wt", mean(c3w$rho[inv]<0,na.rm=T), "\n")
