suppressMessages({library(data.table); library(fgsea); library(missMethyl); library(org.Hs.eg.db)})
q <- readRDS("results/tcga_qc.rds"); ann <- q$ann; r <- readRDS("results/dmp_g3_full.rds")$res
L <- strsplit(readLines("data/ref/h.all.v2026.1.Hs.symbols.gmt"), "\t"); gm <- lapply(L, function(z) z[-(1:2)]); names(gm) <- sapply(L, `[`, 1)
cat("FDR exactly zero:", sum(r$FDR==0), " min FDR", min(r$FDR), "\n")
st <- sign(r$delta_beta) * -log10(r$FDR); g <- strsplit(ann[r$cpg, "UCSC_RefGene_Name"], ";")
dt <- data.table(cpg=rep(r$cpg, lengths(g)), gene=unlist(g), st=rep(st, lengths(g))); dt <- unique(dt)[order(gene, -abs(st), cpg)]; rk <- dt[!duplicated(gene)]
v <- setNames(rk$st, rk$gene); cat("ranked genes", length(v), "\n")
set.seed(20260822); fg <- fgseaMultilevel(gm, v, minSize=10, maxSize=500, eps=0, nproc=1); fg <- as.data.table(fg)
cat("sets tested", nrow(fg), "\n"); fg[, dir := ifelse(NES>0,"hyper","hypo")][, FDR_dir := p.adjust(pval,"BH"), by=dir]
H5 <- c("HALLMARK_HYPOXIA","HALLMARK_INTERFERON_GAMMA_RESPONSE","HALLMARK_INFLAMMATORY_RESPONSE","HALLMARK_COMPLEMENT","HALLMARK_IL6_JAK_STAT3_SIGNALING")
options(width=200); print(fg[order(pval), .(pathway=sub("HALLMARK_","",pathway), size, NES=round(NES,3), P=signif(pval,3), FDR50=signif(padj,3), FDR_dir=signif(FDR_dir,3))][1:50])
set.seed(20260822); fg5 <- as.data.table(fgseaMultilevel(gm[H5], v, minSize=10, maxSize=500, eps=0, nproc=1)); print(fg5[, .(pathway, NES=round(NES,3), padj=signif(padj,3))])
fg$leadingEdge <- sapply(fg$leadingEdge, paste, collapse=";"); fwrite(fg, "results/SuppTable2_hallmark_fgsea_all50.tsv", sep="\t")
# gsameth with probe-number adjustment
ent <- suppressMessages(lapply(gm, function(s) na.omit(mapIds(org.Hs.eg.db, s, "ENTREZID", "SYMBOL"))))
for (d in c("hyper","hypo")) { sig <- if (d=="hyper") r[FDR<0.05 & delta_beta>=0.15]$cpg else r[FDR<0.05 & delta_beta<=-0.15]$cpg
  gs <- gsameth(sig.cpg=sig, all.cpg=r$cpg, collection=ent, array.type="450K", prior.prob=TRUE, plot.bias=FALSE); gs$set <- rownames(gs); gs <- as.data.table(gs)[order(P.DE)]
  cat("gsameth", d, ": sets FDR<0.05:", sum(gs$FDR<0.05), "\n"); print(gs[set %in% H5 | FDR<0.05, .(set=sub("HALLMARK_","",set), N, DE, P=signif(P.DE,3), FDR=signif(FDR,3))]); fwrite(gs, sprintf("results/hallmark_gsameth_%s.tsv", d), sep="\t") }
