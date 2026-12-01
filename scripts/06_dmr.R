suppressMessages({library(data.table); library(limma); library(DMRcate); library(GenomicRanges)})
q <- readRDS("results/tcga_qc.rds"); B <- q$beta; meta <- q$meta; ann <- q$ann
d <- readRDS("results/dmp_g3_full.rds"); r <- d$res; s <- d$samples
ord <- order(ann$chr, ann$pos)
gr <- GRanges(ann$chr, IRanges(ann$pos, ann$pos), stat=r$t, diff=r$delta_beta, rawpval=r$P, ind.fdr=r$FDR, is.sig=r$FDR<0.05)
names(gr) <- r$cpg; gr <- sort(sortSeqlevels(gr))
ca <- new("CpGannotated", ranges=gr)
dm <- dmrcate(ca, lambda=1000, C=2, pcutoff="fdr", min.cpgs=3)
rg <- extractRanges(dm, genome="hg19")
cat("intervals", length(rg), "\n"); print(names(mcols(rg)))
x <- as.data.table(rg); 
ov <- findOverlaps(rg, gr); md <- tapply(gr$diff[subjectHits(ov)], queryHits(ov), mean); nc <- tapply(gr$diff[subjectHits(ov)], queryHits(ov), length)
x$mean_delta_beta <- as.numeric(md); x$n_cpg_mapped <- as.integer(nc)
x$retained <- x$n_cpg_mapped>=3 & abs(x$mean_delta_beta)>=0.10
cat("retained", sum(x$retained), "pos", sum(x$retained & x$mean_delta_beta>0), "neg", sum(x$retained & x$mean_delta_beta<0), "below", sum(!x$retained), "\n")
for (cn in c("Stouffer","HMFDR","Fisher","min_smoothed_fdr")) cat(cn, "retained failing 0.05:", sum(x$retained & x[[cn]]>=0.05), "\n")
print(x[retained==TRUE & (Stouffer>=0.05 | Fisher>=0.05 | HMFDR>=0.05), .(seqnames,start,end,no.cpgs,Stouffer,HMFDR,Fisher,mean_delta_beta,overlapping.genes)])
print(x[retained==TRUE][order(-mean_delta_beta)][1:3, .(seqnames,start,end,no.cpgs,mean_delta_beta,overlapping.genes)])
print(x[retained==TRUE][order(mean_delta_beta)][1:3, .(seqnames,start,end,no.cpgs,mean_delta_beta,overlapping.genes)])
fwrite(x, "results/dmr_all.tsv", sep="\t")
mem <- unique(names(gr)[subjectHits(ov)[x$retained[queryHits(ov)]]]); saveRDS(mem, "results/dmr_member_cpgs.rds"); cat("member cpgs", length(mem), "\n")
