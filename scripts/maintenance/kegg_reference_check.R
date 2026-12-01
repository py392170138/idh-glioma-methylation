# OPTIONAL reference maintenance; not part of the formal workflow and never overwrites the frozen reference.
# Retrieves the current online KEGG collection, stores it under data/ref/maintenance/, and compares it with the frozen collection.
suppressMessages({library(data.table); library(missMethyl)})
dir.create("data/ref/maintenance", recursive=TRUE, showWarnings=FALSE); dir.create("results/maintenance", recursive=TRUE, showWarnings=FALSE)
fr <- readRDS("data/ref/kegg_frozen_2026-11-11.rds"); lv <- missMethyl:::.getKEGG(); saveRDS(lv, sprintf("data/ref/maintenance/kegg_live_%s.rds", Sys.Date()))
sh <- intersect(names(fr$idList), names(lv$idList)); same <- sum(vapply(sh, function(k) setequal(fr$idList[[k]], lv$idList[[k]]), TRUE))
r <- readRDS("results/dmp_g3_full.rds")$res; res <- list()
for (d in c("hyper","hypo")) { sig <- if (d=="hyper") r[FDR<0.05 & delta_beta>=0.15]$cpg else r[FDR<0.05 & delta_beta<=-0.15]$cpg
  a <- gsameth(sig, all.cpg=r$cpg, collection=fr$idList, array.type="450K", prior.prob=TRUE, plot.bias=FALSE); b <- gsameth(sig, all.cpg=r$cpg, collection=lv$idList, array.type="450K", prior.prob=TRUE, plot.bias=FALSE)
  res[[d]] <- data.table(direction=d, frozen_pathways=nrow(a), live_pathways=nrow(b), shared_pathways=length(sh), shared_with_identical_gene_sets=same, frozen_links=sum(lengths(fr$idList)), live_links=sum(lengths(lv$idList)),
    frozen_sig=sum(a$FDR<0.05), live_sig=sum(b$FDR<0.05), max_abs_P_diff_shared=max(abs(a[sh,"P.DE"]-b[sh,"P.DE"]))) }
o <- rbindlist(res); o$live_retrieved <- as.character(Sys.Date()); fwrite(o, "results/maintenance/kegg_live_comparison.tsv", sep="\t"); print(o)
