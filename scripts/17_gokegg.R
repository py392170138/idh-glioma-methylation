# GO (missMethyl gometh, local annotation), KEGG (missMethyl gsameth on the frozen, checksum-verified collection), Reactome (ReactomePA, local reactome.db).
suppressMessages({library(data.table); library(missMethyl); library(ReactomePA); library(org.Hs.eg.db)})
KF <- "data/ref/kegg_frozen_2026-11-11.rds"
sums <- read.table("data/metadata/SHA256SUMS.txt", col.names=c("sha256","path"), stringsAsFactors=FALSE)
stopifnot(KF %in% sums$path, unname(tools::sha256sum(KF)) == sums$sha256[sums$path == KF])
kg <- readRDS(KF); cat("frozen KEGG: pathways", length(kg$idList), "links", sum(lengths(kg$idList)), "\n")
q <- readRDS("results/tcga_qc.rds"); ann <- q$ann; r <- readRDS("results/dmp_g3_full.rds")$res; out <- list()
for (d in c("hyper","hypo")) { sig <- if (d=="hyper") r[FDR<0.05 & delta_beta>=0.15]$cpg else r[FDR<0.05 & delta_beta<=-0.15]$cpg
  go <- gometh(sig, all.cpg=r$cpg, collection="GO", array.type="450K", prior.prob=TRUE, plot.bias=FALSE); go$id <- rownames(go); cat(d, "GO sig", sum(go$FDR<0.05), "\n")
  kgr <- gsameth(sig.cpg=sig, all.cpg=r$cpg, collection=kg$idList, array.type="450K", prior.prob=TRUE, plot.bias=FALSE); kgr$id <- rownames(kgr)
  kgr$Description <- kg$idTable[match(kgr$id, kg$idTable[[1]]), 2]; cat(d, "KEGG tested", nrow(kgr), "sig", sum(kgr$FDR<0.05), "\n"); fwrite(as.data.table(kgr), sprintf("results/kegg_frozen_%s.tsv", d), sep="\t")
  sy <- function(c) unique(unlist(strsplit(ann[c,"UCSC_RefGene_Name"], ";"))); ez <- function(s) na.omit(unique(suppressMessages(mapIds(org.Hs.eg.db, s, "ENTREZID", "SYMBOL"))))
  re <- as.data.frame(enrichPathway(ez(sy(sig)), organism="human", universe=ez(sy(r$cpg)), pAdjustMethod="BH", pvalueCutoff=0.05, qvalueCutoff=1)); cat(d, "Reactome sig", sum(re$p.adjust<0.05), "\n")
  out[[d]] <- list(go=go, kegg=kgr, reactome=re) }
saveRDS(out, "results/enrich_gokeggreactome.rds")
