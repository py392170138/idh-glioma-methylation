suppressMessages(library(data.table)); q <- readRDS("results/tcga_qc.rds"); meta <- as.data.table(q$meta); s144 <- readRDS("results/dmp_g3_full.rds")$samples
a <- fread("data/tcga/TCGA.LGG.sampleMap_LGG_clinicalMatrix", select=c("sampleID","_GENOMIC_ID_TCGA_LGG_hMethyl450")); b <- fread("data/tcga/TCGA.GBM.sampleMap_GBM_clinicalMatrix"); bc <- grep("hMethyl450$", names(b), value=TRUE); print(bc); b <- b[, c("sampleID", bc[1]), with=FALSE]
setnames(a, c("sample","barcode")); setnames(b, c("sample","barcode")); m <- merge(meta, rbind(a,b), by="sample", all.x=TRUE, sort=FALSE); cat("barcodes found", sum(m$barcode!="" & !is.na(m$barcode)), "of", nrow(m), "\n")
# TCGA aliquot barcode: TCGA-TSS-participant-sample+vial-portion+analyte-plate-center (7 hyphen-delimited fields); plate = field 6, tissue-source site = field 2
m[, nfield := lengths(strsplit(barcode, "-"))][, plate := tstrsplit(barcode, "-")[[6]]][, tss := tstrsplit(barcode, "-")[[2]]][, center := tstrsplit(barcode, "-")[[7]]]
chk <- m[, .(sample, barcode, n_fields=nfield, prefix_matches_sample=substr(barcode,1,15)==sample, analyte_is_DNA=grepl("D$", tstrsplit(barcode, "-")[[5]]), plate_format_ok=grepl("^[A-Z0-9]{4}$", plate), tss_matches_sample=tss==substr(sample,6,7), center_05=center=="05")]
dir.create("results/qc", recursive=TRUE, showWarnings=FALSE); fwrite(chk, "results/qc/plate_mapping_check.tsv", sep="\t")
cat("barcode checks (all must be TRUE):", sapply(chk[, .(n7=n_fields==7, prefix_matches_sample, analyte_is_DNA, plate_format_ok, tss_matches_sample, center_05)], all), "| missing barcodes:", sum(is.na(m$barcode) | m$barcode==""), "| duplicated:", anyDuplicated(m$barcode), "\n")
stopifnot(all(chk$n_fields==7), all(chk$prefix_matches_sample), all(chk$plate_format_ok), all(chk$tss_matches_sample), !anyDuplicated(m$barcode))
set.seed(20260822)
w <- dcast(m[, .N, by=.(plate, proj, grade, idh)], plate + proj ~ grade + idh, value.var="N", fill=0); w$total <- rowSums(w[,-(1:2)]); w <- w[order(proj,-total)]; options(width=200); print(w)
fwrite(w, "results/SuppTable5b_plate_by_IDH_grade.tsv", sep="\t"); fwrite(m[, .(sample, barcode, plate, tss, proj, grade, idh, in_primary_model=sample %in% s144)], "results/SuppTable5c_sample_plate_map.tsv", sep="\t")
g <- m[grade==3]; tb <- table(g$plate, g$idh); cat("grade-3 plates", nrow(tb), "with both IDH groups", sum(tb[,1]>0&tb[,2]>0), "tumors on mixed plates", sum(tb[tb[,1]>0&tb[,2]>0,]), "Fisher P", signif(fisher.test(tb, simulate.p.value=TRUE, B=1e5)$p.value,3), "\n")
cat("plates shared between LGG and GBM:", length(intersect(m[proj=="LGG"]$plate, m[proj=="GBM"]$plate)), "\n"); saveRDS(m, "results/meta_plate.rds")
# plate-adjusted DMP sensitivity (plates with >=5 of the 144, others pooled)
suppressMessages(library(limma)); B <- q$beta; M <- log2((B+1e-6)/(1-B+1e-6)); d <- as.data.frame(m[match(s144, sample)]); big <- names(which(table(d$plate)>=5)); d$pf <- factor(ifelse(d$plate %in% big, d$plate, "other"))
X <- model.matrix(~idh+age+sex+purity+mgmt+pf, d); cat("rank ok", qr(X)$rank==ncol(X), "plates", length(big), "\n"); tt <- topTable(eBayes(lmFit(M[,s144], X)), coef=2, number=Inf, sort.by="none"); r0 <- readRDS("results/dmp_g3_full.rds")$res
ef0 <- r0$FDR<0.05 & abs(r0$delta_beta)>=0.15; efp <- tt$adj.P.Val<0.05 & abs(r0$delta_beta)>=0.15; pan <- readRDS("results/panel.rds")$panel
cat("plate-adjusted: FDR", sum(tt$adj.P.Val<0.05), "eff", sum(efp), "primary DMPs retained", sum(efp&ef0), sprintf("(%.1f%%)", 100*sum(efp&ef0)/sum(ef0)), "panel", sum(pan$cpg %in% r0$cpg[efp]), "logFC cor", round(cor(tt$logFC, r0$logFC),4), "\n")
