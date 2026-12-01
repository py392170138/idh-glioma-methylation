suppressMessages({library(data.table)})
q <- readRDS("results/tcga_qc.rds"); B <- q$beta; meta <- q$meta; ann <- q$ann; na <- q$na
r <- readRDS("results/dmp_g3_full.rds")$res; cp <- readRDS("results/couple_g3.rds"); mem <- readRDS("results/dmr_member_cpgs.rds")
# external cohorts
a <- readRDS("results/GSE123678_raw.rds"); pa <- a$pheno; setnames(pa, c("gsm","title","disease","gender","idh","grade"))
pa <- pa[grade=="Grade IIII" & idh %in% c("IDHmut","IDHwt")]; pa[, idh := fifelse(idh=="IDHmut","IDH-mutant","IDH-wildtype")]
b <- readRDS("results/GSE58218_raw.rds"); pb <- b$pheno; setnames(pb, c("gsm","title","codel","idh","cimp","tissue")); pb_all <- copy(pb)
pb <- pb[codel=="intact" & cimp!="CIMP-O" & idh %in% c("mut","wt")]; pb[, idh := fifelse(idh=="mut","IDH-mutant","IDH-wildtype")]
cl <- fread("data/cgga/CGGA.Methyl_array_159_clinical.20200506.txt"); setnames(cl, c("id","prs","hist","grade","sex","age","os","event","radio","chemo","idh","codel","mgmt"))
pc <- cl[prs=="Primary" & grade=="WHO III" & hist=="AA" & idh %in% c("Mutant","Wildtype") & (is.na(codel) | codel!="Codel")]; pc[, idh := fifelse(idh=="Mutant","IDH-mutant","IDH-wildtype")]
cg <- fread("data/cgga/CGGA.Methyl_array_159_probe_level.20200506.txt"); CB <- as.matrix(cg[,-(1:2)]); rownames(CB) <- cg$Probe_ID
ext <- list(GSE123678=list(beta=a$beta[, pa$gsm], idh=pa$idh, ph=pa), GSE58218=list(beta=b$beta[, pb$gsm], idh=pb$idh, ph=pb), CGGA=list(beta=CB[, pc$id], idh=pc$idh, ph=pc))
for (n in names(ext)) cat(n, dim(ext[[n]]$beta), table(ext[[n]]$idh), "range", range(ext[[n]]$beta, na.rm=TRUE), "NA", sum(is.na(ext[[n]]$beta)), "\n")
saveRDS(ext, "results/external.rds"); saveRDS(list(pb_all=pb_all, cl=cl), "results/external_pheno_all.rds")
eff <- r[FDR<0.05 & abs(delta_beta)>=0.15]
cat("coverage:", sapply(ext, function(e) sum(eff$cpg %in% rownames(e$beta))), "\n")
gm <- lapply(strsplit(readLines("data/ref/h.all.v2026.1.Hs.symbols.gmt"), "\t"), function(z) z[-(1:2)]); names(gm) <- sapply(strsplit(readLines("data/ref/h.all.v2026.1.Hs.symbols.gmt"), "\t"), `[`, 1)
H5 <- c("HALLMARK_HYPOXIA","HALLMARK_INTERFERON_GAMMA_RESPONSE","HALLMARK_INFLAMMATORY_RESPONSE","HALLMARK_COMPLEMENT","HALLMARK_IL6_JAK_STAT3_SIGNALING"); pg <- unique(unlist(gm[H5]))
el <- eff[cpg %in% rownames(ext$GSE123678$beta) & cpg %in% rownames(ext$GSE58218$beta) & cpg %in% rownames(ext$CGGA$beta)]
el[, chr := ann[cpg,"chr"]][, pos := ann[cpg,"pos"]][, genes := ann[cpg,"UCSC_RefGene_Name"]]
el[, dmr := cpg %in% mem][, inv := cpg %in% cp[FDR<0.05 & rho<=-0.30]$cpg][, miss := rowMeans(na[cpg,])]
el[, path := sapply(strsplit(genes,";"), function(g) any(g %in% pg))]
cat("eligible", nrow(el), "dmr", sum(el$dmr), "inv", sum(el$inv), "path", sum(el$path), "\n")
el <- el[order(-dmr, -inv, -path, -abs(delta_beta), miss, cpg)]
keep <- c(); for (i in seq_len(nrow(el))) { if (length(keep)>=15) break; k <- el[keep]; if (!any(k$chr==el$chr[i] & abs(k$pos-el$pos[i])<=1000)) keep <- c(keep, i) }
pan <- el[keep]; pan[, gene := sapply(strsplit(genes,";"), function(g) paste(unique(g), collapse="/"))]
options(width=200); print(pan[, .(cpg, chr, pos, gene, delta_beta=round(delta_beta,3), FDR=signif(FDR,3), dmr, inv, path, miss)])
saveRDS(list(panel=pan, eligible=el), "results/panel.rds")
