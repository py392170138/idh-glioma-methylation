suppressMessages(library(data.table)); setDTthreads(8)
s <- fread("data/ref/lgggbm_data_clinical_sample.txt", skip=4, na.strings=c("","NA","[Not Available]"))
p <- fread("data/ref/lgggbm_data_clinical_patient.txt", skip=4, na.strings=c("","NA","[Not Available]"))
cl <- merge(s, p, by="PATIENT_ID", all.x=TRUE)
rd <- function(f){ d <- fread(cmd=paste("gzip -dc", f)); m <- as.matrix(d[,-1]); rownames(m) <- d[[1]]; m }
L <- rd("data/tcga/TCGA.LGG.sampleMap_HumanMethylation450.gz"); G <- rd("data/tcga/TCGA.GBM.sampleMap_HumanMethylation450.gz")
stopifnot(identical(rownames(L), rownames(G)))
B <- cbind(L,G); proj <- rep(c("LGG","GBM"), c(ncol(L),ncol(G))); rm(L,G)
keep <- substr(colnames(B),14,15)=="01"; B <- B[,keep]; proj <- proj[keep]
stopifnot(!anyDuplicated(substr(colnames(B),1,12)))
meta <- data.table(sample=colnames(B), PATIENT_ID=substr(colnames(B),1,12), proj=proj)
meta <- merge(meta, cl, by="PATIENT_ID", all.x=TRUE, sort=FALSE)
meta[, idh := fifelse(IDH_STATUS=="Mutant","IDH-mutant", fifelse(IDH_STATUS=="WT","IDH-wildtype",NA_character_))]
meta[, grade := fifelse(GRADE=="G3",3L, fifelse(GRADE=="G4",4L, fifelse(GRADE=="G2",2L,NA_integer_)))]
meta[, elig := !is.na(idh) & grade %in% 3:4 & IDH_CODEL_SUBTYPE %in% c("IDHmut-non-codel","IDHwt")]
saveRDS(meta, "results/tcga_meta_all516plus.rds")
m <- meta[elig==TRUE]; print(m[, .N, by=.(grade, idh)][order(grade,idh)])
B <- B[, m$sample]
saveRDS(list(beta=B, meta=m), "results/tcga_beta_raw295.rds")
cat("dim", dim(B), "\n")
