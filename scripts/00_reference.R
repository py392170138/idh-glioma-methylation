# Build the probe-filter reference deterministically from DMRcatedata (ExperimentHub EH3129 crosshyb, EH3130 snpsall).
suppressMessages({library(ExperimentHub)})
dir.create("results/qc", recursive=TRUE, showWarnings=FALSE)
eh <- ExperimentHub(); crosshyb <- eh[["EH3129"]]; snpsall <- eh[["EH3130"]]
stopifnot(length(crosshyb) > 30000, all(c("probe","distances","mafs") %in% names(snpsall)))
saveRDS(list(crosshyb=crosshyb, snpsall=snpsall), "results/dmrcate_ref.rds")
badsnp <- sort(unique(as.character(snpsall$probe[snpsall$distances <= 2 & snpsall$mafs > 0.05])))
writeLines(sort(as.character(crosshyb)), "results/qc/crossreactive_probes.txt"); writeLines(badsnp, "results/qc/common_snp_probes.txt")
cat("crosshyb", length(crosshyb), "snp probes (<=2bp, MAF>0.05)", length(badsnp), "\n")
