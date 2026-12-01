# Complete public-data workflow. Run from the project root after scripts/download_public_data.py.
# Stages: A cohorts, probe reference, QC and DMP; B regions and enrichment; C expression, pathways and 20-CpG feature;
#         D panel, plate sensitivity, validation, audit and survival; E release files, figures and tables.
options(ExperimentHub.localHub = identical(Sys.getenv("IDH_LOCAL_HUB"), "1"))   # set IDH_LOCAL_HUB=1 once DMRcatedata objects are cached
stages <- list(A = c("02_load_tcga.R", "03_external.R", "00_reference.R", "05_dmp.R"),
               B = c("06_dmr.R", "17_gokegg.R", "14_enrich.R"),
               C = c("07_rna.R", "08_pathway.R", "09_feature.R", "09b_feature_cv.R"),
               D = c("10_panel.R", "18_plate.R", "11_validation.R", "12_cgga_audit.R", "13_survival.R", "15_sensitivity.R", "16_subset_auc.R"),
               E = c("23_release_outputs.R", "19_fig_qc.R", "20_fig_main.R", "21_fig_supp.R", "24_fig_supp2.R", "22_tables.R"))
for (d in c("logs", "results/qc", "figures/source_data", "data/processed")) dir.create(d, recursive = TRUE, showWarnings = FALSE)
env <- c(capture.output(print(sessionInfo())), "", paste("platform:", R.version$platform), paste("os:", paste(Sys.info()[c("sysname", "release", "machine")], collapse = " ")),
         paste("cores:", parallel::detectCores()), paste("python:", tryCatch(system2("python3", "--version", stdout = TRUE), error = function(e) "not found")),
         paste("gzip:", tryCatch(system2("gzip", "--version", stdout = TRUE, stderr = TRUE)[1], error = function(e) "not found")), paste("cairo:", capabilities("cairo")), paste("started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")))
writeLines(env, "results/qc/run_environment.txt")
tm <- list()
for (s in names(stages)) for (f in stages[[s]]) {
  message("[stage ", s, "] ", f); lg <- file.path("logs", sprintf("stage_%s_%s", s, sub(".R$", ".log", f))); t0 <- Sys.time()
  st <- system2("Rscript", file.path("scripts", f), stdout = lg, stderr = lg)
  tm[[length(tm) + 1]] <- data.frame(stage = s, script = f, exit_status = st, minutes = round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2), log = lg)
  write.table(do.call(rbind, tm), "logs/stage_times.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
  if (st != 0) stop("failed: ", f, " (see ", lg, ")") }
st <- system2("Rscript", c("-e", shQuote('testthat::test_dir("tests/testthat", reporter = "location", stop_on_failure = TRUE)')), stdout = "logs/testthat.log", stderr = "logs/testthat.log")
if (st != 0) stop("tests failed (see logs/testthat.log)")
st <- system2("Rscript", "scripts/finalize_full_analysis_qa.R", stdout = "logs/finalize.log", stderr = "logs/finalize.log"); if (st != 0) stop("finalize failed")
message("workflow complete")
