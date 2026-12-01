# Install the package versions recorded in config/r_analysis_packages.tsv (use renv::restore() with renv.lock when available).
options(repos = c(CRAN = "https://cloud.r-project.org")); if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
p <- read.delim("config/r_analysis_packages.tsv"); need <- setdiff(p$Package, c(rownames(installed.packages()), "MCPcounter"))
if (length(need)) BiocManager::install(need, ask = FALSE, update = FALSE)
if (!requireNamespace("MCPcounter", quietly = TRUE)) { if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes"); remotes::install_github("ebecht/MCPcounter", ref = "b6eac73e91c246fcff0bb1a5c68a816cd588fc48", subdir = "Source", upgrade = "never") }
ip <- installed.packages()[, c("Package", "Version")]; dir.create("results/qc", recursive = TRUE, showWarnings = FALSE)
write.table(ip[order(ip[, 1]), ], "results/qc/r_analysis_environment.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
m <- merge(p, as.data.frame(ip), by = "Package", suffixes = c(".locked", ".installed")); d <- m[m$Version.locked != m$Version.installed, ]
if (nrow(d)) { print(d); warning("Installed versions differ from the locked versions listed above.") }
