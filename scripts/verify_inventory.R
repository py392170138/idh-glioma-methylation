# Verify that every file declared in results/qc/artifact_inventory.tsv is present with the declared size and SHA-256, and that no undeclared file exists.
inv <- read.delim("results/qc/artifact_inventory.tsv", stringsAsFactors = FALSE)
miss <- inv$path[!file.exists(inv$path)]; ok <- inv[file.exists(inv$path), ]
bad <- ok$path[unname(tools::sha256sum(ok$path)) != ok$sha256 | file.size(ok$path) != ok$bytes]
all_f <- setdiff(list.files(".", recursive = TRUE), c("results/qc/artifact_inventory.tsv", "logs/inventory_verification.log", "logs/finalize.log")); extra <- setdiff(all_f, inv$path)
cat("declared:", nrow(inv), "| missing:", length(miss), "| checksum or size mismatch:", length(bad), "| undeclared:", length(extra), "\n")
if (length(miss)) print(miss); if (length(bad)) print(bad); if (length(extra)) print(extra)
if (length(miss) || length(bad) || length(extra)) quit(status = 1) else cat("inventory verification: PASS\n")
