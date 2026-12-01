# Run after all tests pass: verify raw-input and reference checksums, then write the inventory of the deposit package from its final bytes.
# The inventory lists every file of the deposit except itself and its verification log. Raw downloads and intermediate .rds objects are not part of the deposit.
sums <- read.table("data/metadata/SHA256SUMS.txt", col.names = c("sha256", "path"), stringsAsFactors = FALSE)
have <- file.exists(sums$path); now <- vapply(sums$path[have], function(p) unname(tools::sha256sum(p)), "")
bad <- sums$path[have][now != sums$sha256[have]]; if (length(bad)) stop("input changed: ", paste(bad, collapse = ", "))
cat("checksums verified for", sum(have), "of", nrow(sums), "listed inputs (the rest are raw downloads not present in this directory)\n")
f <- list.files(".", recursive = TRUE, all.files = FALSE)
f <- f[!grepl("^data/(tcga|geo|cgga)/|^data/ref/maintenance/|^renv/|^scripts_r1_backup/", f)]
f <- f[!(grepl("^results/.*\\.rds$", f))]
f <- setdiff(f, c("results/qc/artifact_inventory.tsv", "logs/inventory_verification.log", "logs/finalize.log"))
inv <- data.frame(path = f, bytes = file.size(f), sha256 = unname(tools::sha256sum(f)))
write.table(inv, "results/qc/artifact_inventory.tsv", sep = "\t", quote = FALSE, row.names = FALSE); cat("inventory written:", nrow(inv), "files\n")
