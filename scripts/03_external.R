suppressMessages(library(data.table)); setDTthreads(8)
rdgeo <- function(f){
  L <- readLines(gzfile(f)); b <- grep("^!series_matrix_table_begin", L); e <- grep("^!series_matrix_table_end", L)
  md <- L[grepl("^!Sample_", L[1:b])]
  kv <- lapply(md, function(x){ z <- strsplit(x, "\t")[[1]]; list(k=z[1], v=gsub('^"|"$', "", z[-1])) })
  gsm <- kv[[which(sapply(kv, `[[`, "k")=="!Sample_geo_accession")]]$v
  title <- kv[[which(sapply(kv, `[[`, "k")=="!Sample_title")]]$v
  ch <- kv[sapply(kv, `[[`, "k")=="!Sample_characteristics_ch1"]
  long <- rbindlist(lapply(ch, function(c) data.table(gsm=gsm, raw=c$v)))[raw!=""]
  long[, key := sub(":[^:]*$", "", raw)][, val := trimws(sub("^.*:", "", raw))]
  ph <- dcast(long, gsm ~ key, value.var="val", fun.aggregate=function(x) x[1])
  ph <- merge(data.table(gsm=gsm, title=title), ph, by="gsm", sort=FALSE)
  d <- fread(text=L[(b+1):(e-1)]); m <- as.matrix(d[,-1]); rownames(m) <- d[[1]]
  list(pheno=ph, beta=m)
}
for (g in c("GSE123678","GSE58218")) { x <- rdgeo(sprintf("data/geo/%s_series_matrix.txt.gz", g)); saveRDS(x, sprintf("results/%s_raw.rds", g))
  cat("==", g, dim(x$beta), "\n"); print(names(x$pheno)); for (n in setdiff(names(x$pheno), c("gsm","title"))) print(table(x$pheno[[n]], useNA="a")) }
cl <- fread("data/cgga/CGGA.Methyl_array_159_clinical.20200506.txt"); print(names(cl))
print(table(cl$Grade, cl$IDH_mutation_status, useNA="a")); print(table(cl$Histology, cl$Grade, useNA="a")); print(table(cl$PRS_type, useNA="a")); print(table(cl$`1p19q_codeletion_status`, cl$Grade, useNA="a"))
