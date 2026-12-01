suppressMessages({library(data.table); library(limma)})
q <- readRDS("results/tcga_qc.rds"); B <- q$beta; meta <- q$meta; x <- readRDS("results/tcga_rna_paired.rds"); E <- x$expr; pm <- x$pm
sc <- readRDS("results/scores.rds"); S <- sc$S; fam <- sc$fam; pr <- readRDS("results/promoter_pairs.rds")
r <- readRDS("results/dmp_g3_full.rds")$res; cp <- readRDS("results/couple_g3.rds")
pick20 <- function(r, cp, mode){ st <- if (mode=="inv") cp[FDR<0.05 & rho<=-0.30] else cp[FDR<0.05 & abs(rho)>=0.30]
  e <- r[FDR<0.05 & abs(delta_beta)>=0.15 & cpg %in% st$cpg]; e <- e[order(FDR, -abs(delta_beta), cpg)]; e[1:20] }
bw <- function(rho, n){ se <- sqrt((1+rho^2/2)/(n-3)); tanh(atanh(rho)+c(-1,1)*qnorm(.975)*se) }
for (mode in c("any","inv")) { f <- pick20(r, cp, mode); sco <- colMeans(sign(f$delta_beta)*B[f$cpg, pm$sample]); z <- as.numeric(scale(sco)); names(z) <- pm$PATIENT_ID
  cat(mode, ":", paste(f$cpg, collapse=","), "| hyper", sum(f$delta_beta>0), "\n")
  cat(" rho:", sapply(c("HALLMARK_COMPLEMENT","HALLMARK_INTERFERON_GAMMA_RESPONSE","HALLMARK_HYPOXIA","Fibroblasts","T cells"), function(k) round(cor(z, S[k,pm$PATIENT_ID], method="spearman"),3)), "\n") }
f <- pick20(r, cp, "any"); saveRDS(f, "results/feature20.rds")
sco <- colMeans(sign(f$delta_beta)*B[f$cpg, pm$sample]); z <- as.numeric(scale(sco)); n <- nrow(pm)
rr <- function(a,b) residuals(lm(rank(a) ~ b))
out <- rbindlist(lapply(seq_len(nrow(S)), function(i){ y <- S[i,pm$PATIENT_ID]; rho <- cor(z,y,method="spearman"); ci <- bw(rho,n); p <- cor.test(z,y,method="spearman",exact=FALSE)$p.value
  # IDH-adjusted partial Spearman
  pr_ <- cor(rr(z, pm$idh), rr(y, pm$idh)); tp <- pr_*sqrt((n-3)/(1-pr_^2)); pp <- 2*pt(-abs(tp), n-3); cip <- tanh(atanh(pr_)+c(-1,1)*qnorm(.975)*sqrt((1+pr_^2/2)/(n-4)))
  m <- pm$idh=="IDH-mutant"; rm_ <- cor(z[m],y[m],method="spearman"); rw <- cor(z[!m],y[!m],method="spearman")
  data.table(score=rownames(S)[i], fam=fam[i], rho=rho, lo=ci[1], hi=ci[2], P=p, rho_idhadj=pr_, lo_adj=cip[1], hi_adj=cip[2], P_adj=pp,
    rho_mut=rm_, lo_mut=bw(rm_,sum(m))[1], hi_mut=bw(rm_,sum(m))[2], P_mut=cor.test(z[m],y[m],method="spearman",exact=FALSE)$p.value,
    rho_wt=rw, lo_wt=bw(rw,sum(!m))[1], hi_wt=bw(rw,sum(!m))[2], P_wt=cor.test(z[!m],y[!m],method="spearman",exact=FALSE)$p.value) }))
out[, FDR := p.adjust(P,"BH"), by=fam][, FDR_adj := p.adjust(P_adj,"BH"), by=fam][, FDR_mut := p.adjust(P_mut,"BH"), by=fam][, FDR_wt := p.adjust(P_wt,"BH"), by=fam]
fwrite(out, "results/feature20_assoc.tsv", sep="\t"); options(width=220)
print(out[, lapply(.SD, function(v) if(is.numeric(v)) signif(v,3) else sub("HALLMARK_","",v)), .SDcols=c("score","rho","lo","hi","FDR","rho_idhadj","lo_adj","hi_adj","FDR_adj","rho_mut","FDR_mut","rho_wt","FDR_wt")])
cat("n mut", sum(pm$idh=="IDH-mutant"), "wt", sum(pm$idh=="IDH-wildtype"), "\n")
