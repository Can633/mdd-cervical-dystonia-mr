# Prepare CAUSE input from LDSC-munged sumstats (Z-score format).
# MDD: PGC 2025 no23andMe (N fixed 1,330,249 in munge)
# CD : FinnGen R13 spasmodic torticollis (N=500,186)
# beta_hat = Z/sqrt(N); se = 1/sqrt(N); gwas_merge aligns alleles.
Sys.setlocale("LC_CTYPE","Chinese (Simplified)_China.UTF-8")
suppressPackageStartupMessages({library(cause); library(data.table)})
BASE <- "D:/M/mdd+st/MR_analysis/final/CAUSE_conjFDR"
GC   <- "D:/M/mdd+st/MR_analysis/final/genetic_correlation"

read_z <- function(fn, n) {
  d <- fread(fn)
  stopifnot(all(c("SNP","A1","A2","Z") %in% names(d)))
  data.table(snp=d$SNP, beta_hat=d$Z/sqrt(n), se=1/sqrt(n),
             A1=toupper(d$A1), A2=toupper(d$A2),
             pval=2*pnorm(-abs(d$Z)))
}
X1 <- read_z(file.path(GC,"mdd.sumstats.gz"), 1330249)
X2 <- read_z(file.path(GC,"cd.sumstats.gz"),  500186)
cat("MDD variants:",nrow(X1),"| CD variants:",nrow(X2),"\n")

# gwas_merge: aligns effect alleles, drops ambiguous/strand-inconsistent/dups
X <- gwas_merge(X1, X2,
                snp_name_cols=c("snp","snp"),
                beta_hat_cols=c("beta_hat","beta_hat"),
                se_cols=c("se","se"),
                A1_cols=c("A1","A1"), A2_cols=c("A2","A2"),
                pval_cols=c("pval","pval"))
cat("After gwas_merge:",nrow(X),"SNPs\n")
cat("Columns:",paste(names(X),collapse=", "),"\n")
cat("rho-correlation precursors: mean beta1^2",mean(X$beta_hat_1^2),
    "mean beta2^2",mean(X$beta_hat_2^2),"\n")
saveRDS(X, file.path(BASE,"data","cause_merged.RDS"))
cat("DONE\n")
