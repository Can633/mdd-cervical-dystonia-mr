# Compute liability-scale variance in MDD explained by instruments (Steiger approach)
# Using get_r_from_lor with population prevalence = 0.15
suppressPackageStartupMessages({library(TwoSampleMR); library(data.table)})
Sys.setlocale("LC_CTYPE","Chinese (Simplified)_China.UTF-8")

calc <- function(beta, eaf, ncase, ncontrol, prevalence, label) {
  r <- get_r_from_lor(beta, eaf, ncase, ncontrol, prevalence = prevalence)
  cat(sprintf("%-55s n=%3d  sum(r^2)=%.6f  (%.3f%%)  mean r^2=%.6f  max r^2=%.5f\n",
      label, length(r), sum(r^2), 100*sum(r^2), mean(r^2), max(r^2)))
  invisible(list(r2=sum(r^2), r=r))
}

PREV <- 0.15

# ---- 1. Manuscript primary: MR_MDD_ST/ld_harmonised.tsv, 194 SNPs (mr_keep TRUE) ----
t <- fread("D:/Documents/WorkBuddy/MDD+CD/MR_MDD_ST/ld_harmonised.tsv")
t <- t[mr_keep == TRUE & !is.na(beta_exposure) & !is.na(eaf_exposure)]
nc <- t$ncases; nco <- t$ncontrols
cat("Manuscript primary: n=",nrow(t)," ncase range=",min(nc),"-",max(nc),
    " ncontrol range=",min(nco),"-",max(nco),"\n")
r1 <- calc(t$beta_exposure, t$eaf_exposure, nc, nco, PREV,
           "PRIMARY 194 SNP, prevalence=0.15")

# also show what prevalence=0.10 (used in final_analysis.R) would give
r1b <- calc(t$beta_exposure, t$eaf_exposure, nc, nco, 0.10,
            "PRIMARY 194 SNP, prevalence=0.10 (for comparison)")

# ---- 2. final/primary_harmonised.rds, 195 SNPs ----
d <- readRDS("D:/M/mdd+st/MR_analysis/final/primary_harmonised.rds")
d <- as.data.table(d)
d <- d[!is.na(beta.exposure) & !is.na(eaf.exposure)]
nc2 <- d$ncases.exposure; nco2 <- d$ncontrols.exposure
cat("\nfinal/primary_harmonised.rds: n=",nrow(d),"\n")
r2 <- calc(d$beta.exposure, d$eaf.exposure, nc2, nco2, PREV,
           "final 195 SNP, prevalence=0.15")

# ---- 3. Compare with directionality_test r2_exp (should match sum(r^2)) ----
dd <- d
dd$r.exposure <- get_r_from_lor(dd$beta.exposure, dd$eaf.exposure, nc2, nco2, prevalence=PREV)
dd$r.outcome  <- get_r_from_lor(dd$beta.outcome, dd$eaf.outcome,
                               d$ncase.outcome, d$ncontrol.outcome, prevalence=1e-4)
st <- directionality_test(dd)
cat("\nDirectionality_test snp_r2.exposure (195, prev=0.15):", st$snp_r2.exposure,
    " correct_direction:", st$correct_causal_direction,"\n")

# ---- 4. ieu-b-102 (47 SNP) for completeness ----
e <- readRDS("E:/MR_ieu-b-102/primary_harmonised.rds")
e <- as.data.table(e)
nc3 <- e$ncases.exposure; nco3 <- e$ncontrols.exposure
cat("\nieu-b-102: n=",nrow(e),"\n")
r3 <- calc(e$beta.exposure, e$eaf.exposure, nc3, nco3, PREV,
           "ieu-b-102 47 SNP, prevalence=0.15")

fwrite(data.table(
  dataset=c("MR_MDD_ST primary 194 (prev=0.15)","MR_MDD_ST primary 194 (prev=0.10)",
            "final 195 (prev=0.15)","ieu-b-102 47 (prev=0.15)"),
  n=c(nrow(t),nrow(t),nrow(d),nrow(e)),
  R2=c(r1$r2,r1b$r2,r2$r2,r3$r2),
  R2_percent=c(100*r1$r2,100*r1b$r2,100*r2$r2,100*r3$r2)),
  "E:/MR_ieu-b-102/steiger_liability_R2.csv")
cat("\nDONE\n")
