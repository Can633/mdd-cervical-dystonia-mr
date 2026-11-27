# Methodological audit of Steiger R2 computation for 195 instruments
Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.UTF-8")
suppressPackageStartupMessages({library(TwoSampleMR); library(data.table)})
OUT <- "D:/M/mdd+st/MR_analysis/final"
d <- readRDS(file.path(OUT,"primary_harmonised.rds"))
cat("SNPs:", nrow(d), "\n")
cat("Distinct ncase.exposure:", length(unique(d$ncases.exposure)),
    "| range", min(d$ncases.exposure), "-", max(d$ncases.exposure), "\n")
cat("Distinct nctrl.exposure:", length(unique(d$ncontrols.exposure)), "\n\n")

# ---------- A. exposure R2: fixed N vs per-SNP N ----------
r_exp_fixed <- get_r_from_lor(d$beta.exposure, d$eaf.exposure,
                              d$ncases.exposure[1], d$ncontrols.exposure[1], prevalence=0.10)
r_exp_persnp <- get_r_from_lor(d$beta.exposure, d$eaf.exposure,
                               d$ncases.exposure, d$ncontrols.exposure, prevalence=0.10)
cat("=== A. EXPOSURE R2 (MDD) ===\n")
cat(sprintf("  fixed N (first value) : sum(r2) = %.8f\n", sum(r_exp_fixed^2)))
cat(sprintf("  per-SNP N (actual)    : sum(r2) = %.8f\n", sum(r_exp_persnp^2)))
cat(sprintf("  relative diff         : %.4f%%\n\n", 100*(sum(r_exp_persnp^2)-sum(r_exp_fixed^2))/sum(r_exp_fixed^2)))

# ---------- B. outcome R2: prevalence sensitivity ----------
cat("=== B. OUTCOME R2 (torticollis) by prevalence ===\n")
for (po in c(0.0001, 0.0003, 0.001, 0.01, 0.10)) {
  ro <- get_r_from_lor(d$beta.outcome, d$eaf.outcome,
                       d$ncase.outcome[1], d$ncontrol.outcome[1], prevalence=po)
  cat(sprintf("  prev=%.4f : sum(r2) = %.8f\n", po, sum(ro^2)))
}
cat("\n")

# ---------- C. why outcome R2 is inflated: distribution of |lor| and se ----------
cat("=== C. OUTCOME beta/se diagnostics ===\n")
cat(sprintf("  |beta.outcome| median=%.4f  90th=%.4f  max=%.4f\n",
    median(abs(d$beta.outcome)), quantile(abs(d$beta.outcome),0.9), max(abs(d$beta.outcome))))
cat(sprintf("  se.outcome median=%.4f  max=%.4f\n", median(d$se.outcome), max(d$se.outcome)))
cat(sprintf("  N SNPs |beta|>0.5 : %d ; |beta|>1.0 : %d\n",
    sum(abs(d$beta.outcome)>0.5), sum(abs(d$beta.outcome)>1.0)))
# top contributors to outcome sum(r2)
ro <- get_r_from_lor(d$beta.outcome, d$eaf.outcome,
                     d$ncase.outcome[1], d$ncontrol.outcome[1], prevalence=0.0001)
contrib <- data.table(SNP=d$SNP, beta=d$beta.outcome, se=d$se.outcome,
                      pval=d$pval.outcome, r2=ro^2)
contrib <- contrib[order(-r2)]
cat("  Top 8 contributors to outcome sum(r2):\n")
print(head(contrib,8))
cat(sprintf("  Top8 share of outcome r2 total: %.1f%%\n",
    100*sum(head(contrib,8)$r2)/sum(contrib$r2)))
cat("\n")

# ---------- D. exposure: top contributors & winner's curse ----------
cat("=== D. EXPOSURE top contributors ===\n")
ce <- data.table(SNP=d$SNP, beta=d$beta.exposure, se=d$se.exposure, r2=r_exp_persnp^2)
ce <- ce[order(-r2)]
print(head(ce,5))
cat(sprintf("  Top8 share of exposure r2 total: %.1f%%\n",
    100*sum(head(ce,8)$r2)/sum(ce$r2)))
cat("\n")

# ---------- E. alternative: p-value based (noise-robust) ----------
cat("=== E. P-VALUE BASED ===\n")
re_p <- get_r_from_pn(d$pval.exposure, d$samplesize.exposure)
ro_p <- get_r_from_pn(d$pval.outcome, d$samplesize.outcome)
r2e_p <- sum(2*re_p^2*d$eaf.exposure*(1-d$eaf.exposure))
r2o_p <- sum(2*ro_p^2*d$eaf.outcome*(1-d$eaf.outcome))
cat(sprintf("  exposure r2 = %.8f | outcome r2 = %.8f | ratio = %.2f\n", r2e_p, r2o_p, r2e_p/r2o_p))
cat("\n")

# ---------- F. aggregate R2: sum(r2) vs 1-prod(1-r2) ----------
cat("=== F. AGGREGATION: sum(r2) vs 1-prod(1-r2) ===\n")
cat(sprintf("  exposure sum(r2) = %.8f | 1-prod(1-r2) = %.8f\n",
    sum(r_exp_persnp^2), 1-prod(1-r_exp_persnp^2)))
cat(sprintf("  outcome  sum(r2) = %.8f | 1-prod(1-r2) = %.8f\n",
    sum(ro^2), 1-prod(1-ro^2)))
cat("\n=== DONE ===\n")
