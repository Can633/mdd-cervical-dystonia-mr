# Recompute Steiger R2 for 195 instruments w.r.t. MDD exposure
# Uses the validated TwoSampleMR pipeline: get_r_from_lor -> directionality_test
Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.UTF-8")
suppressPackageStartupMessages({library(TwoSampleMR); library(data.table)})
OUT <- "D:/M/mdd+st/MR_analysis/final"
d <- readRDS(file.path(OUT, "primary_harmonised.rds"))
cat("SNPs:", nrow(d), "\n")
ncase_e <- unique(d$ncases.exposure)[1]; nctrl_e <- unique(d$ncontrols.exposure)[1]
cat("Exposure ncase/nctrl:", ncase_e, "/", nctrl_e, "\n")
cat("Outcome ncase/nctrl:", unique(d$ncase.outcome)[1], "/", unique(d$ncontrol.outcome)[1], "\n")

res <- list()
for (prev in c(0.10, 0.121, 0.05)) {
  dd <- d
  dd$r.exposure <- get_r_from_lor(dd$beta.exposure, dd$eaf.exposure, ncase_e, nctrl_e, prevalence = prev)
  dd$r.outcome  <- get_r_from_lor(dd$beta.outcome, dd$eaf.outcome,
                                 unique(d$ncase.outcome)[1], unique(d$ncontrol.outcome)[1], prevalence = 0.0001)
  st <- directionality_test(dd)
  cat(sprintf("\n[prevalence=%.3f] r2_exposure(MDD) = %.6f | r2_outcome = %.6f | correct=%s | p=%.3g\n",
              prev, st$snp_r2.exposure, st$snp_r2.outcome, st$correct_causal_direction, st$steiger_pval))
  res[[paste0("lor_prev",prev)]] <- data.table(method=paste0("get_r_from_lor, prev=",prev),
    r2_exposure=st$snp_r2.exposure, r2_outcome=st$snp_r2.outcome,
    correct=st$correct_causal_direction, p=st$steiger_pval)
}

# p-value based (noise-robust)
r_e <- get_r_from_pn(d$pval.exposure, d$samplesize.exposure)
r_o <- get_r_from_pn(d$pval.outcome, d$samplesize.outcome)
r2e <- sum(2*r_e^2 * d$eaf.exposure * (1-d$eaf.exposure))
r2o <- sum(2*r_o^2 * d$eaf.outcome * (1-d$eaf.outcome))
cat(sprintf("\n[p-value based] r2_exposure(MDD) = %.6f | r2_outcome = %.6f | ratio=%.2f | exp>out=%s\n",
            r2e, r2o, r2e/r2o, r2e>r2o))
res[["pvalue"]] <- data.table(method="get_r_from_pn (p-value based)",
  r2_exposure=r2e, r2_outcome=r2o, correct=r2e>r2o, p=NA_real_)

# per-SNP R2 sum (beta^2/(beta^2+N*se^2))
r2_per <- sum(d$beta.exposure^2/(d$beta.exposure^2 + d$samplesize.exposure*d$se.exposure^2))
cat(sprintf("\n[per-SNP R2 sum] sum(R2) = %.6f | mean per-SNP R2 = %.6g\n", r2_per, r2_per/nrow(d)))
res[["persnp"]] <- data.table(method="sum(beta^2/(beta^2+N*se^2))",
  r2_exposure=r2_per, r2_outcome=NA_real_, correct=NA, p=NA_real_)

tab <- rbindlist(res)
fwrite(tab, file.path(OUT,"steiger_recompute_195.csv"))
print(tab)
cat("\n=== ANSWER: Steiger R2 of 195 instruments on MDD (primary, prevalence=0.10) = ",
    sprintf("%.6f", res[["lor_prev0.1"]]$r2_exposure), " ===\n", sep="")
