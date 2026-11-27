# CAUSE: causal vs sharing model comparison (MDD -> spasmodic torticollis)
Sys.setlocale("LC_CTYPE","Chinese (Simplified)_China.UTF-8")
suppressPackageStartupMessages({library(cause); library(data.table)})
BASE <- "D:/M/mdd+st/MR_analysis/final/CAUSE_conjFDR"
source(file.path(BASE,"code/patch_loo_compat.R"))
X <- readRDS(file.path(BASE,"data/cause_merged.RDS"))
set.seed(20261126)

# LD-independent, p-prioritized variants: MDD GWS tools present in X
tools <- readLines(file.path(BASE,"data/mdd_gws_snps.txt"))
top_vars <- intersect(tools, X$snp)
cat("CAUSE top variants (LD-independent MDD GWS in X):",length(top_vars),"\n")

# Step 1: nuisance params (rho, mixture) on random genome-wide subset
t0 <- Sys.time()
grid_snps <- sample(X$snp, size=min(200000,nrow(X)), replace=FALSE)
params <- est_cause_params(X, grid_snps)
cat("est_cause_params elapsed:",round(as.numeric(difftime(Sys.time(),t0,units="mins")),2),"min\n")
cat("rho:",params$rho,"\n")
saveRDS(params, file.path(BASE,"data/cause_params.RDS"))

# Step 2: fit CAUSE
t0 <- Sys.time()
res <- try(cause(X=X, variants=top_vars, param_ests=params, force=TRUE), silent=TRUE)
if (inherits(res,"try-error")) {
  cat("CAUSE FIT ERROR:",conditionMessage(attr(res,"condition")),"\n")
} else {
  cat("cause() elapsed:",round(as.numeric(difftime(Sys.time(),t0,units="mins")),2),"min\n")
  saveRDS(res, file.path(BASE,"results/cause_fit.RDS"))
  # extract elpd comparison
  s <- summary(res)
  cat("\n=== CAUSE SUMMARY ===\n"); print(s)
  write.csv(as.data.frame(s), file.path(BASE,"results/cause_summary.csv"))
}
cat("DONE\n")
