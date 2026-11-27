# CAUSE with loo 2.5.1 (private lib) — original cause functions, no patch.
Sys.setlocale("LC_CTYPE","Chinese (Simplified)_China.UTF-8")
.libPaths(c("D:/M/mdd+st/MR_analysis/final/CAUSE_conjFDR/Rlib", .libPaths()))
suppressPackageStartupMessages({library(loo); library(cause); library(data.table)})
cat("loo version used:",as.character(packageVersion("loo")),"\n")
stopifnot(as.character(packageVersion("loo"))=="2.5.1")
BASE <- "D:/M/mdd+st/MR_analysis/final/CAUSE_conjFDR"
X <- readRDS(file.path(BASE,"data/cause_merged.RDS"))
params <- readRDS(file.path(BASE,"data/cause_params.RDS"))
tools <- readLines(file.path(BASE,"data/mdd_gws_snps.txt"))
top_vars <- intersect(tools, X$snp)
cat("top variants:",length(top_vars),"| rho:",params$rho,"\n")
set.seed(20261126)

t0 <- Sys.time()
res <- cause(X=X, variants=top_vars, param_ests=params, force=TRUE)
cat("cause() elapsed:",round(as.numeric(difftime(Sys.time(),t0,units="mins")),2),"min\n")
saveRDS(res, file.path(BASE,"results/cause_fit.RDS"))
s <- summary(res)
print(s)
# grab elpd comparison table if present
if (!is.null(res$elpd)) { print(res$elpd); write.csv(res$elpd, file.path(BASE,"results/cause_elpd.csv")) }
write.csv(as.data.frame(s), file.path(BASE,"results/cause_summary.csv"))
cat("DONE\n")
