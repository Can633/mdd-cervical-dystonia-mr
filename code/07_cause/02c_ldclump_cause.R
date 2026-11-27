# LD clump CAUSE variants via OpenGWAS plink API (validated in this project),
# then re-fit CAUSE with >=1000 LD-independent p-prioritized variants.
Sys.setlocale("LC_CTYPE","Chinese (Simplified)_China.UTF-8")
.libPaths(c("D:/M/mdd+st/MR_analysis/final/CAUSE_conjFDR/Rlib", .libPaths()))
suppressPackageStartupMessages({library(loo); library(cause); library(data.table); library(ieugwasr)})
cat("loo:",as.character(packageVersion("loo")),"\n")
TOKEN <- "eyJhbGciOiJSUzI1NiIsImtpZCI6ImFwaS1qd3QiLCJ0eXAiOiJKV1QifQ.eyJpc3MiOiJhcGkub3Blbmd3YXMuaW8iLCJhdWQiOiJhcGkub3Blbmd3YXMuaW8iLCJzdWIiOiI5ODEzMzQ2ODZAcXEuY29tIiwiaWF0IjoxNzk1NTg3MTIyLCJleHAiOjE3OTY3OTY3MjJ9.QPaSV_vvlqxe8-5kOYXgybef-cvtnhwgVL13UBK9k4eRPIEKFn6NgDrhgsdnWJrrFFwE46YUhychthKepeDJkiTSB9y88Yzx_4ObN0dQqD7mfGu2WU35numwzT0t7Tw6F10PKf0LOd6fZhT8lFq9HMgTHTTROelJg0SRYu9Q7GjCP5lkMUncO09O7Xu38vcPlFqAZVbxpv2IZhXfRA_K-4YUjX0-ekU8a2ULQqZF9vdcVCIvXchY74p4m0BeV6b35TEvljwzJAVJAkmrAYq95W0vR2z1ppOG7DdjNpy4OdFxYl1w6Ztcvq6VHa1m40A7VrESRDcSIZyiW0mTNLzLeQ"
Sys.setenv(OPENGWAS_JWT=TOKEN)
BASE <- "D:/M/mdd+st/MR_analysis/final/CAUSE_conjFDR"
X <- readRDS(file.path(BASE,"data/cause_merged.RDS"))
params <- readRDS(file.path(BASE,"data/cause_params.RDS"))

# candidate SNPs: MDD p<0.001 (prioritize trait 1), need chr for clumping
Xd <- as.data.frame(X)
cand <- Xd[Xd$p1 < 0.001, c("snp","p1")]
names(cand)[2] <- "pval"
cat("MDD p<0.001 candidates:",nrow(cand),"\n")
# need rsid -> chr; use MDD original sumstats has no chr, get from exposure_full or mdd_logo
logo <- fread("D:/logo_run/mdd_logo.txt", select=c("SNP","CHR"))
setnames(logo,"SNP","snp")
cand <- merge(cand, logo, by="snp")
cat("with CHR:",nrow(cand),"\n")

# per-chromosome ld_clump (r2<0.2, 10000kb, p<0.001)
kept <- character(0); failed <- integer(0)
cand <- as.data.frame(cand)
for (ch in sort(unique(cand$CHR))) {
  x <- cand[cand$CHR==ch, ]
  inp <- data.frame(rsid=x$snp, pval=x$pval, id=as.character(ch))
  r <- try(ld_clump(inp, clump_kb=10000, clump_r2=0.2, clump_p=0.001, pop="EUR"), silent=TRUE)
  if (inherits(r,"try-error")) { failed<-c(failed,ch); next }
  kept <- c(kept, unique(as.character(r$rsid)))
  cat(sprintf("chr%-2d %5d -> %4d\n",ch,nrow(x),length(unique(r$rsid))))
}
cat("LD pruned total:",length(kept),"| failed chr:",paste(failed,collapse=","),"\n")
top_vars <- intersect(kept, X$snp)
cat("top_vars in X:",length(top_vars),"\n")
writeLines(top_vars, file.path(BASE,"data/cause_top_vars.txt"))

set.seed(20261126)
t0<-Sys.time()
res <- cause(X=X, variants=top_vars, param_ests=params, force=TRUE)
cat("cause() elapsed:",round(as.numeric(difftime(Sys.time(),t0,units="mins")),2),"min\n")
saveRDS(res, file.path(BASE,"results/cause_fit_ldclump.RDS"))
print(summary(res))
if(!is.null(res$elpd)){ print(res$elpd); write.csv(res$elpd, file.path(BASE,"results/cause_elpd.csv")) }
cat("DONE\n")
