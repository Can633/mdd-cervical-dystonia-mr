# Build MVMR matrix for one model: MDD + one insomnia + one neuroticism + one pain
# Usage: Rscript trio03b_build_model.R <model_name> <insomnia_label> <neuroticism_label> <pain_label>
args <- commandArgs(trailingOnly=TRUE)
model <- args[1]; ins <- args[2]; neu <- args[3]; pain <- args[4]
Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.UTF-8")
suppressPackageStartupMessages({library(TwoSampleMR); library(data.table)})
set.seed(20261125)
OUT <- "E:/MVMR"; IN <- file.path(OUT,"trio_input"); MDIR <- file.path(OUT,"trio_models"); dir.create(MDIR, recursive=TRUE, showWarnings=FALSE)

mdd <- fread("D:/M/mdd+st/MR_analysis/tmp/exposure_full.tsv")
mdd_dat <- data.table(SNP=mdd$rsid, b=mdd$beta, se=mdd$standard_error,
                      eaf=mdd$effect_allele_frequency, ea=mdd$effect_allele,
                      nea=mdd$other_allele, p=mdd$p_value)
mdd_dat <- mdd_dat[!is.na(SNP) & nzchar(SNP) & !is.na(b) & !is.na(se)]

oc <- fread(file.path(IN,"outcome_extracted.tsv")); setnames(oc,"#chrom","chrom")
out_dat <- data.table(SNP=oc$rsids, b=oc$beta, se=oc$sebeta, eaf=oc$af_alt,
                      ea=oc$alt, nea=oc$ref, p=oc$pval)
out_dat <- out_dat[!is.na(SNP) & nzchar(SNP) & !is.na(b) & !is.na(se)]
out_dat <- unique(out_dat, by="SNP")

mk_exp <- function(d,id) data.table(SNP=d$SNP, id.exposure=id, exposure=id,
  beta.exposure=d$b, se.exposure=d$se, eaf.exposure=d$eaf,
  effect_allele.exposure=d$ea, other_allele.exposure=d$nea, pval.exposure=d$p)
exp_list <- list(mk_exp(mdd_dat,"MDD"))
for (nm in c(ins,neu,pain)) {
  d <- fread(file.path(IN, paste0("api_effects_",nm,".tsv")))
  d <- d[!is.na(SNP) & nzchar(SNP) & !is.na(beta) & !is.na(se)]
  exp_list[[length(exp_list)+1]] <- mk_exp(d,nm)
}
exposure_dat <- rbindlist(exp_list)
outcome_dat <- data.table(SNP=out_dat$SNP, id.outcome="Torticollis",
  outcome="Spasmodic torticollis (FinnGen R13)",
  beta.outcome=out_dat$b, se.outcome=out_dat$se, eaf.outcome=out_dat$eaf,
  effect_allele.outcome=out_dat$ea, other_allele.outcome=out_dat$nea, pval.outcome=out_dat$p)

mv <- mv_harmonise_data(exposure_dat, outcome_dat, harmonise_strictness=2)
cat(model, "| SNPs:", length(mv$outcome_beta), "| Exposures:", paste(colnames(mv$exposure_beta),collapse=", "), "\n")
saveRDS(mv, file.path(MDIR, paste0("mv_",model,".rds")))
mat <- data.table(SNP=rownames(mv$exposure_beta))
for (j in colnames(mv$exposure_beta)) mat[, (j):=mv$exposure_beta[,j]]
mat[, outcome_beta:=mv$outcome_beta]; mat[, outcome_se:=mv$outcome_se]
fwrite(mat, file.path(MDIR, paste0("matrix_",model,".tsv")), sep="\t")
