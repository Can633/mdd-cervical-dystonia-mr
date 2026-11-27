# Build MVMR input for trio analysis: MDD + insomnia + neuroticism + pain (multiple proxies)
# Uses API-fetched effects (per-SNP) + local FinnGen outcome. Alleles already aligned by API (align_alleles=1).
Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.UTF-8")
suppressPackageStartupMessages({library(TwoSampleMR); library(data.table)})
set.seed(20261125)
OUT <- "E:/MVMR"
IN  <- file.path(OUT, "trio_input")

EXPOSURES <- c("MDD","insomnia","insomnia_alt","neuroticism","neuroticism_alt",
               "pain_headache","pain_back","pain_neck_shoulder")
GWASID <- c(MDD="MDD", insomnia="ukb-b-3957", insomnia_alt="ukb-a-13",
            neuroticism="ebi-a-GCST90029028", neuroticism_alt="ebi-a-GCST005232",
            pain_headache="ukb-b-12181", pain_back="ukb-b-9838", pain_neck_shoulder="ukb-b-18596")

# MDD own instruments
mdd <- fread("D:/M/mdd+st/MR_analysis/tmp/exposure_full.tsv")
mdd_dat <- data.table(SNP=mdd$rsid, b=mdd$beta, se=mdd$standard_error,
                      eaf=mdd$effect_allele_frequency, ea=mdd$effect_allele,
                      nea=mdd$other_allele, p=mdd$p_value)
mdd_dat <- mdd_dat[!is.na(SNP) & nzchar(SNP) & !is.na(b) & !is.na(se)]

# outcome
oc <- fread(file.path(IN,"outcome_extracted.tsv"))
setnames(oc, "#chrom", "chrom")
out_dat <- data.table(SNP=oc$rsids, b=oc$beta, se=oc$sebeta, eaf=oc$af_alt,
                      ea=oc$alt, nea=oc$ref, p=oc$pval)
out_dat <- out_dat[!is.na(SNP) & nzchar(SNP) & !is.na(b) & !is.na(se)]
out_dat <- unique(out_dat, by="SNP")
cat("Outcome SNPs:", nrow(out_dat), "\n")

mk_exp <- function(d, id) data.table(SNP=d$SNP, id.exposure=id, exposure=id,
  beta.exposure=d$b, se.exposure=d$se, eaf.exposure=d$eaf,
  effect_allele.exposure=d$ea, other_allele.exposure=d$nea, pval.exposure=d$p)

exp_list <- list(mk_exp(mdd_dat, "MDD"))
for (nm in setdiff(EXPOSURES,"MDD")) {
  fn <- file.path(IN, paste0("api_effects_", nm, ".tsv"))
  if (!file.exists(fn)) { cat("MISSING", fn, "\n"); next }
  d <- fread(fn)
  d <- d[!is.na(SNP) & nzchar(SNP) & !is.na(beta) & !is.na(se)]
  exp_list[[length(exp_list)+1]] <- mk_exp(d, nm)
  cat(nm, ":", nrow(d), "SNPs\n")
}
exposure_dat <- rbindlist(exp_list)
outcome_dat <- data.table(SNP=out_dat$SNP, id.outcome="Torticollis",
  outcome="Spasmodic torticollis (FinnGen R13)",
  beta.outcome=out_dat$b, se.outcome=out_dat$se, eaf.outcome=out_dat$eaf,
  effect_allele.outcome=out_dat$ea, other_allele.outcome=out_dat$nea, pval.outcome=out_dat$p)
cat("Exposure rows:", nrow(exposure_dat), "| Outcome rows:", nrow(outcome_dat), "\n")

mv <- mv_harmonise_data(exposure_dat, outcome_dat, harmonise_strictness=2)
cat("SNPs in MVMR matrix:", length(mv$outcome_beta), "\n")
cat("Exposures:", paste(colnames(mv$exposure_beta), collapse=", "), "\n")
saveRDS(mv, file.path(IN,"mv_harmonised.rds"))

mat <- data.table(SNP=rownames(mv$exposure_beta))
for (j in colnames(mv$exposure_beta)) mat[, (j):=mv$exposure_beta[,j]]
mat[, outcome_beta:=mv$outcome_beta]
mat[, outcome_se:=mv$outcome_se]
fwrite(mat, file.path(IN,"mv_matrix.tsv"), sep="\t")
cat("DONE\n")
