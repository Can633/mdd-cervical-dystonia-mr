# =====================================================================
# Final integrated two-sample Mendelian randomization analysis
#   Exposure : Major depressive disorder, PGC 2025 (no 23andMe, EUR), GRCh37
#   Outcome  : Spasmodic torticollis / cervical dystonia, FinnGen R13, GRCh38
#
# Intermediate files (produced by steps 1-3, kept in ../tmp/):
#   exposure_full.tsv : 198 LD-clumped (r2<0.001, 10 Mb, EUR) genome-wide
#                       significant (p<5e-8) instruments with full columns
#                       from pgc-mdd2025_no23andMe_eur_v3-49-24-11_formatted.tsv.gz
#   outcome_raw.tsv   : rows extracted by rsid from the 2.1 GB FinnGen R13
#                       summary-statistics file (extract_outcome.sh)
#   exp_clumped.csv   : clumping result, re-verified against OpenGWAS LD API
#
# This script rebuilds both datasets, harmonises them under the standard
# (action=2) and conservative (action=3) allele handling, runs all MR
# methods, robustness/sensitivity analyses, power approximations, and
# produces publication-style figures and machine-readable result tables.
# =====================================================================

BASE <- "D:/M/mdd+st/MR_analysis"
TMP  <- file.path(BASE, "tmp")
OUT  <- file.path(BASE, "final")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(data.table)
  library(TwoSampleMR)
  library(MRPRESSO)
  library(RadialMR)
  library(ggplot2)
})

set.seed(20261108)   # make bootstrap-based SEs (weighted median/mode) reproducible

logf <- file(file.path(OUT, "analysis_log.txt"), open = "wt")
say <- function(...) {
  txt <- paste0(..., collapse = "")
  cat(txt, "\n", sep = "")
  cat(txt, "\n", sep = "", file = logf)
  flush(logf)
}
say("=== FINAL MR ANALYSIS LOG ===")
say("Run time      : ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
say("R             : ", R.version.string)
say("TwoSampleMR   : ", as.character(packageVersion("TwoSampleMR")))
say("MRPRESSO      : ", as.character(packageVersion("MRPRESSO")))
say("RadialMR      : ", as.character(packageVersion("RadialMR")))
say("ggplot2       : ", as.character(packageVersion("ggplot2")))

# ---------------------------------------------------------------------
# 1. Rebuild exposure / outcome datasets
# ---------------------------------------------------------------------
say("\n--- 1. DATA RECONSTRUCTION ---")
e <- fread(file.path(TMP, "exposure_full.tsv"))
e <- e[!is.na(rsid) & rsid != "NA" & !duplicated(rsid)]
e[, Neff := 4 / (1 / ncases + 1 / ncontrols)]
say("Exposure instruments (clumped): ", nrow(e))

exp_dat <- data.frame(
  SNP                   = e$rsid,
  beta.exposure         = as.numeric(e$beta),
  se.exposure           = as.numeric(e$standard_error),
  effect_allele.exposure = toupper(e$effect_allele),
  other_allele.exposure  = toupper(e$other_allele),
  eaf.exposure          = as.numeric(e$effect_allele_frequency),
  pval.exposure         = as.numeric(e$p_value),
  chr.exposure          = as.integer(e$chromosome),
  pos.exposure          = as.integer(e$base_pair_location),
  info.exposure         = as.numeric(e$info),
  samplesize.exposure   = as.numeric(e$n),
  ncases.exposure       = as.numeric(e$ncases),
  ncontrols.exposure    = as.numeric(e$ncontrols),
  Neff.exposure         = as.numeric(e$Neff),
  exposure              = "Major depressive disorder (PGC 2025, no23andMe, EUR)",
  id.exposure           = "MDD_PGC2025_EUR",
  mr_keep.exposure      = TRUE,
  pval_origin.exposure  = "reported",
  data_source.exposure  = "textfile",
  stringsAsFactors      = FALSE
)

o <- fread(file.path(TMP, "outcome_raw.tsv"))
setnames(o, "#chrom", "chrom_out")
o <- o[!duplicated(rsids)]
NCASE <- 1185L
NCTRL <- 499001L
say("Outcome rows extracted         : ", nrow(o))
say("Outcome cases / controls       : ", NCASE, " / ", NCTRL,
    "  (cases verified at r13.risteys.finngen.fi)")

out_dat <- data.frame(
  SNP                  = o$rsids,
  chr.outcome          = as.integer(o$chrom_out),
  pos.outcome          = as.integer(o$pos),
  beta.outcome         = as.numeric(o$beta),
  se.outcome           = as.numeric(o$sebeta),
  pval.outcome         = as.numeric(o$pval),
  effect_allele.outcome = toupper(o$alt),
  other_allele.outcome  = toupper(o$ref),
  eaf.outcome          = as.numeric(o$af_alt),
  samplesize.outcome   = NCASE + NCTRL,
  ncase.outcome        = NCASE,
  ncontrol.outcome     = NCTRL,
  outcome              = "Spasmodic torticollis (FinnGen R13)",
  id.outcome           = "FinnGen_R13_G6_SPASMODIC_TORTICOLLIS",
  mr_keep.outcome      = TRUE,
  pval_origin.outcome  = "reported",
  data_source.outcome  = "textfile",
  stringsAsFactors     = FALSE
)

# rsid-based matching (exposure GRCh37, outcome GRCh38): coordinates are
# intentionally NOT used for merging, only allele letters + allele frequencies.
d2 <- harmonise_data(exp_dat, out_dat, action = 2)   # standard
d3 <- harmonise_data(exp_dat, out_dat, action = 3)   # conservative: drop all palindromes

add_metrics <- function(d) {
  d <- d[!is.na(d$mr_keep) & d$mr_keep, ]
  d$F_stat <- (d$beta.exposure / d$se.exposure)^2
  d$R2     <- d$beta.exposure^2 / (d$beta.exposure^2 + d$Neff.exposure * d$se.exposure^2)
  d$wald_ratio <- d$beta.outcome / d$beta.exposure
  rownames(d) <- NULL
  d
}
d2 <- add_metrics(d2)
d3 <- add_metrics(d3)
say("Primary harmonised SNPs (action=2)      : ", nrow(d2))
say("Conservative harmonised SNPs (action=3) : ", nrow(d3))
say("Palindromic SNPs in primary set         : ", sum(d2$palindromic))
say("Ambiguous (EAF ~0.5) SNPs              : ", sum(d2$ambiguous))
say("Incompatible alleles removed           : ", sum(d2$remove))
say("max |EAF.diff|                         : ",
    round(max(abs(d2$eaf.exposure - d2$eaf.outcome), na.rm = TRUE), 4))

prev <- readRDS(file.path(BASE, "harmonized_data.rds"))
say("Reproducibility: identical SNP set to stored harmonised data: ",
    setequal(prev$SNP, d2$SNP))
saveRDS(d2, file.path(OUT, "primary_harmonised.rds"))
saveRDS(d3, file.path(OUT, "conservative_harmonised.rds"))
fwrite(as.data.table(d2[, c("SNP","chr.exposure","pos.exposure","chr.outcome","pos.outcome",
                           "effect_allele.exposure","other_allele.exposure",
                           "effect_allele.outcome","other_allele.outcome",
                           "eaf.exposure","eaf.outcome","beta.exposure","se.exposure",
                           "pval.exposure","beta.outcome","se.outcome","pval.outcome",
                           "F_stat","R2","wald_ratio","palindromic","action")]),
       file.path(OUT, "Table1_instruments.csv"))

# ---------------------------------------------------------------------
# 2. Instrument strength / dataset info
# ---------------------------------------------------------------------
say("\n--- 2. INSTRUMENT STRENGTH ---")
say("F statistic: mean ", round(mean(d2$F_stat), 2),
    " median ", round(median(d2$F_stat), 2),
    " min ", round(min(d2$F_stat), 2),
    " max ", round(max(d2$F_stat), 2),
    " | F<10 : ", sum(d2$F_stat < 10))
say("Sum of per-SNP R2 : ", signif(sum(d2$R2), 4),
    " | mean EAF : ", round(mean(d2$eaf.exposure), 4))
# Per-SNP effective sample sizes differ slightly in the exposure GWAS;
# report the maximum as the representative study size.
ecase  <- max(e$ncases)
ectrl  <- max(e$ncontrols)
info <- data.table(
  item = c("exposure_file","outcome_file","exposure_build","outcome_build",
           "exposure_cases_max","exposure_controls_max","outcome_cases","outcome_controls",
           "p_threshold","clump_r2","clump_kb","clump_population",
           "n_significant_before_clump","n_instruments_after_clump",
           "n_instruments_analysed","n_palindromic","mean_F","min_F",
           "n_F_below_10","sum_R2","mean_EAF"),
  value = c("pgc-mdd2025_no23andMe_eur_v3-49-24-11_formatted.tsv.gz",
            "finngen_R13_G6_SPASMODIC_TORTICOLLIS","GRCh37","GRCh38",
            ecase, ectrl, NCASE, NCTRL,
            "5e-8","0.001","10000","EUR (1000G via OpenGWAS API)",
            14446, nrow(e), nrow(d2), sum(d2$palindromic),
            round(mean(d2$F_stat),2), round(min(d2$F_stat),2),
            sum(d2$F_stat<10), signif(sum(d2$R2),5), round(mean(d2$eaf.exposure),4)))
fwrite(info, file.path(OUT, "Table0_dataset_info.csv"))

# ---------------------------------------------------------------------
# 3. Main MR
# ---------------------------------------------------------------------
METHODS <- c("mr_ivw","mr_ivw_mre","mr_ivw_fe","mr_egger_regression",
             "mr_weighted_median","mr_weighted_mode","mr_simple_mode")
fmt_res <- function(res, label) {
  x <- as.data.table(res)
  x[, `:=`(analysis = label, OR = exp(b), OR_lo = exp(b - 1.96*se),
           OR_hi = exp(b + 1.96*se))]
  x[, .(analysis, method, nsnp, b, se, OR, OR_lo, OR_hi, pval)]
}
say("\n--- 3. MAIN MR ESTIMATES ---")
res_main <- mr(d2, method_list = METHODS)
tab_main <- fmt_res(res_main, "Primary (action=2)")
fwrite(tab_main, file.path(OUT, "Table2_main_MR.csv"))
print(tab_main[, .(method, nsnp, OR = round(OR,4), OR_lo = round(OR_lo,4),
                   OR_hi = round(OR_hi,4), pval = signif(pval,3))])
ivw <- res_main[res_main$method == "Inverse variance weighted", ]
egger <- res_main[res_main$method == "MR Egger", ]
wm   <- res_main[res_main$method == "Weighted median", ]
wmod <- res_main[res_main$method == "Weighted mode", ]
smod <- res_main[res_main$method == "Simple mode", ]
say("PRIMARY IVW: OR = ", round(exp(ivw$b),4), " [", round(exp(ivw$b-1.96*ivw$se),4),
    ", ", round(exp(ivw$b+1.96*ivw$se),4), "]  p = ", signif(ivw$pval,4))

# Heterogeneity + pleiotropy
say("\n--- 4. HETEROGENEITY / PLEIOTROPY ---")
het <- mr_heterogeneity(d2, method_list = c("mr_ivw","mr_egger_regression"))
pl  <- mr_pleiotropy_test(d2)
qi  <- het[grep("Inverse", het$method)[1], ]
I2  <- 100 * max(0, (qi$Q - qi$Q_df)) / qi$Q
say("Cochran Q (IVW) = ", round(qi$Q,2), " df = ", qi$Q_df,
    " p = ", signif(qi$Q_pval,4), " | I2 = ", round(I2,2), "%")
say("MR-Egger intercept = ", round(pl$egger_intercept,6),
    " (SE ", round(pl$se,6), ") p = ", signif(pl$pval,4))
fwrite(as.data.table(het), file.path(OUT, "Table4a_heterogeneity.csv"))
fwrite(as.data.table(pl),  file.path(OUT, "Table4b_egger_intercept.csv"))

# Single SNP / leave-one-out
ss  <- mr_singlesnp(d2)
ss$F_stat <- d2$F_stat[match(ss$SNP, d2$SNP)]
ss$OR <- exp(ss$b); ss$OR_lo <- exp(ss$b-1.96*ss$se); ss$OR_hi <- exp(ss$b+1.96*ss$se)
fwrite(as.data.table(ss), file.path(OUT, "Table5a_single_snp.csv"))
loo <- mr_leaveoneout(d2)
fwrite(as.data.table(loo), file.path(OUT, "Table5b_leave_one_out.csv"))
say("Single-SNP nominal p<0.05 : ", sum(ss$p < 0.05),
    " | Bonferroni p<", signif(0.05/nrow(d2),3), " : ", sum(ss$p < 0.05/nrow(d2)))
say("LOO IVW beta range : ", round(min(loo$b),5), " to ", round(max(loo$b),5),
    " | any direction flip : ", any(sign(loo$b) != sign(ivw$b)),
    " | any LOO p>0.05 : ", any(loo$pval > 0.05))
say("Wald ratios concordant with IVW direction : ",
    round(100*mean(sign(d2$wald_ratio) == sign(ivw$b)), 1), "%")

# ---------------------------------------------------------------------
# 5. Sensitivity analyses
# ---------------------------------------------------------------------
say("\n--- 5. SENSITIVITY ANALYSES ---")
sens <- list()
add_sens <- function(res, label, note) {
  x <- fmt_res(res, label); x[, note := note]; sens[[length(sens)+1]] <<- x
}
add_sens(res_main, "Primary", "All harmonised SNPs, action=2")

# (a) conservative harmonisation: remove all 15 palindromic SNPs
res_cons <- mr(d3, method_list = c("mr_ivw","mr_egger_regression",
                                   "mr_weighted_median","mr_weighted_mode","mr_simple_mode"))
add_sens(res_cons, "Conservative harmonise",
         paste0("action=3, all ", sum(d2$palindromic), " palindromic SNPs excluded"))
say("Conservative IVW OR = ",
    round(exp(res_cons$b[res_cons$method=="Inverse variance weighted"]),4),
    " p = ", signif(res_cons$pval[res_cons$method=="Inverse variance weighted"],4))

# (b) drop SNPs nominally associated with the outcome (possible direct effects)
d_noout <- d2[d2$pval.outcome >= 0.05, ]
res_noout <- mr(d_noout, method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median"))
add_sens(res_noout, "Exclude outcome-nominal SNPs",
         paste0("removed ", nrow(d2)-nrow(d_noout), " SNPs with outcome p<0.05"))
say("Excluding ", nrow(d2)-nrow(d_noout), " outcome-associated SNPs: IVW OR = ",
    round(exp(res_noout$b[1]),4), " p = ", signif(res_noout$pval[1],4))

# (c) MR-PRESSO: global test, outlier detection, distortion test
say("Running MR-PRESSO with 1000 permutations ...")
set.seed(20261108)
press <- try(mr_presso(
  BetaOutcome   = "beta.outcome",
  BetaExposure  = "beta.exposure",
  SdOutcome     = "se.outcome",
  SdExposure    = "se.exposure",
  data          = as.data.frame(d2),
  OUTLIERtest   = TRUE,
  DISTORTIONtest = TRUE,
  NbDistribution = 1000,
  SignifThreshold = 0.05
), silent = TRUE)
presso_out <- character(0)
if (!inherits(press, "try-error")) {
  gl <- as.data.table(press[["Main MR results"]])
  fwrite(gl, file.path(OUT, "Table6a_MRPRESSO_main.csv"))
  saveRDS(press, file.path(OUT, "mr_presso_full.rds"))
  # MRPRESSO 1.0 returns a list whose "Global Test" holds RSSobs and Pvalue.
  # A "Distortion Test" element only exists when the global test is significant
  # and outliers are detected.
  mrres <- press[["MR-PRESSO results"]]
  gname <- grep("Global", names(mrres), value = TRUE)[1]
  gres  <- mrres[[gname]]
  gr <- suppressWarnings(as.numeric(gres[["RSSobs"]]))
  gp <- suppressWarnings(as.numeric(gres[["Pvalue"]]))
  if (!length(gr)) gr <- NA_real_
  if (!length(gp)) gp <- NA_real_
  dname <- grep("Distortion", names(mrres), value = TRUE)
  dt <- if (length(dname)) mrres[[dname[1]]] else NULL
  ol <- character(0); dp <- NA_real_
  if (!is.null(dt)) {
    idx <- dt[["outliers indices"]]
    if (!is.null(idx) && length(idx)) {
      idx <- as.integer(idx); idx <- idx[idx > 0 & idx <= nrow(d2)]
      ol <- d2$SNP[idx]
    }
    dp <- suppressWarnings(as.numeric(dt[["distortion coefficient"]][["P-value"]]))
    if (!length(dp)) dp <- NA_real_
  }
  say("MR-PRESSO global test: RSSobs = ", round(gr,2), " p = ", signif(gp,4))
  say("MR-PRESSO outliers   : ", if (length(ol)) paste(ol, collapse=", ") else "none")
  say("MR-PRESSO distortion p: ", if (is.na(dp)) "not performed (no outliers)" else signif(dp,4))
  print(gl)
  fwrite(data.table(
    item  = c("global_RSSobs","global_p","distortion_p","n_outliers","outlier_SNPs"),
    value = c(sprintf("%.3f", gr), sprintf("%.4g", gp),
              if (is.na(dp)) "not performed (no significant outliers)" else sprintf("%.4g", dp),
              as.character(length(ol)),
              if (length(ol)) paste(ol, collapse="; ") else "none")),
    file.path(OUT, "Table6b_MRPRESSO_tests.csv"))
  presso_out <- ol
  if (length(ol)) {
    d_no <- d2[!d2$SNP %in% ol, ]
    res_no <- mr(d_no, method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median"))
    add_sens(res_no, "Exclude MR-PRESSO outliers",
             paste0("removed ", length(ol), " outlier SNPs"))
  }
} else {
  say("MR-PRESSO FAILED: ", attr(press,"condition")$message)
}

# (d) Radial IVW outlier detection
rad <- try({
  ri <- format_radial(BXG = d2$beta.exposure, BYG = d2$beta.outcome,
                      seBXG = d2$se.exposure, seBYG = d2$se.outcome,
                      RSID = d2$SNP)
  ivw_radial(ri, alpha = 0.05, weights = 3, summary = FALSE)
}, silent = TRUE)
if (!inherits(rad, "try-error")) {
  saveRDS(rad, file.path(OUT, "radial_ivw.rds"))
  say("RadialMR IVW object saved")
  ro <- try(as.character(rad$outliers$RSID), silent = TRUE)
  if (inherits(ro,"try-error")) ro <- character(0)
  say("Radial IVW outliers (alpha=0.05): ",
      if (length(ro)) paste(ro, collapse=", ") else "none")
  fwrite(data.table(RSID = if (length(ro)) ro else character(0)),
         file.path(OUT, "Table6c_radial_outliers.csv"))
  if (length(ro) && length(ro) < nrow(d2)/2) {
    d_r <- d2[!d2$SNP %in% ro, ]
    res_r <- mr(d_r, method_list = c("mr_ivw","mr_weighted_median"))
    add_sens(res_r, "Exclude radial outliers", paste0("removed ", length(ro), " SNPs"))
  }
} else say("RadialMR FAILED: ", attr(rad,"condition")$message)

sens_tab <- rbindlist(sens, use.names = TRUE, fill = TRUE)
fwrite(sens_tab, file.path(OUT, "Table3_sensitivity_all_methods.csv"))
sens_ivw <- sens_tab[method == "Inverse variance weighted", ]
fwrite(sens_ivw, file.path(OUT, "Table3b_sensitivity_IVW.csv"))
say("\n--- IVW across sensitivity scenarios ---")
print(sens_ivw[, .(analysis, nsnp, OR = round(OR,4), OR_lo = round(OR_lo,4),
                   OR_hi = round(OR_hi,4), pval = signif(pval,4), note)])

# ---------------------------------------------------------------------
# 6. Steiger directionality (two parameterisations) + power
# ---------------------------------------------------------------------
say("\n--- 6. DIRECTIONALITY / POWER ---")
ncase_e <- unique(d2$ncases.exposure)[1]; nctrl_e <- unique(d2$ncontrols.exposure)[1]
st_lor <- try({
  dd <- d2
  dd$r.exposure <- get_r_from_lor(dd$beta.exposure, dd$eaf.exposure,
                                  ncase_e, nctrl_e, prevalence = 0.10)
  dd$r.outcome  <- get_r_from_lor(dd$beta.outcome, dd$eaf.outcome,
                                  NCASE, NCTRL, prevalence = 0.0001)
  directionality_test(dd)
}, silent = TRUE)
if (!inherits(st_lor,"try-error")) {
  fwrite(as.data.table(st_lor), file.path(OUT, "Table7a_steiger_lor.csv"))
  say("Standard Steiger (effect-size based): r2_exp = ",
      signif(st_lor$snp_r2.exposure,4), " r2_out = ", signif(st_lor$snp_r2.outcome,4),
      " correct_direction = ", st_lor$correct_causal_direction,
      " p = ", signif(st_lor$steiger_pval,4))
} else say("Standard Steiger failed: ", attr(st_lor,"condition")$message)

# Alternative, noise-robust parameterisation using p-values (avoids inflated
# outcome R2 caused by noisy log-OR estimates in a small case sample).
r_e <- get_r_from_pn(d2$pval.exposure, d2$samplesize.exposure)
r_o <- get_r_from_pn(d2$pval.outcome,  d2$samplesize.outcome)
r2e <- sum(2 * r_e^2 * d2$eaf.exposure * (1-d2$eaf.exposure))
r2o <- sum(2 * r_o^2 * d2$eaf.outcome  * (1-d2$eaf.outcome))
say("Alternative Steiger (p-value based): r2_exp = ", signif(r2e,4),
    " r2_out = ", signif(r2o,4), " ratio = ", round(r2e/r2o,2),
    " | exposure>outcome: ", r2e > r2o)
fwrite(data.table(
  test = c("standard_effect_size_based","alternative_pvalue_based"),
  r2_exposure = c(if(!inherits(st_lor,"try-error")) st_lor$snp_r2.exposure else NA_real_, r2e),
  r2_outcome  = c(if(!inherits(st_lor,"try-error")) st_lor$snp_r2.outcome  else NA_real_, r2o),
  correct_direction = c(if(!inherits(st_lor,"try-error")) st_lor$correct_causal_direction else NA, r2e > r2o),
  note = c("Uses noisy log-OR estimates; unreliable when outcome GWAS has few cases",
           "Uses p-values and sample size; robust to noisy beta estimates")
), file.path(OUT, "Table7b_steiger_comparison.csv"))

se_ivw <- ivw$se
or_grid <- c(1.1,1.2,1.3,1.4,1.5,1.6,1.8,2.0)
pw <- sapply(or_grid, function(x)
  1 - pchisq(qchisq(0.95,1), df = 1, ncp = (log(x)/se_ivw)^2))
mde80 <- exp((qnorm(0.975) + qnorm(0.80)) * se_ivw)
say("Approximate power (IVW SE = ", round(se_ivw,4), ") for OR=1.5: ",
    round(100*pw[5],1), "%")
say("Minimum OR detectable with 80% power: ", round(mde80,3))
fwrite(data.table(assumed_OR = or_grid, power = round(pw,4),
                  note = "Approximate; based on observed IVW standard error"),
       file.path(OUT, "Table8_power.csv"))
fwrite(data.table(item = c("ivw_se","OR_80pct_power","power_at_OR_1.5"),
                  value = c(se_ivw, mde80, pw[5])),
       file.path(OUT, "Table8b_power_summary.csv"))

# ---------------------------------------------------------------------
# 7. Figures
# ---------------------------------------------------------------------
say("\n--- 7. FIGURES ---")
th <- theme_bw(base_size = 12) +
      theme(panel.grid.minor = element_blank(),
            legend.position = "bottom",
            plot.title = element_text(face = "bold", size = 13))
save_plot <- function(p, name, w, h) {
  ggsave(file.path(OUT, paste0(name, ".png")), p, width = w, height = h,
         dpi = 180, limitsize = FALSE)
  ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = w, height = h,
         limitsize = FALSE)
  say("  saved ", name, ".png / .pdf")
}

# Fig 1: scatter plot with all method slopes
lns <- rbind(
  data.frame(method = "IVW (multiplicative RE)", a = 0,               b = ivw$b),
  data.frame(method = "MR Egger",                a = pl$egger_intercept, b = egger$b),
  data.frame(method = "Weighted median",         a = 0,               b = wm$b),
  data.frame(method = "Weighted mode",           a = 0,               b = wmod$b),
  data.frame(method = "Simple mode",             a = 0,               b = smod$b))
cols <- c("IVW (multiplicative RE)" = "#c0392b", "MR Egger" = "#2980b9",
          "Weighted median" = "#27ae60", "Weighted mode" = "#8e44ad",
          "Simple mode" = "#d68910")
p1 <- ggplot(d2, aes(x = beta.exposure, y = beta.outcome)) +
  geom_segment(aes(x = beta.exposure - 1.96*se.exposure,
                   xend = beta.exposure + 1.96*se.exposure,
                   y = beta.outcome, yend = beta.outcome),
               alpha = 0.18, colour = "grey55") +
  geom_errorbar(aes(ymin = beta.outcome - 1.96*se.outcome,
                    ymax = beta.outcome + 1.96*se.outcome),
                alpha = 0.18, colour = "grey55", width = 0) +
  geom_abline(data = lns, aes(intercept = a, slope = b, colour = method),
              linewidth = 1.0) +
  geom_point(size = 1.7, colour = "#1f4e79", alpha = 0.9) +
  scale_colour_manual(values = cols) +
  labs(x = "SNP effect on MDD (log odds)",
       y = "SNP effect on spasmodic torticollis (log odds)",
       title = "MDD -> spasmodic torticollis: SNP effect scatter plot",
       subtitle = paste0(nrow(d2), " LD-independent instruments; IVW OR = ",
                         round(exp(ivw$b),3), " (p = ", signif(ivw$pval,3), ")"),
       colour = "MR method") + th
save_plot(p1, "Fig1_scatter", 9, 7)

# Fig 2: per-SNP Wald ratio forest plot
ssp <- as.data.table(ss)
ssp[, `:=`(OR = exp(b), lo = exp(b-1.96*se), hi = exp(b+1.96*se))]
setorder(ssp, OR)
ssp[, idx := 1:.N]
p2 <- ggplot(ssp, aes(x = OR, y = idx)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_vline(xintercept = exp(ivw$b), colour = "#c0392b", alpha = 0.7) +
  geom_segment(aes(x = lo, xend = hi, y = idx, yend = idx), colour = "grey55") +
  geom_point(aes(colour = p < 0.05), size = 1.0) +
  scale_colour_manual(values = c("FALSE" = "#1f4e79", "TRUE" = "#c0392b"),
                      name = "SNP p<0.05") +
  scale_x_log10() +
  scale_y_continuous(breaks = 1:nrow(ssp), labels = ssp$SNP) +
  labs(x = "Wald ratio OR (per SNP, log scale)", y = "SNP",
       title = "Single-SNP Wald ratio estimates",
       subtitle = "Red vertical line = overall IVW estimate") +
  th + theme(axis.text.y = element_text(size = 3.6),
             legend.position = "top")
save_plot(p2, "Fig2_forest_single_SNP", 8, 26)

# Fig 3: leave-one-out
loo_t <- as.data.table(loo)
loo_t[, `:=`(OR = exp(b), lo = exp(b-1.96*se), hi = exp(b+1.96*se))]
setorder(loo_t, OR)
loo_t[, idx := 1:.N]
p3 <- ggplot(loo_t, aes(x = OR, y = idx)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_vline(xintercept = exp(ivw$b), colour = "#c0392b", alpha = 0.7) +
  geom_segment(aes(x = lo, xend = hi, y = idx, yend = idx), colour = "grey55") +
  geom_point(size = 1.0, colour = "#1f4e79") +
  scale_y_continuous(breaks = 1:nrow(loo_t), labels = loo_t$SNP) +
  labs(x = "IVW OR after removing this SNP", y = "SNP removed",
       title = "Leave-one-out sensitivity analysis",
       subtitle = "Red line = full IVW estimate; dashed line = OR 1") +
  th + theme(axis.text.y = element_text(size = 3.6))
save_plot(p3, "Fig3_leave_one_out", 8, 26)

# Fig 4: funnel plot
fd <- data.table(wald = d2$wald_ratio,
                 prec = 1/abs(d2$se.outcome/d2$beta.exposure))
fd <- fd[is.finite(wald) & is.finite(prec)]
xr <- quantile(fd$wald, c(0.02, 0.98))
xlo <- min(xr[1] - 1, ivw$b - 4); xhi <- max(xr[2] + 1, ivw$b + 4)
fy <- seq(0.01, max(fd$prec), length.out = 300)
fl <- data.frame(y = fy, lo = ivw$b - 1.96/fy, hi = ivw$b + 1.96/fy)
p4 <- ggplot(fd, aes(x = wald, y = prec)) +
  geom_line(data = fl, aes(x = lo, y = y), linetype = "dashed", colour = "grey45") +
  geom_line(data = fl, aes(x = hi, y = y), linetype = "dashed", colour = "grey45") +
  geom_vline(xintercept = ivw$b, colour = "#c0392b") +
  geom_point(size = 1.4, colour = "#1f4e79", alpha = 0.8) +
  coord_cartesian(xlim = c(xlo, xhi)) +
  labs(x = "Wald ratio (beta_outcome / beta_exposure)",
       y = "Precision (1 / SE of Wald ratio)",
       title = "Funnel plot of instrument-specific effects",
       subtitle = "Dashed lines = 95% confidence interval around IVW; x-axis truncated for display") + th
save_plot(p4, "Fig4_funnel", 9, 7)

# Fig 5: method comparison forest plot
mm <- copy(tab_main)[order(OR)]
mm[, idx := 1:.N]
p5 <- ggplot(mm, aes(x = OR, y = idx)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_segment(aes(x = OR_lo, xend = OR_hi, y = idx, yend = idx),
               linewidth = 1.1, colour = "#1f4e79") +
  geom_point(size = 2.6, colour = "#c0392b") +
  scale_x_log10() +
  scale_y_continuous(breaks = 1:nrow(mm), labels = mm$method) +
  labs(x = "Odds ratio (log scale)", y = "MR method",
       title = "MR estimates across methods",
       subtitle = paste0(nrow(d2), " instruments; point = OR, bar = 95% CI")) + th
save_plot(p5, "Fig5_method_forest", 9, 6)

# Fig 6: sensitivity IVW comparison
sk <- copy(sens_ivw)[order(OR)]
sk[, idx := 1:.N]
p6 <- ggplot(sk, aes(x = OR, y = idx)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_segment(aes(x = OR_lo, xend = OR_hi, y = idx, yend = idx),
               linewidth = 1.1, colour = "#1f4e79") +
  geom_point(aes(size = nsnp), colour = "#c0392b") +
  scale_x_log10() +
  scale_y_continuous(breaks = 1:nrow(sk), labels = sk$analysis) +
  labs(x = "IVW odds ratio (log scale)", y = "Analysis",
       title = "IVW estimate across sensitivity scenarios") + th
save_plot(p6, "Fig6_sensitivity_IVW", 9, 6)

say("\n=== ALL ANALYSES COMPLETED ===")
close(logf)
