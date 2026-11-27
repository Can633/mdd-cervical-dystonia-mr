# =====================================================================
# Reverse MR (exploratory): isolated dystonia (GCST90428086) -> MDD PGC 2025
# Tools: p<5e-6 from the outcome GWAS (no genome-wide significant variants exist)
# Outcome of reverse direction: PGC MDD 2025 no23andMe (GRCh37)
# NOTE: all instruments F<30 -> weak; result is exploratory only.
# =====================================================================
Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.UTF-8")
suppressPackageStartupMessages({
  library(data.table); library(TwoSampleMR); library(MRPRESSO)
  library(RadialMR); library(ggplot2); library(jsonlite)
})
BASE <- "E:/MR_PGC2025_isolated_dystonia/reverse"
set.seed(20261126)
NCASE_MDD <- 412305L; NCTRL_MDD <- 1588397L

logf <- file(file.path(BASE, "reverse_log.txt"), "wt")
say <- function(...) { t <- paste0(..., collapse=""); cat(t,"\n",sep="",file=logf); flush(logf); cat(t,"\n") }
say("=== REVERSE exploratory MR: isolated dystonia -> MDD (PGC 2025) ===")
say("Run:", format(Sys.time()), "| TwoSampleMR", as.character(packageVersion("TwoSampleMR")))

# ---- 1. data ----
tool <- fread(file.path(BASE, "iso_tools.tsv"))
mdd  <- fread(file.path(BASE, "mdd_outcome.tsv"))
setnames(tool, "SNP", "SNP"); setnames(mdd, "SNP", "SNP")
say("ISO tools p<5e-6:", nrow(tool), "| MDD matched:", nrow(mdd))

# ---- 1b. distance-based LD pruning (1 Mb window, keep lowest p) ----
tool <- tool[order(pval)]
tool$chr <- as.integer(tool$chromosome); tool$pos <- as.numeric(tool$base_pair_location)
keep <- rep(TRUE, nrow(tool))
for (i in seq_len(nrow(tool))) {
  if (!keep[i]) next
  same <- keep & (seq_len(nrow(tool)) != i) &
          (tool$chr == tool$chr[i]) & (abs(tool$pos - tool$pos[i]) < 1e6)
  keep[same] <- FALSE
}
tool_p <- tool[keep]
say("After 1Mb distance pruning:", nrow(tool_p), "tools")

make_exp <- function(x) data.frame(
  SNP=x$SNP, beta.exposure=as.numeric(x$beta), se.exposure=as.numeric(x$se),
  effect_allele.exposure=toupper(x$effect_allele), other_allele.exposure=toupper(x$other_allele),
  eaf.exposure=as.numeric(x$eaf), pval.exposure=as.numeric(x$pval),
  chr.exposure=as.integer(x$chromosome), pos.exposure=as.numeric(x$base_pair_location),
  samplesize.exposure=5065, ncase.exposure=2537, ncontrol.exposure=2278,
  Neff.exposure=5065, exposure="Isolated dystonia (GCST90428086)",
  id.exposure="ISO_DYSTONIA_GCST90428086", mr_keep.exposure=TRUE,
  pval_origin.exposure="reported", data_source.exposure="textfile", stringsAsFactors=FALSE)

out_dat <- function(snps, src) {
  z <- src[match(snps, src$SNP)]
  data.frame(SNP=snps, chr.outcome=as.integer(z$chromosome),
    pos.outcome=as.numeric(z$base_pair_location),
    beta.outcome=as.numeric(z$beta), se.outcome=as.numeric(z$se),
    pval.outcome=as.numeric(z$pval), effect_allele.outcome=toupper(z$effect_allele),
    other_allele.outcome=toupper(z$other_allele), eaf.outcome=as.numeric(z$eaf),
    samplesize.outcome=NCASE_MDD+NCTRL_MDD, ncase.outcome=NCASE_MDD,
    ncontrol.outcome=NCTRL_MDD, Neff.outcome=NCASE_MDD+NCTRL_MDD,
    outcome="MDD (PGC 2025, no23andMe, EUR)", id.outcome="MDD_PGC2025_EUR",
    mr_keep.outcome=TRUE, pval_origin.outcome="reported",
    data_source.outcome="textfile", stringsAsFactors=FALSE)
}
add_metrics <- function(d) {
  d <- d[!is.na(d$mr_keep) & d$mr_keep, ]
  d$F_stat <- (d$beta.exposure/d$se.exposure)^2
  d$R2 <- d$beta.exposure^2/(d$beta.exposure^2 + d$Neff.exposure*d$se.exposure^2)
  d$wald_ratio <- d$beta.outcome/d$beta.exposure
  d$eaf_diff <- d$eaf.exposure - d$eaf.outcome
  rownames(d) <- NULL; d
}

ex <- make_exp(tool_p)
ou <- out_dat(ex$SNP, mdd)
ok <- !is.na(ou$beta.outcome)
say("Matched after pruning:", sum(ok))
d2 <- add_metrics(harmonise_data(ex[ok,], ou[ok,], action=2))
d3 <- add_metrics(harmonise_data(ex[ok,], ou[ok,], action=3))
say("Harmonised primary=", nrow(d2), " action3=", nrow(d3),
    " palindromic=", sum(d2$palindromic, na.rm=TRUE),
    " max|dEAF|=", round(max(abs(d2$eaf_diff), na.rm=TRUE), 4))
say("F: mean ", round(mean(d2$F_stat),2), " min ", round(min(d2$F_stat),2),
    " F<10: ", sum(d2$F_stat<10), " F<30: ", sum(d2$F_stat<30),
    " | sumR2=", signif(sum(d2$R2),4))
saveRDS(d2, file.path(BASE,"reverse_harmonised.rds"))

keep_cols <- c("SNP","chr.exposure","pos.exposure","chr.outcome","pos.outcome",
  "effect_allele.exposure","other_allele.exposure","effect_allele.outcome","other_allele.outcome",
  "eaf.exposure","eaf.outcome","beta.exposure","se.exposure","pval.exposure",
  "beta.outcome","se.outcome","pval.outcome","F_stat","R2","wald_ratio","eaf_diff","palindromic")
fwrite(as.data.table(d2[,keep_cols]), file.path(BASE,"Rev_Table1_instruments.csv"))

METHODS <- c("mr_ivw","mr_ivw_mre","mr_ivw_fe","mr_egger_regression",
             "mr_weighted_median","mr_weighted_mode","mr_simple_mode")
fmt <- function(res,label){ x<-as.data.table(res)
  x[,`:=`(analysis=label,OR=exp(b),OR_lo=exp(b-1.96*se),OR_hi=exp(b+1.96*se))]
  x[,.(analysis,method,nsnp,b,se,OR,OR_lo,OR_hi,pval)] }

# ---- 2. main ----
say("\n--- MAIN REVERSE MR ---")
main <- mr(d2, method_list=METHODS)
tab_main <- fmt(main,"Primary")
fwrite(tab_main, file.path(BASE,"Rev_Table2_main_MR.csv"))
print(tab_main[,.(method,nsnp,OR=round(OR,4),lo=round(OR_lo,4),hi=round(OR_hi,4),p=signif(pval,3))])
ivw <- main[main$method=="Inverse variance weighted",]
say("PRIMARY IVW: OR=", round(exp(ivw$b),4), " [", round(exp(ivw$b-1.96*ivw$se),4), ",",
    round(exp(ivw$b+1.96*ivw$se),4), "] p=", signif(ivw$pval,4))

# ---- 3. sensitivity ----
say("\n--- SENSITIVITY ---")
sens <- list()
sens[["Primary"]] <- fmt(ivw,"Primary")
sens[["IVW FE"]] <- fmt(main[main$method=="Inverse variance weighted (fixed effects)",],"IVW FE")
sens[["MR Egger"]] <- fmt(main[main$method=="MR Egger",],"MR Egger")
sens[["Weighted median"]] <- fmt(main[main$method=="Weighted median",],"Weighted median")
sens[["Weighted mode"]] <- fmt(main[main$method=="Weighted mode",],"Weighted mode")
sens[["Simple mode"]] <- fmt(main[main$method=="Simple mode",],"Simple mode")
sens[["action3 (no palindromic)"]] <- fmt(mr(d3, method_list="mr_ivw"),"action3")
# F<=30 subset is empty here (all weak), so no F>=30 sensitivity possible
# drop nominal outcome SNPs (MDD p<0.05)
d_nom <- d2[d2$pval.outcome >= 0.05, ]
if (nrow(d_nom) >= 3) sens[["drop MDD nominal SNPs"]] <- fmt(mr(d_nom, method_list="mr_ivw"),"drop MDD nominal")
# drop extreme EAF discordance
d_eaf <- d2[abs(d2$eaf_diff) <= 0.10, ]
if (nrow(d_eaf) >= 3) sens[["drop |dEAF|>0.10"]] <- fmt(mr(d_eaf, method_list="mr_ivw"),"drop |dEAF|>0.10")
tab_sens <- rbindlist(sens, fill=TRUE)
fwrite(tab_sens, file.path(BASE,"Rev_Table3_sensitivity.csv"))

het <- mr_heterogeneity(d2, method_list=c("mr_ivw","mr_egger_regression"))
eg  <- mr_egger_regression(d2$beta.exposure, d2$beta.outcome,
                           d2$se.exposure, d2$se.outcome)
fwrite(as.data.table(het), file.path(BASE,"Rev_Table4a_heterogeneity.csv"))
fwrite(data.table(intercept=eg$b_i, se=eg$se_i, pval=eg$pval_i),
       file.path(BASE,"Rev_Table4b_egger_intercept.csv"))
het_p_ivw <- suppressWarnings(as.numeric(as.character(het$pval[het$method=="Inverse variance weighted"])))
say("Cochran Q p (IVW)=", signif(het_p_ivw,4),
    " | Egger intercept p=", signif(as.numeric(eg$pval_i),4))

# MR-PRESSO (1000 permutations)
set.seed(20261126)
presso <- tryCatch(MRPRESSO::mr_presso(BetaOutcome="beta.outcome", BetaExposure="beta.exposure",
  SdOutcome="se.outcome", SdExposure="se.exposure", OUTLIERtest=TRUE, DISTORTIONtest=TRUE,
  data=d2, NbDistribution=1000, SignifThreshold=0.05, seed=20261126), error=function(e) e)
if (!inherits(presso,"error")) {
  write(toJSON(presso$`MR-PRESSO results`, auto_unbox=TRUE, digits=6),
        file.path(BASE,"Rev_Table6_presso.json"))
  say("PRESSO global p=", presso$`MR-PRESSO results`$`Global Test`$Pvalue)
} else say("PRESSO failed:", conditionMessage(presso))

# RadialMR
rad <- tryCatch({
  rr <- RadialMR::format_radial(d2$beta.outcome, d2$se.outcome,
                                d2$beta.exposure, d2$se.exposure)
  r <- RadialMR::ivw_radial(rr)
  list(r=r, rr=rr)
}, error=function(e) e)
if (!inherits(rad,"error")) {
  fwrite(as.data.table(rad$r$outliers), file.path(BASE,"Rev_Table7_radial_outliers.csv"))
  say("Radial outliers:", nrow(rad$r$outliers))
} else say("RadialMR failed:", conditionMessage(rad))

# single SNP & LOO
single <- data.table(SNP=d2$SNP, beta_exposure=d2$beta.exposure,
  beta_outcome=d2$beta.outcome, wald_ratio=d2$wald_ratio,
  se=d2$se.outcome/abs(d2$beta.exposure), pval=2*pnorm(-abs(d2$wald_ratio)/(d2$se.outcome/abs(d2$beta.exposure))),
  F_stat=d2$F_stat)
fwrite(single, file.path(BASE,"Rev_Table5a_single_snp.csv"))
loo <- rbindlist(lapply(seq_len(nrow(d2)), function(i) {
  z <- mr(d2[-i,], method_list="mr_ivw")
  data.table(SNP_removed=d2$SNP[i], OR=exp(z$b), pval=z$pval)
}))
fwrite(loo, file.path(BASE,"Rev_Table5b_leave_one_out.csv"))

# Steiger note (directional: tools from a low-powered GWAS; unreliable)
steiger <- tryCatch(directionality_test(d2, snp_r2="exposure"), error=function(e) e)
if (!inherits(steiger,"error")) fwrite(as.data.table(steiger), file.path(BASE,"Rev_Table9_steiger.csv"))

# power
se_ivw <- ivw$se
za <- qnorm(0.975)
or_detect <- exp((za + qnorm(0.8))*se_ivw)
pow <- data.table(OR=c(1.1,1.2,1.5,2.0),
  power=sapply(c(1.1,1.2,1.5,2.0), function(o) {
    lam <- log(o)/se_ivw; pnorm(lam-za) + pnorm(-lam-za) }))
fwrite(data.table(min_detectable_OR_80pct=or_detect), file.path(BASE,"Rev_Table8_power.csv"))
fwrite(pow, file.path(BASE,"Rev_Table8b_power_by_OR.csv"))
say("Detectable OR (80% power)=", round(or_detect,3))

# ---- 4. summary ----
summ <- data.table(
  direction="ISO dystonia -> MDD (exploratory)",
  n_tools=nrow(tool), n_after_prune=nrow(tool_p), n_harmonised=nrow(d2),
  F_mean=mean(d2$F_stat), F_min=min(d2$F_stat), n_F_lt_30=sum(d2$F_stat<30),
  IVW_OR=exp(ivw$b), IVW_lo=exp(ivw$b-1.96*ivw$se), IVW_hi=exp(ivw$b+1.96*ivw$se),
  IVW_p=ivw$pval, Q_p=het$pval[het$method=="Inverse variance weighted"],
  egger_intercept_p=eg$pval_i,
  detectable_OR_80pct=or_detect)
fwrite(summ, file.path(BASE,"Rev_summary.csv"))
say("\nDONE reverse MR")
close(logf)
