# =====================================================================
# Forward MR: ieu-b-102 (MDD, Howard 2019 PGC) -> FinnGen R13 spasmodic torticollis
# Exposure from local VCF (E:/新建文件夹/ieu-b-102.vcf.gz), GRCh37
# Outcome from FinnGen R13 G6 (GRCh38), rsID match, 1185 cases/499001 controls
# Reuses the validated analysis template from GCST90436671_Aexposure/02_mr_analysis.R
# =====================================================================
Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.UTF-8")
suppressPackageStartupMessages({
  library(data.table); library(TwoSampleMR); library(MRPRESSO)
  library(RadialMR); library(ggplot2)
})
BASE <- "E:/MR_ieu-b-102"
set.seed(20261125)
NCASE <- 1185L; NCTRL <- 499001L; PREV_OUT <- NCASE/(NCASE+NCTRL)
logf <- file(file.path(BASE,"analysis_log.txt"),"wt")
say <- function(...) { t<-paste0(...,collapse=""); cat(t,"\n",sep="",file=logf); flush(logf); cat(t,"\n") }
say("=== MDD (ieu-b-102, Howard 2019) -> FinnGen R13 torticollis ===")
say("Run:",format(Sys.time()),"| TwoSampleMR",as.character(packageVersion("TwoSampleMR")))

e <- fread(file.path(BASE,"instruments_gws.tsv")); e <- e[!duplicated(SNP)]
o <- fread(file.path(BASE,"tmp/outcome_extracted.tsv")); setnames(o,"#chrom","chrom")
o <- o[!is.na(rsids) & nzchar(rsids)]
o <- o[!duplicated(rsids)]
say("Instruments:",nrow(e),"| outcome rows:",nrow(o))

exp_dat <- function(x) data.frame(SNP=x$SNP,
  beta.exposure=as.numeric(x$beta), se.exposure=as.numeric(x$se),
  effect_allele.exposure=toupper(x$ea), other_allele.exposure=toupper(x$nea),
  eaf.exposure=as.numeric(x$eaf), pval.exposure=10^(-as.numeric(x$lp)),
  samplesize.exposure=500199, ncases.exposure=170756, ncontrols.exposure=329443,
  exposure="MDD (ieu-b-102)", id.exposure="ieu-b-102",
  mr_keep.exposure=TRUE, pval_origin.exposure="reported",
  data_source.exposure="textfile", stringsAsFactors=FALSE)

out_dat <- function(snps) {
  z <- o[match(snps,o$rsids)]
  data.frame(SNP=snps, beta.outcome=as.numeric(z$beta), se.outcome=as.numeric(z$sebeta),
    pval.outcome=as.numeric(z$pval),
    effect_allele.outcome=toupper(z$alt), other_allele.outcome=toupper(z$ref),
    eaf.outcome=as.numeric(z$af_alt),
    samplesize.outcome=NCASE+NCTRL, ncase.outcome=NCASE, ncontrol.outcome=NCTRL,
    outcome="Spasmodic torticollis (FinnGen R13)", id.outcome="FinnGen_R13_G6",
    mr_keep.outcome=TRUE, pval_origin.outcome="reported",
    data_source.outcome="textfile", stringsAsFactors=FALSE)
}

add_metrics <- function(d) {
  d <- d[!is.na(d$mr_keep) & d$mr_keep,]
  d$F_stat <- (d$beta.exposure/d$se.exposure)^2
  d$R2 <- d$beta.exposure^2/(d$beta.exposure^2 + d$samplesize.exposure*d$se.exposure^2)
  d$wald_ratio <- d$beta.outcome/d$beta.exposure
  d$eaf_diff <- d$eaf.exposure - d$eaf.outcome
  rownames(d)<-NULL; d
}

ex <- exp_dat(e); ou <- out_dat(e$SNP)
matched <- !is.na(ou$beta.outcome)
ex <- ex[matched,]; ou <- ou[matched,]
say("Matched instruments with outcome data:",nrow(ex))
d2 <- add_metrics(harmonise_data(ex,ou,action=2))
d3 <- add_metrics(harmonise_data(ex,ou,action=3))
say("harmonised(action=2)=",nrow(d2)," action3=",nrow(d3),
    " palindromic=",sum(d2$palindromic),
    " max|dEAF|=",round(max(abs(d2$eaf_diff),na.rm=TRUE),4),
    " F mean=",round(mean(d2$F_stat),2)," min=",round(min(d2$F_stat),2))
saveRDS(d2,file.path(BASE,"primary_harmonised.rds"))
keep<-c("SNP","effect_allele.exposure","other_allele.exposure","effect_allele.outcome",
  "other_allele.outcome","eaf.exposure","eaf.outcome","beta.exposure","se.exposure",
  "pval.exposure","beta.outcome","se.outcome","pval.outcome","F_stat","R2","wald_ratio",
  "eaf_diff","palindromic","action")
fwrite(as.data.table(d2[,intersect(keep,names(d2))]),file.path(BASE,"Table1_instruments.csv"))

METHODS<-c("mr_ivw","mr_ivw_mre","mr_ivw_fe","mr_egger_regression",
           "mr_weighted_median","mr_weighted_mode","mr_simple_mode")
SCEN<-c("mr_ivw","mr_egger_regression","mr_weighted_median","mr_weighted_mode","mr_simple_mode")
fmt<-function(res,label){x<-as.data.table(res)
  x[,`:=`(analysis=label,OR=exp(b),OR_lo=exp(b-1.96*se),OR_hi=exp(b+1.96*se))]
  x[,.(analysis,method,nsnp,b,se,OR,OR_lo,OR_hi,pval)]}

main <- mr(d2,method_list=METHODS)
tab <- fmt(main,"Primary")
fwrite(tab,file.path(BASE,"Table2_main_MR.csv"))
print(tab[,.(method,nsnp,OR=round(OR,4),lo=round(OR_lo,4),hi=round(OR_hi,4),p=signif(pval,3))])
ivw <- main[main$method=="Inverse variance weighted",]
say("PRIMARY IVW: OR=",round(exp(ivw$b),4)," [",round(exp(ivw$b-1.96*ivw$se),4),",",
    round(exp(ivw$b+1.96*ivw$se),4),"] p=",signif(ivw$pval,4))

het <- mr_heterogeneity(d2,method_list=c("mr_ivw","mr_egger_regression"))
pl <- mr_pleiotropy_test(d2)
qi <- het[grep("Inverse",het$method)[1],]
I2 <- 100*max(0,qi$Q-qi$Q_df)/qi$Q
say("Q=",round(qi$Q,2)," df=",qi$Q_df," p=",signif(qi$Q_pval,4)," I2=",round(I2,2),
    "% | Egger intercept p=",signif(pl$pval,4))
fwrite(as.data.table(het),file.path(BASE,"Table4a_heterogeneity.csv"))
fwrite(as.data.table(pl),file.path(BASE,"Table4b_egger.csv"))

loo <- mr_leaveoneout(d2); fwrite(as.data.table(loo),file.path(BASE,"Table5b_loo.csv"))
say("LOO range=",round(min(loo$b),4)," to ",round(max(loo$b),4),
    " sign flip=",any(sign(loo$b)!=sign(ivw$b))," any p>0.05=",any(loo$p>0.05))
ss <- mr_singlesnp(d2); fwrite(as.data.table(ss),file.path(BASE,"Table5a_singlesnp.csv"))
say("Wald concordance=",round(100*mean(sign(d2$wald_ratio)==sign(ivw$b)),1),"%")

sens<-list()
add<-function(res,label,note){x<-fmt(res,label);x[,note:=note];sens[[length(sens)+1]]<<-x}
add(main,"Primary","LD-clumped action=2")
add(mr(d3,method_list=SCEN),"No palindromes",paste0("removed ",sum(d2$palindromic)))
de<-d2[abs(d2$eaf_diff)<=0.10,]
if(nrow(de)>=5) add(mr(de,method_list=SCEN),"Exclude |dEAF|>0.10",paste0("removed ",nrow(d2)-nrow(de)))
dn<-d2[d2$pval.outcome>=0.05,]
if(nrow(dn)>=5) add(mr(dn,method_list=SCEN),"Exclude outcome-nominal",paste0("removed ",nrow(d2)-nrow(dn)))
dm<-d2[!(d2$effect_allele.exposure=="" | is.na(d2$effect_allele.exposure)),]
add(mr(dm,method_list=SCEN),"Complete alleles",paste0("n=",nrow(dm)))

press<-try(mr_presso(BetaOutcome="beta.outcome",BetaExposure="beta.exposure",
  SdOutcome="se.outcome",SdExposure="se.exposure",data=as.data.frame(d2),
  OUTLIERtest=TRUE,DISTORTIONtest=TRUE,NbDistribution=1000,SignifThreshold=0.05),silent=TRUE)
presso_p<-NA;po<-character(0)
if(!inherits(press,"try-error")){
  g<-press[["MR-PRESSO results"]];gn<-grep("Global",names(g),value=TRUE)[1]
  presso_p<-suppressWarnings(as.numeric(g[[gn]][["Pvalue"]]))
  dn2<-grep("Distortion",names(g),value=TRUE)
  if(length(dn2)){idx<-g[[dn2[1]]][["outliers indices"]]
    if(!is.null(idx)&&length(idx)){idx<-as.integer(idx);idx<-idx[idx>0&idx<=nrow(d2)];po<-d2$SNP[idx]}}
  say("MR-PRESSO p=",signif(presso_p,4)," outliers=",if(length(po))paste(po,collapse=", ") else "none")
  if(length(po)) add(mr(d2[!d2$SNP %in% po,],method_list=SCEN),"Exclude PRESSO outliers",paste0("removed ",length(po)))
} else say("MR-PRESSO failed: ",attr(press,"condition")$message)

rad_out<-character(0)
rad<-try({ri<-format_radial(BXG=d2$beta.exposure,BYG=d2$beta.outcome,
  seBXG=d2$se.exposure,seBYG=d2$se.outcome,RSID=d2$SNP)
  ivw_radial(ri,alpha=0.05,weights=3,summary=FALSE)},silent=TRUE)
if(!inherits(rad,"try-error")){
  ro<-try(as.character(rad$outliers$RSID),silent=TRUE)
  if(!inherits(ro,"try-error")) rad_out<-ro[!is.na(ro)]
  say("Radial outliers=",if(length(rad_out))paste(rad_out,collapse=", ") else "none")
  if(length(rad_out)&&length(rad_out)<nrow(d2)/2)
    add(mr(d2[!d2$SNP %in% rad_out,],method_list=SCEN),"Exclude radial outliers",paste0("removed ",length(rad_out)))
}
st<-rbindlist(sens,fill=TRUE);fwrite(st,file.path(BASE,"Table3_sensitivity.csv"))
si<-st[method=="Inverse variance weighted",]
fwrite(si,file.path(BASE,"Table3b_sensitivity_IVW.csv"))
print(si[,.(analysis,nsnp,OR=round(OR,4),lo=round(OR_lo,4),hi=round(OR_hi,4),p=signif(pval,4))])

steiger<-try({
  dd<-d2
  dd$r.exposure<-get_r_from_lor(dd$beta.exposure,dd$eaf.exposure,dd$ncases.exposure,dd$ncontrols.exposure,prevalence=0.10)
  dd$r.outcome<-get_r_from_lor(dd$beta.outcome,dd$eaf.outcome,NCASE,NCTRL,prevalence=PREV_OUT)
  directionality_test(dd)},silent=TRUE)
or_grid<-c(1.1,1.2,1.3,1.4,1.5,1.6,1.8,2.0,2.5,3.0,4.0)
pw<-sapply(or_grid,function(x)1-pchisq(qchisq(0.95,1),df=1,ncp=(log(x)/ivw$se)^2))
mde<-exp((qnorm(0.975)+qnorm(0.8))*ivw$se)
say("Power OR=1.5:",round(100*pw[5],1),"% | 80% power OR=",round(mde,3),
    if(!inherits(steiger,"try-error"))paste0(" | Steiger correct=",steiger$correct_causal_direction) else "")
fwrite(data.table(assumed_OR=or_grid,power=round(pw,4)),file.path(BASE,"Table8_power.csv"))

# save summary for report
summ<-list(n=nrow(d2),OR=exp(ivw$b),lo=exp(ivw$b-1.96*ivw$se),hi=exp(ivw$b+1.96*ivw$se),
  p=ivw$pval,Q=qi$Q,Q_df=qi$Q_df,Q_p=qi$Q_pval,I2=I2,egger_p=pl$pval,presso_p=presso_p,
  power15=pw[5],mde=mde,meanF=mean(d2$F_stat),minF=min(d2$F_stat),
  pal=sum(d2$palindromic),maxdEAF=max(abs(d2$eaf_diff),na.rm=TRUE),
  wald=mean(sign(d2$wald_ratio)==sign(ivw$b)),
  steiger=if(!inherits(steiger,"try-error"))steiger$correct_causal_direction else NA,
  loo_min=min(loo$b),loo_max=max(loo$b),loo_any_p05=any(loo$p>0.05))
fwrite(as.data.table(as.list(summ)),file.path(BASE,"summary_metrics.csv"))
say("=== DONE ===")
