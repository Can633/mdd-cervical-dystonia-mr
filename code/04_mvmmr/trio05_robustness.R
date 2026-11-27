# Stepwise + LOO robustness for trio MVMR
Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.UTF-8")
suppressPackageStartupMessages({library(TwoSampleMR); library(data.table)})
set.seed(20261125)
OUT<-"E:/MVMR"; MDIR<-file.path(OUT,"trio_models"); RDIR<-file.path(OUT,"trio_results")

mvmr_sub <- function(mv, expos){
  mv2<-mv
  mv2$exposure_beta<-mv$exposure_beta[,expos,drop=FALSE]
  mv2$exposure_se<-mv$exposure_se[,expos,drop=FALSE]
  mv2$exposure_pval<-mv$exposure_pval[,expos,drop=FALSE]
  mv2$exposure_outcome_cov<-NULL
  as.data.table(mv_multiple(mv2)$result)
}

# main model stepwise
mv<-readRDS(file.path(MDIR,"mv_main.rds"))
steps<-list(
  "Univariable"="MDD",
  "+ insomnia"=c("MDD","insomnia"),
  "+ neuroticism"=c("MDD","neuroticism"),
  "+ pain(back)"=c("MDD","pain_back"),
  "+ insomnia+neuroticism"=c("MDD","insomnia","neuroticism"),
  "+ insomnia+pain"=c("MDD","insomnia","pain_back"),
  "+ neuroticism+pain"=c("MDD","neuroticism","pain_back"),
  "Full (all 3)"=c("MDD","insomnia","neuroticism","pain_back")
)
rows<-list()
for(nm in names(steps)){
  r<-tryCatch(mvmr_sub(mv,steps[[nm]]),error=function(e) NULL)
  if(!is.null(r)){ rr<-r[id.exposure=="MDD"]
    if(nrow(rr)>0) rows[[nm]]<-data.table(model=nm,b=rr$b,se=rr$se,OR=exp(rr$b),OR_lo=exp(rr$b-1.96*rr$se),OR_hi=exp(rr$b+1.96*rr$se),pval=rr$pval) }
}
step<-rbindlist(rows); fwrite(step,file.path(RDIR,"stepwise_main.tsv"),sep="\t")
print(step)

# LOO on main model (195 SNPs)
say<-function(...) cat(...)
snps<-rownames(mv$exposure_beta); loo<-list()
for(i in seq_along(snps)){
  keep<-setdiff(seq_along(snps),i); mv2<-mv
  mv2$exposure_beta<-mv$exposure_beta[keep,,drop=FALSE]
  mv2$exposure_se<-mv$exposure_se[keep,,drop=FALSE]
  mv2$exposure_pval<-mv$exposure_pval[keep,,drop=FALSE]
  mv2$outcome_beta<-mv$outcome_beta[keep]; mv2$outcome_se<-mv$outcome_se[keep]
  mv2$exposure_outcome_cov<-NULL
  r<-tryCatch(as.data.table(mv_multiple(mv2)$result),error=function(e) NULL)
  if(!is.null(r)){ rr<-r[id.exposure=="MDD"]
    if(nrow(rr)>0) loo[[snps[i]]]<-data.table(SNP=snps[i],b=rr$b,se=rr$se,pval=rr$pval) }
}
loo<-rbindlist(loo); fwrite(loo,file.path(RDIR,"loo_main.tsv"),sep="\t")
cat("LOO MDD beta range:",round(min(loo$b),4),"to",round(max(loo$b),4),
    "| median:",round(median(loo$b),4),"| frac positive:",round(mean(loo$b>0),3),
    "| frac p<0.05:",round(mean(loo$pval<0.05),3),"\n")
cat("DONE\n")
