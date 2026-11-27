# Analyze all 6 trio MVMR models: main IVW, Egger, LASSO, univariable, instrument strength
Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.UTF-8")
suppressPackageStartupMessages({library(TwoSampleMR); library(data.table)})
set.seed(20261125)
OUT <- "E:/MVMR"; MDIR <- file.path(OUT,"trio_models"); RDIR <- file.path(OUT,"trio_results"); dir.create(RDIR, recursive=TRUE, showWarnings=FALSE)
MODELS <- c("main","pain_headache","pain_neck","ins_alt","neu_alt","both_alt")

fmt <- function(x){ d<-as.data.frame(x$result); d$OR<-exp(d$b); d$OR_lo<-exp(d$b-1.96*d$se); d$OR_hi<-exp(d$b+1.96*d$se); d }

main_all<-list(); egger_all<-list(); lasso_all<-list(); uni_all<-list(); f_all<-list(); corr_all<-list()
logf<-file.path(RDIR,"analysis_log.txt"); cat("",file=logf)
say<-function(...) { cat(...,"\n",sep=""); cat(...,"\n",sep="",file=logf,append=TRUE) }

for (m in MODELS) {
  say("\n===== MODEL:",m,"=====")
  mv <- readRDS(file.path(MDIR,paste0("mv_",m,".rds")))
  ns <- length(mv$outcome_beta); say("SNPs:",ns,"| exposures:",paste(colnames(mv$exposure_beta),collapse=", "))

  # main IVW
  main <- fmt(mv_multiple(mv)); main$model<-m
  main_all[[m]]<-main
  say("-- IVW --"); print(main[,c("id.exposure","b","se","OR","OR_lo","OR_hi","pval")])

  # Egger
  eg <- tryCatch({ e<-fmt(mv_multiple(mv,intercept=TRUE)); e$model<-m; e }, error=function(e) NULL)
  if(!is.null(eg)) egger_all[[m]]<-eg

  # LASSO
  sel <- tryCatch(mv_lasso_feature_selection(mv), error=function(e) NULL)
  if(!is.null(sel)) { lasso_all[[m]]<-data.table(model=m, selected=paste(sel[[1]],collapse="; ")); say("LASSO:",paste(sel[[1]],collapse=", ")) }

  # univariable MR on same SNPs
  for(ex in colnames(mv$exposure_beta)){
    ud<-data.table(SNP=rownames(mv$exposure_beta),id.exposure=ex,exposure=ex,
      beta.exposure=mv$exposure_beta[,ex],se.exposure=mv$exposure_se[,ex],
      effect_allele.exposure=rep("A",ns),other_allele.exposure=rep("T",ns),
      pval.exposure=mv$exposure_pval[,ex], beta.outcome=mv$outcome_beta,se.outcome=mv$outcome_se,
      eaf.outcome=NA_real_,effect_allele.outcome=rep("A",ns),other_allele.outcome=rep("T",ns),
      pval.outcome=NA_real_,outcome="Spasmodic torticollis",id.outcome="Torticollis",mr_keep=TRUE)
    r<-tryCatch(as.data.table(mr(ud,method_list=c("mr_ivw","mr_weighted_median","mr_egger_regression"))),error=function(e) NULL)
    if(!is.null(r)&&nrow(r)>0) uni_all[[paste(m,ex,sep="|")]]<-r[method=="Inverse variance weighted",.(model=m,exposure=ex,b,se,pval)]
  }

  # instrument strength F
  for(ex in colnames(mv$exposure_beta)){
    b<-mv$exposure_beta[,ex]; s<-mv$exposure_se[,ex]; F<-(b/s)^2
    f_all[[paste(m,ex,sep="|")]]<-data.table(model=m,exposure=ex,n=length(F),mean_F=mean(F),median_F=median(F),frac_F10=mean(F>10))
  }

  # exposure correlation (condition number)
  eb<-as.data.frame(mv$exposure_beta); cn<-tryCatch(kappa(eb,exact=TRUE),error=function(e) NA)
  corr_all[[m]]<-data.table(model=m,condition_number=cn)
}

fwrite(rbindlist(main_all),file.path(RDIR,"main_all.tsv"),sep="\t")
fwrite(rbindlist(egger_all),file.path(RDIR,"egger_all.tsv"),sep="\t")
fwrite(rbindlist(lasso_all),file.path(RDIR,"lasso_all.tsv"),sep="\t")
fwrite(rbindlist(uni_all),file.path(RDIR,"univariable_all.tsv"),sep="\t")
fwrite(rbindlist(f_all),file.path(RDIR,"instrument_strength.tsv"),sep="\t")
fwrite(rbindlist(corr_all),file.path(RDIR,"collinearity.tsv"),sep="\t")
say("\nDONE")
