# MR-RAPS (Zhao et al. 2020) full analysis: MDD -> spasmodic torticollis
# 195 harmonised SNPs. Compares simple / overdispersed / robust (huber, tukey).
Sys.setlocale("LC_CTYPE","Chinese (Simplified)_China.UTF-8")
suppressPackageStartupMessages({library(mr.raps); library(data.table)})
BASE <- "D:/M/mdd+st/MR_analysis/final/MR_RAPS"
dir.create(BASE,showWarnings=FALSE,recursive=TRUE)

d <- as.data.frame(readRDS("D:/M/mdd+st/MR_analysis/final/primary_harmonised.rds"))
bx<-d$beta.exposure; sx<-d$se.exposure; by<-d$beta.outcome; sy<-d$se.outcome
cat("n SNPs:",length(bx),"\n")
set.seed(20261126)

# helper: convert result to OR / CI / p
fmt <- function(name, est, se, extra="") {
  z <- est/se; p <- 2*pnorm(-abs(z))
  data.table(method=name, beta=est, se=se,
             OR=exp(est), OR_lo=exp(est-1.96*se), OR_hi=exp(est+1.96*se),
             pval=p, note=extra)
}
res <- list()

# 1. mr.raps.all (runs simple + overdispersed)
r_all <- try(mr.raps.all(bx,by,sx,sy),silent=TRUE)
if(!inherits(r_all,"try-error")){
  cat("=== mr.raps.all ===\n"); print(r_all)
  # r_all is list of estimates; inspect
  cat("names:",paste(names(r_all),collapse=", "),"\n")
} else cat("mr.raps.all ERROR:",conditionMessage(attr(r_all,"condition")),"\n")

# 2. simple (L2, no overdispersion) — with diagnosis
r_simple <- try(mr.raps.simple(bx,by,sx,sy,diagnosis=TRUE),silent=TRUE)
if(!inherits(r_simple,"try-error")){
  cat("\n=== mr.raps.simple ===\n"); print(r_simple)
  est<-as.numeric(r_simple$beta.hat); se<-as.numeric(r_simple$beta.se)
  res[["RAPS simple"]] <- fmt("RAPS simple (L2)",est,se,"no overdispersion")
} else cat("simple ERROR:",conditionMessage(attr(r_simple,"condition")),"\n")

# 3. overdispersed
r_over <- try(mr.raps.overdispersed(bx,by,sx,sy,diagnosis=FALSE),silent=TRUE)
if(!inherits(r_over,"try-error")){
  cat("\n=== mr.raps.overdispersed ===\n"); print(r_over)
  est<-as.numeric(r_over$beta.hat); se<-as.numeric(r_over$beta.se)
  res[["RAPS overdispersed"]] <- fmt("RAPS overdispersed",est,se,"accounts for pleiotropy")
  cat("tau2 (overdispersion):",as.numeric(r_over$tau2),"\n")
} else cat("overdispersed ERROR:",conditionMessage(attr(r_over,"condition")),"\n")

# 4. robust loss functions (huber, tukey) via mr.raps main function
for(loss in c("huber","tukey")){
  r <- try(mr.raps(bx,by,sx,sy,over.dispersion=FALSE,loss.function=loss,
                   se.method="sandwich",diagnosis=FALSE,suppress.warning=TRUE),silent=TRUE)
  if(!inherits(r,"try-error")){
    cat(sprintf("\n=== mr.raps (%s) ===\n",loss)); print(r)
    est<-as.numeric(r$beta.hat); se<-as.numeric(r$beta.se)
    res[[paste0("RAPS ",loss)]] <- fmt(paste0("RAPS ",loss," (robust)"),est,se,"robust loss")
  } else cat(loss,"ERROR:",conditionMessage(attr(r,"condition")),"\n")
}

# 5. robust + overdispersed (final recommended in mr.raps paper)
for(loss in c("huber","tukey")){
  r <- try(mr.raps(bx,by,sx,sy,over.dispersion=TRUE,loss.function=loss,
                   se.method="sandwich",diagnosis=FALSE,suppress.warning=TRUE),silent=TRUE)
  if(!inherits(r,"try-error")){
    cat(sprintf("\n=== mr.raps overdisp (%s) ===\n",loss)); print(r)
    est<-as.numeric(r$beta.hat); se<-as.numeric(r$beta.se)
    res[[paste0("RAPS over-",loss)]] <- fmt(paste0("RAPS overdisp+",loss),est,se,"overdisp+robust")
  } else cat("over-",loss,"ERROR:",conditionMessage(attr(r,"condition")),"\n")
}

out <- rbindlist(res)
cat("\n=== SUMMARY TABLE ===\n"); print(out[,.(method,beta,se,OR,OR_lo,OR_hi,pval)])
fwrite(out,file.path(BASE,"MR_RAPS_results.tsv"),sep="\t")

# save diagnosis details
diag <- list(simple=r_simple,over=r_over,all=r_all)
saveRDS(diag,file.path(BASE,"MR_RAPS_diagnostics.rds"))
cat("DONE\n")
