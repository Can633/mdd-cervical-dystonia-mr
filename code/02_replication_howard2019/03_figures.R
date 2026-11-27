Sys.setlocale("LC_CTYPE","Chinese (Simplified)_China.UTF-8")
suppressPackageStartupMessages({library(ggplot2);library(data.table)})
BASE<-"E:/MR_ieu-b-102"
d2<-readRDS(file.path(BASE,"primary_harmonised.rds"))
main<-fread(file.path(BASE,"Table2_main_MR.csv"))
ord<-c("Inverse variance weighted","Inverse variance weighted (fixed effects)","MR Egger",
       "Weighted median","Weighted mode","Simple mode")
main$method<-factor(main$method,levels=ord)
p1<-ggplot(main,aes(x=OR,y=method))+
  geom_vline(xintercept=1,linetype="dashed",color="grey40")+
  geom_errorbarh(aes(xmin=OR_lo,xmax=OR_hi),height=0.2,color="#2C3E50",linewidth=0.9)+
  geom_point(aes(color=method=="Inverse variance weighted"),size=3)+
  scale_x_log10("OR (95% CI)")+theme_bw(base_size=11)+
  scale_color_manual(values=c("TRUE"="#C0392B","FALSE"="#2C3E50"),guide="none")+
  labs(title="MDD (ieu-b-102) -> FinnGen torticollis: MR methods",subtitle="47 LD-independent instruments")
ggsave(file.path(BASE,"Fig1_method_forest.png"),p1,width=9,height=5,dpi=160)
ggsave(file.path(BASE,"Fig1_method_forest.pdf"),p1,width=9,height=5)

# scatter
p2<-ggplot(as.data.frame(d2),aes(x=beta.exposure,y=beta.outcome))+
  geom_point(size=2,color="#2980B9",alpha=0.8)+
  geom_errorbarh(aes(xmin=beta.exposure-1.96*se.exposure,xmax=beta.exposure+1.96*se.exposure),height=0,color="grey70",alpha=0.5)+
  geom_errorbar(aes(ymin=beta.outcome-1.96*se.outcome,ymax=beta.outcome+1.96*se.outcome),color="grey70",alpha=0.5)+
  geom_smooth(aes(weight=1/se.outcome^2),method="lm",se=TRUE,color="#C0392B")+
  geom_hline(yintercept=0,linetype="dashed",color="grey40")+
  labs(x="MDD beta (ieu-b-102)",y="Torticollis beta",title="MR scatter: MDD -> torticollis")+theme_bw(base_size=11)
ggsave(file.path(BASE,"Fig2_scatter.png"),p2,width=8,height=6,dpi=160)
ggsave(file.path(BASE,"Fig2_scatter.pdf"),p2,width=8,height=6)

si<-fread(file.path(BASE,"Table3b_sensitivity_IVW.csv"))
p3<-ggplot(si,aes(x=OR,y=seq_len(nrow(si))))+
  geom_vline(xintercept=1,linetype="dashed",color="grey40")+
  geom_errorbarh(aes(xmin=OR_lo,xmax=OR_hi),height=0.2,color="#16A085",linewidth=0.9)+
  geom_point(size=3,color="#16A085")+
  scale_y_continuous(breaks=seq_len(nrow(si)),labels=si$analysis)+
  scale_x_continuous("IVW OR (95% CI)")+theme_bw(base_size=11)+
  labs(title="IVW sensitivity analyses")
ggsave(file.path(BASE,"Fig3_sensitivity.png"),p3,width=9,height=4.5,dpi=160)
ggsave(file.path(BASE,"Fig3_sensitivity.pdf"),p3,width=9,height=4.5)
cat("DONE\n")
