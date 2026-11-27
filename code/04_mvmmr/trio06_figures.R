Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.UTF-8")
suppressPackageStartupMessages({library(ggplot2); library(data.table)})
OUT<-"E:/MVMR"; RDIR<-file.path(OUT,"trio_results")
main<-fread(file.path(RDIR,"main_all.tsv")); mdd<-main[id.exposure=="MDD"]
order_m<-c("main","pain_headache","pain_neck","ins_alt","neu_alt","both_alt")
mdd$model<-factor(mdd$model,levels=order_m)
p1<-ggplot(mdd,aes(x=OR,y=model))+
  geom_point(size=3,color="#C0392B")+
  geom_errorbarh(aes(xmin=OR_lo,xmax=OR_hi),height=0.2,color="#C0392B",linewidth=0.8)+
  geom_vline(xintercept=1,linetype="dashed",color="grey40")+
  scale_x_continuous("MDD direct effect OR (95% CI)")+theme_bw(base_size=11)+
  labs(title="MDD direct effect across 6 MVMR models",subtitle="MDD + insomnia + neuroticism + pain -> FinnGen torticollis")+
  theme(panel.grid.minor=element_blank())
ggsave(file.path(RDIR,"Fig1_model_forest.png"),p1,width=9,height=5,dpi=150)
ggsave(file.path(RDIR,"Fig1_model_forest.pdf"),p1,width=9,height=5)

step<-fread(file.path(RDIR,"stepwise_main.tsv")); step$model<-factor(step$model,levels=rev(step$model))
p2<-ggplot(step,aes(x=OR,y=model))+
  geom_point(size=3,color="#2C3E50")+
  geom_errorbarh(aes(xmin=OR_lo,xmax=OR_hi),height=0.2,color="#2C3E50",linewidth=0.8)+
  geom_vline(xintercept=1,linetype="dashed",color="grey40")+
  scale_x_continuous("MDD OR (95% CI)")+theme_bw(base_size=11)+
  labs(title="Stepwise covariate adjustment: MDD direct effect")
ggsave(file.path(RDIR,"Fig2_stepwise.png"),p2,width=9,height=5.5,dpi=150)
ggsave(file.path(RDIR,"Fig2_stepwise.pdf"),p2,width=9,height=5.5)

loo<-fread(file.path(RDIR,"loo_main.tsv"))
p3<-ggplot(loo,aes(x=seq_len(nrow(loo)),y=b))+
  geom_point(size=1,color="#27AE60",alpha=0.6)+
  geom_hline(yintercept=0,linetype="dashed",color="grey40")+
  labs(x="SNP (leave-one-out order)",y="MDD beta",title="Leave-one-out: MDD direct effect (main model)")+
  theme_bw(base_size=11)
ggsave(file.path(RDIR,"Fig3_loo.png"),p3,width=9,height=4.5,dpi=150)
ggsave(file.path(RDIR,"Fig3_loo.pdf"),p3,width=9,height=4.5)
cat("DONE\n")
