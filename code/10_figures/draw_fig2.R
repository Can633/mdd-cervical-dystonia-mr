# Figure 2 (EAPCN submission-ready, vector EPS+PDF)
# Multivariable and replication analyses.
# a Conditional estimates from the three-covariate multivariable model and pairwise covariate models.
# b Stepwise addition of covariates.
# c Replication in an independent MDD GWAS free of outcome overlap, with sensitivity analyses
#   excluding palindromic variants, variants with |dEAF|>0.10 and variants with nominal outcome association.
Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.UTF-8")
suppressPackageStartupMessages({library(ggplot2); library(data.table); library(grid); library(gridExtra)})
OUT <- "D:/M/mdd+st/MR_analysis/final/figures_EAPCN"; dir.create(OUT,showWarnings=FALSE,recursive=TRUE)

MAIN <- fread("E:/MVMR/trio_results/main_all.tsv")
STEP <- fread("E:/MVMR/trio_results/stepwise_main.tsv")

# ---------- Panel a: conditional estimates (MDD column) ----------
# three-covariate full model + pairwise models, all 195 SNP, same outcome
# Values from main_all.tsv (MDD column) and stepwise_main.tsv, all 195 SNP.
# Univariable from primary MR (Table2_main_MR.csv); pairwise from stepwise_main.tsv.
pa_labs <- c("Univariable",
             "MDD + insomnia + neuroticism + pain",
             "MDD + insomnia + neuroticism",
             "MDD + insomnia + pain",
             "MDD + neuroticism + pain")
ma2 <- data.table(
  lab = pa_labs,
  OR  = c(1.50546041476911, 1.6336056509159, 1.55376312594185, 1.63166506268439, 1.64771811572117),
  lo  = c(1.10026828539427, 1.15344961994594, 1.10252472224461, 1.15627219632961, 1.1648668300605),
  hi  = c(2.0598712973215,  2.31364021155031, 2.18968319061509, 2.30251223305029, 2.33071705607304),
  p   = c(0.0105482720747619, 0.00571046670500377, 0.0118155834073579, 0.00533054770750364, 0.00476475843897453))
ma2[, lab:=factor(lab, levels=rev(lab))]
pa <- ggplot(ma2, aes(x=OR, y=lab)) +
  geom_vline(xintercept=1, linetype="dashed", colour="grey40", linewidth=0.3) +
  geom_errorbarh(aes(xmin=lo, xmax=hi), height=0.18, linewidth=0.4, colour="#2C3E50") +
  geom_point(size=2, colour="#C0392B") +
  geom_text(aes(x=2.75, label=sprintf("P=%.3f", p)), hjust=0, size=2.6, colour="black") +
  scale_x_continuous("Conditional OR (95% CI) for MDD", limits=c(0.8,3.4), breaks=c(1,1.5,2,2.5,3)) +
  labs(x="", y="") +
  theme_bw(base_size=9) +
  theme(panel.grid=element_blank(), axis.text=element_text(size=7.6,colour="black"),
        axis.title.x=element_text(size=8), axis.line=element_line(linewidth=0.3),
        panel.border=element_rect(linewidth=0.3), plot.margin=margin(4,4,2,4))
pa <- pa + annotate("text", x=0.82, y=5.45, label="a", fontface="bold", size=3.2)

# ---------- Panel b: stepwise addition ----------
mb <- copy(STEP)
mb <- mb[, .(model, OR, OR_lo, OR_hi, pval)]
mb[, lab:=factor(model, levels=rev(model))]
pb <- ggplot(mb, aes(x=OR, y=lab)) +
  geom_vline(xintercept=1, linetype="dashed", colour="grey40", linewidth=0.3) +
  geom_errorbarh(aes(xmin=OR_lo, xmax=OR_hi), height=0.18, linewidth=0.4, colour="#2C3E50") +
  geom_point(size=2, colour="#2980B9") +
  geom_text(aes(x=2.75, label=sprintf("P=%.3f", pval)), hjust=0, size=2.6, colour="black") +
  scale_x_continuous("MDD OR (95% CI)", limits=c(0.8,3.4), breaks=c(1,1.5,2,2.5,3)) +
  labs(x="", y="") +
  theme_bw(base_size=9) +
  theme(panel.grid=element_blank(), axis.text=element_text(size=7.6,colour="black"),
        axis.title.x=element_text(size=8), axis.line=element_line(linewidth=0.3),
        panel.border=element_rect(linewidth=0.3), plot.margin=margin(4,4,2,4))
pb <- pb + annotate("text", x=0.82, y=nrow(mb)+0.45, label="b", fontface="bold", size=3.2)

# ---------- Panel c: replication (ieu-b-102 exposure) + sensitivities ----------
# values from E:/MR_ieu-b-102/Table3b_sensitivity_IVW.csv (SAME data as main text & Table 2)
# NOTE: previously this panel erroneously used the noUKBB dataset (OR 1.20, P=0.318);
# corrected to ieu-b-102 to match the manuscript.
mc <- data.table(
  lab = c("Replication (ieu-b-102, primary)",
          "Exclude palindromic variants",
          "Exclude |dEAF| > 0.10",
          "Exclude outcome-nominal SNPs"),
  OR  = c(1.92162936667315, 2.05617370538901, 2.21410521146504, 1.86638620629271),
  lo  = c(1.12668626546112, 1.1415295437152, 1.31864480245291, 1.15346196938967),
  hi  = c(3.27745135097513, 3.70367138547575, 3.71765154522096, 3.01994999703619),
  p   = c(0.0164894663089409, 0.0163560562346343, 0.00264605067414609, 0.0110387079676827))
mc[, lab:=factor(lab, levels=rev(lab))]
pc <- ggplot(mc, aes(x=OR, y=lab)) +
  geom_vline(xintercept=1, linetype="dashed", colour="grey40", linewidth=0.3) +
  geom_errorbarh(aes(xmin=lo, xmax=hi), height=0.18, linewidth=0.4, colour="#2C3E50") +
  geom_point(size=2, colour="#27AE60") +
  geom_text(aes(x=4.25, label=sprintf("P=%.3f", p)), hjust=0, size=2.6, colour="black") +
  scale_x_continuous("OR (95% CI) for MDD, independent exposure GWAS", limits=c(0.5,5.2), breaks=c(0.5,1,2,3,4,5)) +
  labs(x="", y="") +
  theme_bw(base_size=9) +
  theme(panel.grid=element_blank(), axis.text=element_text(size=7.6,colour="black"),
        axis.title.x=element_text(size=8), axis.line=element_line(linewidth=0.3),
        panel.border=element_rect(linewidth=0.3), plot.margin=margin(4,4,2,4))
pc <- pc + annotate("text", x=0.52, y=4.45, label="c", fontface="bold", size=3.2)

# ---- Compose 3 stacked panels ----
lay <- rbind(c(1),c(2),c(3))
g <- grid.arrange(pa, pb, pc, layout_matrix=lay, heights=c(1.05,1.75,1.0), padding=unit(1.5,"mm"))

ggsave <- ggplot2::ggsave
# EPS and PDF, Helvetica, EAPCN double-column width 174 mm, height <=234 mm
ggsave(file.path(OUT,"Fig2.eps"), g, width=174, height=200, units="mm", device="eps", family="Helvetica")
ggsave(file.path(OUT,"Fig2.pdf"), g, width=174, height=200, units="mm", device="pdf", family="Helvetica")
cat("Fig2 written (EPS + PDF, 174x200mm)\n")
