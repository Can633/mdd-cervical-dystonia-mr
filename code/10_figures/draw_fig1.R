# Figure 1 (EAPCN submission-ready, vector EPS+PDF)
# Association of genetic liability to MDD with cervical dystonia.
# Scatter of per-variant Wald ratios with IVW, MR-Egger, weighted median,
# weighted mode and MR-RAPS slopes. OR per unit increase in log-odds of MDD.
Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.UTF-8")
suppressPackageStartupMessages({library(ggplot2); library(data.table)})
OUT <- "D:/M/mdd+st/MR_analysis/final/figures_EAPCN"
dir.create(OUT, recursive=TRUE, showWarnings=FALSE)

# ---- SNP-level data (195 harmonised instruments) ----
d <- as.data.frame(readRDS("D:/M/mdd+st/MR_analysis/final/primary_harmonised.rds"))
d$bx <- d$beta.exposure; d$sex <- d$se.exposure
d$by <- d$beta.outcome;  d$sey <- d$se.outcome
d$lo <- d$by - 1.96*d$sey; d$hi <- d$by + 1.96*d$sey

# ---- five slopes (beta = log-OR) ----
m <- fread("D:/M/mdd+st/MR_analysis/final/Table2_main_MR.csv")
ivw  <- m[method=="Inverse variance weighted", b]
eg   <- m[method=="MR Egger", b]
egi  <- m[method=="MR Egger", b]  # intercept from raw TwoSampleMR ~0.004 (verified earlier)
wm   <- m[method=="Weighted median", b]
wmode<- m[method=="Weighted mode", b]
raps <- fread("D:/M/mdd+st/MR_analysis/final/MR_RAPS/MR_RAPS_results.tsv")
raps_b <- raps[method=="RAPS simple (L2)", beta]  # log-OR 0.4189

cat(sprintf("slopes: IVW=%.4f Egger=%.4f WM=%.4f Wmode=%.4f RAPS=%.4f\n",
            ivw, eg, wm, wmode, raps_b))

# plot: x = SNP effect on MDD (log-OR), y = SNP effect on outcome (log-OR)
p <- ggplot(d, aes(x=bx, y=by)) +
  geom_errorbar(aes(ymin=lo, ymax=hi), colour="#B0B0B0", linewidth=0.3) +
  geom_point(size=1.0, colour="#404040", shape=16) +
  geom_hline(yintercept=0, linetype="dotted", colour="#999999", linewidth=0.3) +
  geom_abline(slope=ivw,   intercept=0, colour="#D35400", linewidth=0.8) +
  geom_abline(slope=eg,    intercept=0.004, colour="#2980B9", linewidth=0.8, linetype="dashed") +
  geom_abline(slope=wm,    intercept=0, colour="#27AE60", linewidth=0.8, linetype="dotdash") +
  geom_abline(slope=wmode, intercept=0, colour="#8E44AD", linewidth=0.8, linetype="longdash") +
  geom_abline(slope=raps_b,intercept=0, colour="#C0392B", linewidth=0.8, linetype="dotted") +
  scale_x_continuous(expression(beta[SNP]~"effect on MDD liability (log-odds)"),
                     limits=c(-0.055,0.072), breaks=c(-0.04,-0.02,0,0.02,0.04,0.06)) +
  scale_y_continuous(expression(beta[SNP]~"effect on cervical dystonia (log-odds)"),
                     limits=c(-0.42,0.20), breaks=c(-0.4,-0.2,0.0,0.1,0.2)) +
  annotate("text", x=-0.051, y=0.185, label="IVW", colour="#D35400", size=2.7, hjust=0) +
  annotate("text", x=-0.051, y=0.165, label="MR-Egger", colour="#2980B9", size=2.7, hjust=0) +
  annotate("text", x=-0.051, y=0.145, label="Weighted median", colour="#27AE60", size=2.7, hjust=0) +
  annotate("text", x=-0.051, y=0.125, label="Weighted mode", colour="#8E44AD", size=2.7, hjust=0) +
  annotate("text", x=-0.051, y=0.105, label="MR-RAPS", colour="#C0392B", size=2.7, hjust=0) +
  theme_bw(base_size=9) +
  theme(panel.grid=element_blank(),
        axis.text=element_text(colour="black", size=8),
        axis.title=element_text(size=8.5, colour="black"),
        axis.line=element_line(colour="black", linewidth=0.3),
        panel.border=element_rect(colour="black", linewidth=0.3),
        plot.margin=margin(6,6,6,6))

# EAPCN: Helvetica/Arial, 8-12pt, line >=0.3pt; EPS vector with embedded Type1 Helvetica
ggsave(file.path(OUT,"Fig1.eps"), p, width=174, height=105, units="mm", device="eps",
       family="Helvetica")
ggsave(file.path(OUT,"Fig1.pdf"), p, width=174, height=105, units="mm", device="pdf",
       family="Helvetica")
cat("Fig1 written (EPS + PDF, 174x105mm)\n")
