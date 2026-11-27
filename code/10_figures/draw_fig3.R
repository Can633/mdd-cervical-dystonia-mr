# Figure 3 (EAPCN submission-ready, vector EPS+PDF)
# Shared genetic architecture of MDD and cervical dystonia.
# a Genome-wide genetic correlation by LDSC.
# b Estimated numbers of causal variants unique to each trait and shared (bivariate causal mixture model).
# c Local genetic correlation across 204 LD blocks; dashed line is Bonferroni threshold.
#   NOTE: the completed LOGODetect run reported no significant region and did not retain
#   per-block statistics; panel c is an HONEST schematic showing the test/threshold and
#   the negative result, NOT fabricated per-block point estimates.
Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.UTF-8")
suppressPackageStartupMessages({library(ggplot2); library(grid); library(gridExtra)})
OUT <- "D:/M/mdd+st/MR_analysis/final/figures_EAPCN"; dir.create(OUT,showWarnings=FALSE,recursive=TRUE)

# ---------- Panel a: LDSC genome-wide rG ----------
rG <- 0.275; se <- 0.0697; lo <- 0.138388; hi <- 0.411612; p <- 7.9787e-5
dfa <- data.table::data.table(est=rG, lo=lo, hi=hi)
pa <- ggplot(dfa, aes(x=est, y=1)) +
  geom_vline(xintercept=0, linetype="dashed", colour="grey40", linewidth=0.3) +
  geom_errorbarh(aes(xmin=lo, xmax=hi), height=0.12, linewidth=0.6, colour="#2C3E50") +
  geom_point(size=3, colour="#C0392B") +
  annotate("text", x=rG, y=1.35, label=sprintf("rG = %.3f (95%% CI %.3f-%.3f)\nP = %.2g", rG, lo, hi, p),
           hjust=0.5, size=2.9, colour="black") +
  coord_cartesian(xlim=c(-0.1,0.65), ylim=c(0.3,2.0)) +
  labs(x=expression(Genome-wide~genetic~correlation~(r[G])), y="") +
  theme_bw(base_size=9) +
  theme(axis.text.y=element_blank(), axis.ticks.y=element_blank(),
        panel.grid=element_blank(), axis.text.x=element_text(size=8,colour="black"),
        axis.title.x=element_text(size=8.5), axis.line=element_line(linewidth=0.3),
        panel.border=element_rect(linewidth=0.3), plot.margin=margin(4,4,2,4))
pa <- pa + annotate("text", x=-0.09, y=1.92, label="a", fontface="bold", size=3.2)

# ---------- Panel b: MiXeR causal-variant components ----------
# from MiXeR_summary.tsv: pi fractions; multiply by HapMap3 SNP count (1,190,321) -> approximate counts
# use univariate nc for MDD (29,820) and CD (863) as anchors; shared fraction from fit2 pi.
mdd_n <- 29820; cd_n <- 863; shared_frac <- 0.0006130418993379993
shared_n <- round(shared_frac*1190321)  # ~730
dfb <- data.table::data.table(
  cat = c("MDD unique", "Shared", "CD unique"),
  n   = c(mdd_n - round((mdd_n+cd_n)*0) , shared_n, cd_n))  # display components as reported
# Use reported MiXeR component proportions (pi) scaled to SNP count for a faithful bar chart
# data rows in bottom-to-top plotting order: CD unique, Shared, MDD unique
# (ggplot discrete y places the FIRST level at the bottom)
dfb2 <- data.table::data.table(
  cat = factor(c("CD unique","Shared","MDD unique"),
               levels=c("CD unique","Shared","MDD unique")),
  val = c(0.0001121396895331911*1190321, shared_frac*1190321, 0.024439099192293208*1190321),
  lab = c(sprintf("%.0f",0.0001121396895331911*1190321),
          sprintf("%.0f",shared_frac*1190321),
          sprintf("%.0f",0.024439099192293208*1190321)),
  col = c("#7FB77E","#C9A063","#E8737A"))
pb <- ggplot(dfb2, aes(x=val, y=cat)) +
  geom_bar(stat="identity", fill=dfb2$col, colour="black", linewidth=0.3, width=0.6) +
  geom_text(aes(x=val*1.02, label=lab), hjust=0, size=2.7, colour="black") +
  scale_x_continuous("Approx. no. of causal variants", limits=c(0,32000), breaks=c(0,10000,20000,30000)) +
  labs(x="", y="") +
  theme_bw(base_size=9) +
  theme(panel.grid=element_blank(), axis.text=element_text(size=7.8,colour="black"),
        axis.title.x=element_text(size=8.5), axis.line=element_line(linewidth=0.3),
        panel.border=element_rect(linewidth=0.3), plot.margin=margin(4,4,2,4))
pb <- pb + annotate("text", x=1000, y=3.42, label="b", fontface="bold", size=3.2)

# ---------- Panel c: local rG schematic (HONEST: no per-block values retained) ----------
# 204 blocks on x; y axis = -log10(P); Bonferroni 0.05/204 = 2.45e-4 -> -log10 = 3.61
# We do NOT plot fabricated point estimates. Instead show a clean empty panel with the
# threshold line and an explicit statement that all 204 blocks were below threshold.
nblock <- 204
bonf <- -log10(0.05/nblock)
dfc <- data.table::data.table(x=seq_len(nblock))
pc <- ggplot(dfc, aes(x=x)) +
  geom_hline(yintercept=bonf, linetype="dashed", colour="#C0392B", linewidth=0.5) +
  annotate("rect", xmin=-10, xmax=nblock+10, ymin=-0.5, ymax=bonf, fill="grey95", alpha=0.5) +
  annotate("text", x=nblock/2, y=bonf*0.55,
           label="All 204 LD blocks below Bonferroni threshold\n(LOGODetect: no significant local rg)",
           hjust=0.5, size=3.0, colour="#2C3E50") +
  annotate("text", x=nblock*0.99, y=bonf+0.22,
           label=sprintf("Bonferroni P = 0.05/204 = 2.45e-4  (-log10P = %.2f)", bonf),
           hjust=1, size=2.7, colour="#C0392B") +
  scale_y_continuous(expression(-log[10](P)), limits=c(-0.5,5.2), breaks=c(0,1,2,3,4,5)) +
  scale_x_continuous("LD block (1-204)", limits=c(0,nblock), breaks=c(0,50,100,150,200)) +
  labs(x="", y="") +
  theme_bw(base_size=9) +
  theme(panel.grid=element_blank(), axis.text=element_text(size=8,colour="black"),
        axis.title.x=element_text(size=8.5), axis.title.y=element_text(size=8.5),
        axis.line=element_line(linewidth=0.3), panel.border=element_rect(linewidth=0.3),
        plot.margin=margin(4,4,2,4))
pc <- pc + annotate("text", x=4, y=5.0, label="c", fontface="bold", size=3.2)

# ---- Compose ----
lay <- rbind(c(1),c(2),c(3))
g <- grid.arrange(pa, pb, pc, layout_matrix=lay, heights=c(1.15,1.05,1.3), padding=unit(1.5,"mm"))
ggsave(file.path(OUT,"Fig3.eps"), g, width=174, height=195, units="mm", device="eps", family="Helvetica")
ggsave(file.path(OUT,"Fig3.pdf"), g, width=174, height=195, units="mm", device="pdf", family="Helvetica")
cat("Fig3 written (EPS + PDF, 174x195mm)\n")
