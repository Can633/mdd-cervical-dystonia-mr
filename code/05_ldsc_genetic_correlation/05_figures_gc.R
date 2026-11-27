# Figures for LDSC genetic-correlation results (base graphics, no extra deps)
OUT <- "D:/M/mdd+st/MR_analysis/final/genetic_correlation"
d <- read.csv(file.path(OUT, "ldsc_results.csv"), stringsAsFactors = FALSE, check.names = FALSE)
names(d)[1] <- "id"   # strip possible UTF-8 BOM from the first header

grab <- function(file, pat, last = FALSE) {
  ln <- readLines(file.path(OUT, file), warn = FALSE)
  hit <- grep(pat, ln, value = TRUE)
  if (!length(hit)) return(NA_real_)
  h <- if (last) hit[length(hit)] else hit[1]
  m <- regmatches(h, regexec(pat, h))[[1]]
  as.numeric(m[2])
}
i_cd     <- grab("h2_cd.log",  "Intercept: ([0-9.]+)")
i_cd_se  <- grab("h2_cd.log",  "Intercept: [0-9.]+ \\(([0-9.]+)\\)")
i_mdd    <- grab("h2_mdd.log", "Intercept: ([0-9.]+)")
i_mdd_se <- grab("h2_mdd.log", "Intercept: [0-9.]+ \\(([0-9.]+)\\)")
gci  <- grab("rg_cd_mdd.log", "Intercept: ([0-9.-]+) \\([0-9.]+\\)", last = TRUE)
gcs  <- grab("rg_cd_mdd.log", "Intercept: [0-9.-]+ \\(([0-9.]+)\\)", last = TRUE)

get <- function(ids, col) d[[col]][d$id %in% ids]

draw_fig1 <- function() {
par(mfrow = c(1, 2), mar = c(5.2, 6.6, 3.4, 1.2), cex.lab = 1.05)

# ---- Panel A: SNP heritability ----
ids <- c("h2_cd_single", "h2_mdd_single")
est <- get(ids, "estimate"); se <- get(ids, "se")
lo <- est - 1.96 * se; hi <- est + 1.96 * se
plot(est, 1:2, xlim = c(0, max(hi) * 1.85), ylim = c(0.55, 2.45),
     type = "n", axes = FALSE, xlab = "SNP heritability (observed scale)",
     ylab = "", main = "A  SNP heritability (single-trait LDSC)")
axis(1); axis(2, at = 1:2, labels = c("Spasmodic\ntorticollis", "MDD"), las = 1, cex.axis = .9)
abline(v = 0, lty = 3, col = "grey60")
segments(lo, 1:2, hi, 1:2, lwd = 3, col = "#1f4e79")
points(est, 1:2, pch = 18, cex = 2.2, col = "#c0392b")
text(hi, 1:2, labels = sprintf("  %.4f (SE %.4f)", est, se), pos = 4, cex = .82)
box()

# ---- Panel B: genetic correlation ----
rg <- get("rg", "estimate"); rlo <- get("rg", "ci95_lo"); rhi <- get("rg", "ci95_hi")
plot(rg, 1, xlim = c(-0.05, rhi * 1.35), ylim = c(0.5, 1.5),
     type = "n", axes = FALSE, xlab = "Genetic correlation rG", ylab = "",
     main = "B  Global genetic correlation (LDSC)")
axis(1); axis(2, at = 1, labels = "MDD - CD", las = 1, cex.axis = .9)
abline(v = 0, lty = 2, col = "grey40")
segments(rlo, 1, rhi, 1, lwd = 4, col = "#1f4e79")
points(rg, 1, pch = 18, cex = 2.6, col = "#c0392b")
text(rg, 1.22, labels = sprintf("rG = %.3f  [%.3f, %.3f]\nP = %.2e, Z = %.2f",
      rg, rlo, rhi, get("rg", "p"), get("rg", "z")), cex = .9)
box()
}

png(file.path(OUT, "Fig_GC1_h2_rg.png"), width = 1800, height = 820, res = 200)
draw_fig1(); dev.off()
pdf(file.path(OUT, "Fig_GC1_h2_rg.pdf"), width = 9, height = 4.1)
draw_fig1(); dev.off()

# ---- Diagnostics figure ----
draw_fig2 <- function() {
par(mfrow = c(1, 2), mar = c(5.2, 6.6, 3.4, 1.2), cex.lab = 1.05)

iv <- c(i_cd, i_mdd); is <- c(i_cd_se, i_mdd_se)
lo <- iv - 1.96 * is; hi <- iv + 1.96 * is
plot(iv, 1:2, xlim = c(0.96, 1.25), ylim = c(0.55, 2.45), type = "n", axes = FALSE,
     xlab = "LDSC intercept", ylab = "", main = "A  Univariate LDSC intercepts")
axis(1); axis(2, at = 1:2, labels = c("Spasmodic\ntorticollis", "MDD"), las = 1, cex.axis = .9)
abline(v = 1, lty = 2, col = "grey40")
segments(lo, 1:2, hi, 1:2, lwd = 3, col = "#1f4e79")
points(iv, 1:2, pch = 18, cex = 2.2, col = "#c0392b")
text(hi, 1:2, labels = sprintf("  %.4f (SE %.4f)", iv, is), pos = 4, cex = .82)
box()

glo <- gci - 1.96 * gcs; ghi <- gci + 1.96 * gcs
plot(gci, 1, xlim = c(min(glo, -0.005) - 0.003, max(ghi, 0.005) + 0.005), ylim = c(0.5, 1.5),
     type = "n", axes = FALSE, xlab = "Cross-trait LDSC intercept", ylab = "",
     main = "B  Cross-trait intercept")
axis(1); axis(2, at = 1, labels = "MDD - CD", las = 1, cex.axis = .9)
abline(v = 0, lty = 2, col = "grey40")
segments(glo, 1, ghi, 1, lwd = 4, col = "#1f4e79")
points(gci, 1, pch = 18, cex = 2.6, col = "#c0392b")
text(gci, 1.22, labels = sprintf("%.4f (SE %.4f)", gci, gcs), cex = .9)
box()
}

png(file.path(OUT, "Fig_GC2_intercepts.png"), width = 1800, height = 820, res = 200)
draw_fig2(); dev.off()
pdf(file.path(OUT, "Fig_GC2_intercepts.pdf"), width = 9, height = 4.1)
draw_fig2(); dev.off()

cat("Figures written: Fig_GC1_h2_rg, Fig_GC2_intercepts (png + pdf)\n")
