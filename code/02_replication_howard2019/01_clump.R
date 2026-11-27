# LD clumping for ieu-b-102 GWS instruments, per-chromosome via OpenGWAS LD API
suppressPackageStartupMessages({library(data.table); library(ieugwasr)})
Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.UTF-8")
OUT <- "E:/MR_ieu-b-102"
tok <- "eyJhbGciOiJSUzI1NiIsImtpZCI6ImFwaS1qd3QiLCJ0eXAiOiJKV1QifQ.eyJpc3MiOiJhcGkub3Blbmd3YXMuaW8iLCJhdWQiOiJhcGkub3Blbmd3YXMuaW8iLCJzdWIiOiI5ODEzMzQ2ODZAcXEuY29tIiwiaWF0IjoxNzk1NTg3MTIyLCJleHAiOjE3OTY3OTY3MjJ9.QPaSV_vvlqxe8-5kOYXgybef-cvtnhwgVL13UBK9k4eRPIEKFn6NgDrhgsdnWJrrFFwE46YUhychthKepeDJkiTSB9y88Yzx_4ObN0dQqD7mfGu2WU35numwzT0t7Tw6F10PKf0LOd6fZhT8lFq9HMgTHTTROelJg0SRYu9Q7GjCP5lkMUncO09O7Xu38vcPlFqAZVbxpv2IZhXfRA_K-4YUjX0-ekU8a2ULQqZF9vdcVCIvXchY74p4m0BeV6b35TEvljwzJAVJAkmrAYq95W0vR2z1ppOG7DdjNpy4OdFxYl1w6Ztcvq6VHa1m40A7VrESRDcSIZyiW0mTNLzLeQ"
Sys.setenv(OPENGWAS_JWT = tok)
cat("JWT loaded (length", nchar(tok), ")\n")

d <- fread(file.path(OUT,"tmp/gws_clumpinput.tsv"))
cat("Input GWS variants:", nrow(d), "\n")
kept <- character(0); failed <- integer(0)
for (ch in sort(unique(as.integer(d$chr)))) {
  x <- d[as.integer(chr) == ch]
  inp <- data.frame(rsid = x$SNP, pval = x$pval, id = as.character(ch), stringsAsFactors = FALSE)
  r <- NULL
  for (a in 1:3) {
    r <- try(ld_clump(inp, clump_kb = 10000, clump_r2 = 0.001, clump_p = 0.99, pop = "EUR"), silent = TRUE)
    if (!inherits(r, "try-error")) break
    cat("  chr", ch, "attempt", a, "failed, retry\n"); Sys.sleep(5)
  }
  if (inherits(r,"try-error") || is.null(r)) { failed <- c(failed, ch); next }
  k <- unique(as.character(r$rsid)); kept <- c(kept, k)
  cat(sprintf("chr%-2d: %4d -> %3d kept\n", ch, nrow(x), length(k)))
}
if (length(failed)) stop("clumping failed: ", paste(failed,collapse=","))
kept <- unique(kept)
out <- d[SNP %in% kept]
out <- out[order(as.integer(chr), pos)]
fwrite(out, file.path(OUT,"instruments_gws.tsv"), sep="\t")
cat("TOTAL independent instruments:", nrow(out), "\n")
cat("DONE\n")
