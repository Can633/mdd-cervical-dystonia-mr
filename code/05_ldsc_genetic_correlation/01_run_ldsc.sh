#!/bin/bash
# Independent reproduction of LDSC: munge -> h2 (x2) -> rg
# Inputs (already on disk, hg19-lifted):
#   D:/logo_run/cd_logo.txt   (spasmodic torticollis, FinnGen R13)
#   D:/logo_run/mdd_logo.txt  (MDD, PGC 2025 no23andMe EUR)
set -e

PY="C:/Users/chenx/AppData/Local/Qianwen/User Data/qwen-agent/resources/runtimes/python/3.14.6/python.exe"
LDSC="D:/Documents/WorkBuddy/MDD+CD/MR_MDD_ST/LDSC_LOGODetect/ldsc"
REF="D:/logo_run/ref/ldsc"
OUT="D:/M/mdd+st/MR_analysis/final/genetic_correlation"
export PYTHONIOENCODING=utf-8
export PYTHONWARNINGS=ignore

mkdir -p "$OUT"
cd "$OUT"

echo "[1/5] munge CD (N=500186)"
"$PY" "$LDSC/munge_sumstats.py" \
  --sumstats "D:/logo_run/cd_logo.txt" --N 500186.0 \
  --out "$OUT/cd" --merge-alleles "$REF/w_hm3.snplist" \
  --snp SNP --a1 A1 --a2 A2 --p P --signed-sumstats BETA,0 \
  > "$OUT/munge_cd.log" 2>&1

echo "[2/5] munge MDD (N=1330249)"
"$PY" "$LDSC/munge_sumstats.py" \
  --sumstats "D:/logo_run/mdd_logo.txt" --N 1330249.0 \
  --out "$OUT/mdd" --merge-alleles "$REF/w_hm3.snplist" \
  --snp SNP --a1 A1 --a2 A2 --p P --signed-sumstats BETA,0 \
  > "$OUT/munge_mdd.log" 2>&1

echo "[3/5] h2 CD"
"$PY" "$LDSC/ldsc.py" --h2 "$OUT/cd.sumstats.gz" \
  --ref-ld-chr "$REF/EUR_w_ld_chr/" --w-ld-chr "$REF/EUR_w_ld_chr/" \
  --out "$OUT/h2_cd" > "$OUT/h2_cd.log" 2>&1

echo "[4/5] h2 MDD"
"$PY" "$LDSC/ldsc.py" --h2 "$OUT/mdd.sumstats.gz" \
  --ref-ld-chr "$REF/EUR_w_ld_chr/" --w-ld-chr "$REF/EUR_w_ld_chr/" \
  --out "$OUT/h2_mdd" > "$OUT/h2_mdd.log" 2>&1

echo "[5/5] genetic correlation CD,MDD"
"$PY" "$LDSC/ldsc.py" --rg "$OUT/cd.sumstats.gz,$OUT/mdd.sumstats.gz" \
  --ref-ld-chr "$REF/EUR_w_ld_chr/" --w-ld-chr "$REF/EUR_w_ld_chr/" \
  --out "$OUT/rg_cd_mdd" > "$OUT/rg_cd_mdd.log" 2>&1

echo "=== DONE ==="
grep -E "Total Observed scale h2|Intercept:|Genetic Correlation:|Z-score:|^P:|Total Observed scale gencov|Lambda GC" \
  "$OUT/h2_cd.log" "$OUT/h2_mdd.log" "$OUT/rg_cd_mdd.log"
