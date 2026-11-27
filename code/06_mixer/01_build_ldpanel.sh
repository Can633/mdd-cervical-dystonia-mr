#!/bin/bash
# Build MiXeR HapMap3 LD panel: plink2 extract + mixer.py ld, 22 chromosomes.
PY="/c/Users/chenx/.workbuddy/binaries/python/versions/3.13.12/python"
PLINK="D:/GWAS/Migraine/tools/plink2.exe"
SRC="D:/M/mdd+st/MR_analysis/final/MiXeR/mixer-2b5ad6b2d9ab5b92d8dd24ec106338af61e27a80"
REF="D:/M/mdd+st/MR_analysis/final/SLDSC/data/1000G_EUR_Phase3_plink"
HM3="D:/logo_run/ref/ldsc/w_hm3.snplist"
D="D:/M/mdd+st/MR_analysis/final/MiXeR"
LIB="$SRC/src/build_final/bin/libbgmg.dll"
export BGMG_SHARED_LIBRARY="$LIB"
mkdir -p "$D/work"

for ch in $(seq 1 22); do
  bim="$D/work/g1000_eur_hm3_chr${ch}.bim"
  ld="$D/work/g1000_eur_hm3_chr${ch}.ld"
  if [ -f "$ld" ] && [ -f "$bim" ]; then echo "skip chr$ch"; continue; fi
  echo "=== chr$ch plink $(date +%H:%M:%S) ==="
  "$PLINK" --bfile "$REF/1000G.EUR.QC.${ch}" --extract "$HM3" --make-bed \
    --out "$D/work/g1000_eur_hm3_chr${ch}" > "$D/work/plink_${ch}.log" 2>&1
  echo "=== chr$ch ld $(date +%H:%M:%S) ==="
  "$PY" "$SRC/precimed/mixer.py" ld \
    --bfile "$D/work/g1000_eur_hm3_chr${ch}" --r2min 0.05 --ldscore-r2min 0.01 \
    --ld-window-kb 10000 --out "$ld" --lib "$LIB" > "$D/work/ld_${ch}.log" 2>&1
  rc=$?
  if [ $rc -ne 0 ]; then echo "  FAIL ld chr$ch rc=$rc"; else echo "  OK chr$ch ($(wc -l < $bim) SNPs)"; fi
done
echo "=== ALL DONE $(date +%H:%M:%S) ==="
echo "LD files: $(ls $D/work/*.ld 2>/dev/null | wc -l)/22"
