#!/bin/bash
# LOGODetect run (verification or full genome) with explicit block subset.
# Usage: bash 02_logodetect_run.sh <tag> <chromosomes: comma list or "all"> <n_cores>
# Examples:
#   bash 02_logodetect_run.sh chr22 22 4          # 4 blocks, timing test
#   bash 02_logodetect_run.sh full  all 7         # all 204 blocks
set -e

TAG="${1:-chr22}"
CHRS="${2:-22}"
NCORES="${3:-4}"

R="C:/Program Files/R/R-4.5.3/bin/x64/Rscript.exe"
PYDIR="C:/Users/chenx/AppData/Local/Qianwen/User Data/qwen-agent/resources/runtimes/python/3.14.6"
BASE="D:/logo_run"
GC="D:/M/mdd+st/MR_analysis/final/genetic_correlation"
# Patched ldsc (bitarray optional) and patched LOGODetect.R (explicit python)
LDSC_DIR="D:/Documents/WorkBuddy/MDD+CD/MR_MDD_ST/LDSC_LOGODetect/ldsc"
RSCRIPT="$GC/LOGODetect_local.R"
OUT="$GC/logodetect_${TAG}"

export PATH="$PYDIR:$PATH"
export R_LIBS_USER="$BASE/Rlib"
export PYTHONIOENCODING=utf-8
export PYTHONWARNINGS=ignore

mkdir -p "$OUT"
if [ "$CHRS" = "all" ]; then
  cp "$BASE/block_partition.txt" "$OUT/block_${TAG}.txt"
else
  awk -v list="$CHRS" 'BEGIN{split(list,a,","); for(i in a) keep[a[i]]=1} NR==1 || ($1 in keep)' \
    "$BASE/block_partition.txt" > "$OUT/block_${TAG}.txt"
fi
NBLK=$(( $(wc -l < "$OUT/block_${TAG}.txt") - 1 ))
echo "TAG=$TAG chromosomes=$CHRS blocks=$NBLK cores=$NCORES"

cd "$BASE"
START=$(date +%s)
"$R" "$RSCRIPT" \
  --sumstats "$BASE/cd_logo.txt,$BASE/mdd_logo.txt" \
  --n_gwas "500186,1330249" \
  --ref_dir "$BASE/ref" \
  --pop "EUR" \
  --ldsc_dir "$LDSC_DIR" \
  --block_partition "$OUT/block_${TAG}.txt" \
  --out_dir "$OUT" \
  --n_cores "$NCORES" > "$OUT/run.log" 2>&1
END=$(date +%s)
echo "ELAPSED_SEC=$((END-START))"
echo "=== RESULT ==="
cat "$OUT/LOGODetect_regions.txt" 2>/dev/null || echo "NO RESULT FILE"
echo "=== LOG CHECK ==="
grep -E "Stopping cluster|No significant|Error|error|parallel execution" "$OUT/run.log" | tail -n 12 || true
