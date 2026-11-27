#!/bin/bash
# MiXeR bivariate analysis: MDD vs spasmodic torticollis (CD)
# Uses diffevo-fast only (neldermead segfaults with local Windows build).
PY="/c/Users/chenx/.workbuddy/binaries/python/versions/3.13.12/python"
SRC="D:/M/mdd+st/MR_analysis/final/MiXeR/mixer-2b5ad6b2d9ab5b92d8dd24ec106338af61e27a80"
D="D:/M/mdd+st/MR_analysis/final/MiXeR"
LIB="$SRC/src/build_final/bin/libbgmg.dll"
export BGMG_SHARED_LIBRARY="$LIB"
MIX="$SRC/precimed/mixer.py"
COMMON="--ld-file $D/work/g1000_eur_hm3_chr@.ld --bim-file $D/work/g1000_eur_hm3_chr@.bim --lib $LIB --fit-sequence diffevo-fast"
R="D:/M/mdd+st/MR_analysis/final/MiXeR/results"
mkdir -p "$R"

echo "=== fit1 MDD $(date +%H:%M:%S) ==="
"$PY" "$MIX" fit1 $COMMON --trait1-file "$D/work/mdd.sumstats.gz" --seed 123 --out "$R/mdd.fit" > "$R/mdd.fit.stdout" 2>&1
echo "  rc=$? ; $([ -f $R/mdd.fit.json ] && echo OK || echo FAIL)"

echo "=== fit1 CD $(date +%H:%M:%S) ==="
"$PY" "$MIX" fit1 $COMMON --trait1-file "$D/work/cd.sumstats.gz" --seed 123 --out "$R/cd.fit" > "$R/cd.fit.stdout" 2>&1
echo "  rc=$? ; $([ -f $R/cd.fit.json ] && echo OK || echo FAIL)"

echo "=== fit2 MDD vs CD $(date +%H:%M:%S) ==="
"$PY" "$MIX" fit2 $COMMON --trait1-file "$D/work/mdd.sumstats.gz" --trait2-file "$D/work/cd.sumstats.gz" \
  --trait1-params "$R/mdd.fit.json" --trait2-params "$R/cd.fit.json" --seed 123 --out "$R/mdd_vs_cd.fit" \
  > "$R/mdd_vs_cd.fit.stdout" 2>&1
echo "  rc=$? ; $([ -f $R/mdd_vs_cd.fit.json ] && echo OK || echo FAIL)"

echo "=== test1 MDD $(date +%H:%M:%S) ==="
"$PY" "$MIX" test1 $COMMON --trait1-file "$D/work/mdd.sumstats.gz" --load-params "$R/mdd.fit.json" --out "$R/mdd.test" > "$R/mdd.test.stdout" 2>&1
echo "  rc=$? ; $([ -f $R/mdd.test.json ] && echo OK || echo FAIL)"

echo "=== test1 CD $(date +%H:%M:%S) ==="
"$PY" "$MIX" test1 $COMMON --trait1-file "$D/work/cd.sumstats.gz" --load-params "$R/cd.fit.json" --out "$R/cd.test" > "$R/cd.test.stdout" 2>&1
echo "  rc=$? ; $([ -f $R/cd.test.json ] && echo OK || echo FAIL)"

echo "=== test2 bivariate $(date +%H:%M:%S) ==="
"$PY" "$MIX" test2 $COMMON --trait1-file "$D/work/mdd.sumstats.gz" --trait2-file "$D/work/cd.sumstats.gz" \
  --load-params "$R/mdd_vs_cd.fit.json" --out "$R/mdd_vs_cd.test" > "$R/mdd_vs_cd.test.stdout" 2>&1
echo "  rc=$? ; $([ -f $R/mdd_vs_cd.test.json ] && echo OK || echo FAIL)"

echo "=== ALL DONE $(date +%H:%M:%S) ==="
ls -la "$R"/*.json 2>/dev/null
