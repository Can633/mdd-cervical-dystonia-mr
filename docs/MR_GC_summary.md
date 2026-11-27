# LDSC 全局遗传相关 + LOGODetect 局部遗传：结果摘要

**性状**：MDD（PGC 2025, no23andMe, EUR）× 痉挛性斜颈（FinnGen R13 `G6_SPASMODIC_TORTICOLLIS`）
**日期**：2026-11-08　|　**输出**：`D:/M/mdd+st/MR_analysis/final/genetic_correlation/`

## 1. 本次实际执行

- **LDSC 完整独立复现**：`munge_sumstats.py`（CD N=500,186；MDD N=1,330,249；`--merge-alleles w_hm3.snplist`）→ `--h2` ×2 → `--rg`；参考 `EUR_w_ld_chr`。耗时约 1 分 23 秒，与本机既有结果逐项一致。
- **LOGODetect 验证性重跑**：chr22 的 4 个区块、同样 5,000 次 Monte Carlo/区块、4 核，耗时 6 分 0 秒，正常结束（`Stopping cluster`），输出 `No significant region is identified.`。
- **全基因组 204 区块的 LOGODetect 结果沿用 2026-11-05 的完整运行**（4 核、3 h 12 min、204 区块、5,000 MC/区块、阈值 0.05/204 = 2.45×10⁻⁴），已核验流程完整（`full_run3.log` 含 `Stopping cluster`、无崩溃、结果由程序末段写出）。**本次未重复该 3 小时级计算**；命令 `bash 02_logodetect_run.sh full all 7` 可供日后重跑。

## 2. LDSC 结果（观测尺度，observed scale）

| 量 | 估计 | SE | 95% CI / 检验 |
|---|---|---|---|
| **全局遗传相关 rG** | **0.275** | 0.0697 | **[0.138, 0.412]，Z=3.945，P=7.98×10⁻⁵** |
| 遗传协方差 | 0.0032 | 0.0007 | — |
| 跨性状截距 | 0.0071 | 0.0060 | [−0.0047, 0.0189]，不显著异于 0 |
| h² 斜颈（单性状 `--h2`） | 0.0032 | 0.0009 | Z = 3.56 |
| h² MDD（单性状 `--h2`） | 0.0429 | 0.0013 | Z = 33.00 |
| h² 斜颈（`--rg` 联合输出） | 0.0029 | 0.0009 | 与单性状口径略有差异 |
| h² MDD（`--rg` 联合输出） | 0.0446 | 0.0015 | 与单性状口径略有差异 |

- 诊断：λGC 1.0466 / 1.8525；单性状截距 1.0148 (SE 0.0068) / 1.0773 (SE 0.0129)；`--rg` 中 1,094,432 个有效 SNP。
- MDD 截距略高于 1 符合高度多基因性状；跨性状截距不提示明显样本重叠或共同分层（**不等于已排除**）。

## 3. LOGODetect 结果

- 全基因组 **204 个分区均未达到多重检验校正后的显著性**；结论为"未检出"，不能写成"不存在局部共享"。
- 本次 chr22 验证重跑（4 区块、5,000 MC）同样未检出显著区段，确认工具链与阴性方向一致。注意其校正基数为 4，不能与全基因组阈值混用。

## 4. 关键解读（推断，非事实）

1. **全局 rG 显著为正，与 MR 的 IVW OR>1 方向相容**，但同时构成对因果唯一性的实质性挑战：共享的多基因架构可通过弥散型水平多效性产生同方向的 IVW 估计。结合稳健 MR 方法不显著，整体证据仍应定级为**提示性**。
2. **局部阴性**不支持"少数大效应共享位点驱动 MR 估计"，更符合弥散型多基因重叠；但斜颈端仅 1,185 例、观测尺度 h² 仅 0.0032，区域级功效很低，且 204 个分区中位约 14 Mb，区间内正负效应可能抵消。
3. **数值口径冲突（投稿前必须核对）**：本会话 MR 实跑为 195 SNP / IVW OR 1.505（1.100–2.060，P=0.0105）；本机另一工作区记录为 194 SNP / OR 1.553（1.140–2.115，P=0.0052）。两者工具变量/harmonise 流程不同，需统一 Methods/Results/图表。

## 5. 局限

- **参考面板错配**：结局为芬兰隔离人群，LD score 与 LOGODetect 均用 1000G EUR 面板；本机未找到 FinnGen `fin` LD score，**未做该敏感性分析**（最主要的局限）。
- 二分类性状使用**观测尺度**，未按患病率换算到 liability 尺度，与文献数值不可直接比较。
- h²(斜颈) Z = 3.56 < 4，遗传度估计与局部功效均弱；rG 的精度主要来自 MDD 端。
- 样本重叠无法从现有文件核实；跨性状截距仅为间接证据。
- 本次未重跑全基因组 LOGODetect（约 3 小时）；阴性结论来自既有完整运行 + 本次 chr22 验证。

## 6. 文件与复现

脚本：`01_run_ldsc.sh`、`02_logodetect_run.sh`、`03_parse_ldsc.py`、`04_prepare_logodetect.py`、`LOGODetect_local.R`（仅把 `python` 改为绝对路径，统计算法未改）、`05_figures_gc.R`、`06_build_report.py`。
结果：`MR_GC_report.html`（自包含中文报告，含 2 图 5 表）、`ldsc_summary.json`、`ldsc_results.csv`、`Fig_GC1_h2_rg.png/.pdf`、`Fig_GC2_intercepts.png/.pdf`、`cd.sumstats.gz`、`mdd.sumstats.gz`、全部 munge/h2/rg 日志、`logodetect_chr22b/run.log` 与 `LOGODetect_regions.txt`。

> LDSC 的 5 处 Windows/pandas3/bitarray3 补丁仅为兼容性修改，未改动任何统计算法。
