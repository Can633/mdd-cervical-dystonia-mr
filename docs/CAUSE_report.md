# CAUSE 与 conjFDR 分析报告 —— MDD 与痉挛性斜颈的因果 vs 共享结构

**分析日期**：2026-11-26　|　**工作目录**：`D:/M/mdd+st/MR_analysis/final/CAUSE_conjFDR/`
**问题**：MR/LDSC 提示 MDD 与斜颈相关（rG=0.275），但方向/因果性未定。CAUSE 区分"因果关系"与"共享多效因子"，conjFDR 检验共享位点。

---

## 1. 环境与数据（可复现关键）

### 1.1 CAUSE 安装（本机此前失败，本次修复）
- 失败原因不是 Smart App Control，而是 **TBB 链接错误**：源码 `using namespace tbb` + `parallel_for`，但 `Makevars.win` 被改为 `-DRCPP_PARALLEL_USE_TBB=0`，链接时找不到 TBB 符号。
- 修复：恢复 `Makevars.win.bak`（`=1` + `RcppParallel::RcppParallelLibs()`，含 `-ltbb -ltbbmalloc`），清理旧 `.o` 后本地源码安装成功（**cause v1.2.0.335**）。
- **loo 兼容**：CAUSE v1.2 与 loo 2.10.1 不兼容（`loo_compare` 行名/列变化，报 `non-numeric argument to binary operator`）。安装 **loo 2.5.1 到私有库** `CAUSE_conjFDR/Rlib`，分析时 `.libPaths()` 优先加载。两次失败的调试记录见 `results/cause_traceback.log`、`cause_run.log`。

### 1.2 输入数据
- 两个性状的 LDSC-munged sumstats（`genetic_correlation/{mdd,cd}.sumstats.gz`，HapMap3 合并、GRCh37）：Z 分数格式，`beta_hat=Z/√N`，`se=1/√N`（MDD N=1,330,249；CD N=500,186）。
- `gwas_merge` 按等位基因对齐后 **1,100,752 个共有 SNP**，rho=0.054（提示样本重叠低，符合 PGC vs FinnGen）。
- **LD clumping**：MDD p<0.001 的 36,130 个候选，按染色体 `ld_clump`（EUR，r²<0.2，10 Mb）得 **5,231 个 LD 独立 variants**（符合 CAUSE 官方"≥1000"建议）。早期用 63 个 GWS 工具的试跑结果（`cause_fit.RDS`）不可靠，已弃用。
- 注意：CD 结局 **无任何 SNP 达 p<5×10⁻⁸**（1,185 例），这是解释一切阴性结果的背景。

---

## 2. CAUSE 结果（5231 variants）

| 模型对比 | Δelpd | SE | z |
| :--- | :--- | :--- | :--- |
| null → sharing | −1.78 | 1.73 | −1.03 |
| null → causal | −2.74 | 2.84 | −0.96 |
| **sharing → causal** | **−0.96** | **1.17** | **−0.82** |

- **CAUSE 检验"causal 优于 sharing"的 p = 0.207，不显著**；z=−0.82 表示点估计上 causal 模型 elpd 反而更低（即共享模型拟合略优），但差异远未达显著。
- 后验参数：
  - **gamma（因果效应）= 0.02 (95% CrI 0–0.05)** — 区间下界贴 0，极弱，不构成可靠因果证据。
  - eta（共享因子）：sharing 模型 0.15 (0–0.46)，causal 模型 ≈0 — 数值不稳定（区间宽）。
  - q（多效位点比例）：sharing 0.10 (0.01–0.32)，causal 0.04 (0–0.25)。

**解读**：CAUSE 在本数据中**既不能确认因果关系，也没有强力支持共享模型**——三者（null/sharing/causal）elpd 差异均 |z|<1.1。这与项目既有结论（LCV 不支持部分遗传因果、MR 结局/工具集依赖、提示性定级）相容。

---

## 3. conjFDR 结果

### 3.1 条件富集（多基因重叠信号）
按 MDD p 值分层，观察 CD 的关联信号比例：

| MDD p 层 | SNP 数 | CD p<0.05 | CD p<0.001 |
| :--- | :--- | :--- | :--- |
| ≥0.1 | 837,423 | 5.47% | 0.113% |
| 0.01–0.1 | 175,559 | 5.77% | 0.139% |
| 1e-3–1e-2 | 51,640 | 6.05% | 0.159% |
| 1e-6–1e-3 | 30,495 | 6.37% | 0.203% |
| **<1e-6** | 5,635 | **8.18%** | 0.053%* |

- CD p<0.05 比例随 MDD 关联强度**单调上升**（5.47%→8.18%）——这是**多基因多效/共享架构的明确信号**，与 LDSC rG=0.275 一致。
- λGC：MDD p<1e-3 层中 CD p 的 λGC=1.20，非显著层 1.04——同样指向 MDD 关联位点富集 CD 信号。
- \*<1e-6 层 CD p<0.001 回落（0.053%）是稀疏计数波动（5635 个 SNP 中仅 3 个），不代表反向趋势。

### 3.2 正式 conjFDR
- 5,231 个 LD 独立 SNP 的 ccFDR（=max[cFDR(MDD|CD), cFDR(CD|MDD)]）计算完成。
- **无 SNP 达到 ccFDR<0.05**；最小 ccFDR=0.088（仅 2 个 <0.1，4 个 <0.2）。
- 原因明确：CD 结局无 GWS 位点，conjFDR 的 cFDR(CD|MDD) 分母条件无法产生足够小的经验 p。这是**功效限制，不是"已证明无共享位点"**。

---

## 4. 综合解读（事实/推断/不确定性）

### 事实
1. CAUSE（5231 LD 独立 variants）：causal vs sharing Δelpd z=−0.82，p=0.207，gamma 后验 0.02 (0–0.05)——因果模型不优于共享模型。
2. conjFDR：条件富集随 MDD 显著性单调上升（CD p<0.05 从 5.47% 到 8.18%），λGC 1.04→1.20；但无 SNP 达 ccFDR<0.05（最小 0.088）。
3. CD 结局 0 个 GWS 位点（1185 例），是多数阴性结果的共同背景。

### 推断（谨慎）
- **两个方法共同指向：MDD 与斜颈存在弥散的多基因共享/多效，但没有证据支持强因果效应**。CAUSE 的因果 gamma 极弱且模型比较不显著；conjFDR 的富集信号是群体水平的多效，而非可定位的单个共享位点。
- 与项目整体定级一致：结局/工具集依赖、提示性、不确证因果。

### 不确定性 / 局限（必须保留）
1. **结局功效极低**：CD 仅 1185 例、0 GWS 位点；CAUSE 的 elpd z 小、conjFDR 无位点，均受此限制。"未检出"≠"不存在"。
2. **rho 用固定 N 估计**（MDD 1.33M、CD 0.5M 均非逐 SNP），CAUSE 的 rho=0.054 是近似；真实样本重叠无法精确定量。
3. **CAUSE 的 loo 兼容补丁**：用 loo 2.5.1 私有库绕过 2.10.1 的 bug；统计实现未改，但需在方法里说明软件版本。
4. **conjFDR 要求两性状样本不重叠**：PGC（含 UKB）vs FinnGen 理论上独立，但无法完全排除。
5. **LD clumping 用 OpenGWAS EUR 面板**：与 FinnGen 的芬兰人群 LD 结构可能不完全匹配（与 LDSC 的面板错配是同一局限）。
6. CAUSE gamma 的 95% CrI 下界贴 0，对先验与 variant 集敏感；结论应表述为"不支持明确因果"，而非"证明无因果"。

---

## 5. 结论定级

- **定级：探索性、阴性（不支持明确因果），证据等级低—中**。
- 建议表述：*"CAUSE 分析未发现因果模型优于共享多效模型（Δelpd z=−0.82, p=0.21；gamma=0.02, 95% CrI 0–0.05）。conjFDR 显示随 MDD 关联强度增加，斜颈的关联信号单调富集（条件 λGC 1.04→1.20），提示多基因共享，但无位点达到 conjFDR<0.05。结合极低的结局功效（1185 例、0 个 GWS 位点），这些结果不支持 MDD 对痉挛性斜颈存在强因果效应，与整体提示性定级一致。"*

---

## 6. 文件清单与可复现

| 类别 | 文件 |
| :--- | :--- |
| 代码 | `code/01_prepare_cause_input.R`、`02_run_cause.R`（失败记录）、`02b_run_cause_compat.R`（63 SNP 试跑）、`02c_ldclump_cause.R`（**最终 CAUSE**）、`patch_loo_compat.R`（失败补丁）、`03_conjfdr.R`/`03b_conjfdr_fix.R`（conjFDR） |
| 数据 | `data/cause_merged.RDS`（110 万 SNP）、`cause_params.RDS`、`cause_top_vars.txt`（5231 LD 独立）、`Rlib/`（loo 2.5.1） |
| CAUSE 结果 | `results/cause_fit_ldclump.RDS`、`cause_elpd.csv`、`cause_summary.txt`、`cause_run3.log` |
| conjFDR 结果 | `results/conjfdr_snps.tsv`、`conjfdr_enrichment.tsv`、`conjfdr_lambda.tsv`、`Fig_conjfdr_qq.png/.pdf` |
| 依赖 | R 4.5.3 + cause 1.2.0.335 + loo 2.5.1（私有库）+ TwoSampleMR 生态 + OpenGWAS token |

**复现种子**：`set.seed(20261126)`。
