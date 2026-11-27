# 三协变量 MVMR 报告 —— 失眠 / 神经质 / 疼痛

## MDD → 痉挛性斜颈：校正失眠、神经质与疼痛后的直接效应（多疼痛表型 + 多数据源对比）

**分析日期**：2026-11-25　|　**工作目录**：`E:/MVMR/`（数据）、`E:/MVMR/trio_results/`（结果）
**工具**：R 4.5.3 / TwoSampleMR 0.7.13（`mv_harmonise_data` / `mv_multiple` / `mv_lasso_feature_selection`）；OpenGWAS API v4（用户提供 token，有效期至 2026-12-09）
**用户指定**：下载合适的失眠/神经质/疼痛 GWAS 数据到 `E:/MVMR`，继续 MVMR；疼痛表型选择经确认为"全部下载+对比"。

---

## 1. 数据与方法

### 1.1 候选数据集筛选与下载（本次实际执行）

先用 `opengwas_catalog.json`（50,066 条）本地检索 + API `/tophits` 探测 GWS 工具数。**关键发现**：多个看似"更高质量"的非 UKB 大样本 GWAS 实际上**没有可用工具**——EBI Insomnia（N=486,627, PMID 34594039）GWS=0、EBI Insomnia complaints GWS=1、EBI Back pain（N=468,269, PMID 34594039）GWS=1、FinnGen Insomnia GWS=0。这些无法用于 MVMR，构成工具变量的硬约束。

最终下载到 `E:/MVMR/` 的 7 套数据（`trio01_download.py`，元数据 `trio01_download_metadata.json`）：

| 类别 | 标签 | GWAS ID | 来源 / PMID | 样本量 | GWS 工具 | 是否纳入 |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| 失眠 | insomnia | ukb-b-3957 | Sleeplessness / insomnia (MRC-IEU UKB, Elsworth 2018) | 462,341 | 42 | 主分析 |
| 失眠(备) | insomnia_alt | ukb-a-13 | Sleeplessness / insomnia (Neale Lab UKB, Neale 2017) | 336,965 | 30 | 敏感性 |
| 神经质 | neuroticism | ebi-a-GCST90029028 | Neuroticism (Loh 2018, PMID 29892013) | 393,411 | 112 | 主分析 |
| 神经质(备) | neuroticism_alt | ebi-a-GCST005232 | Neuroticism (Luciano 2017, PMID 29255261) | 329,821 | 75 | 敏感性 |
| 疼痛 | pain_back | ukb-b-9838 | Pain type(s) experienced in last month: Back pain (MRC-IEU UKB, 118,471 例) | 461,857 | 21 | **主分析** |
| 疼痛 | pain_headache | ukb-b-12181 | Pain type(s) experienced in last month: Headache (MRC-IEU UKB, 93,308 例) | 461,857 | 48 | 敏感性（既往沿用） |
| 疼痛 | pain_neck_shoulder | ukb-b-18596 | Pain type(s) experienced in last month: Neck or shoulder pain (MRC-IEU UKB, 106,521 例) | 461,857 | 6 | 敏感性（解剖最匹配） |

> 完整数据集名称、ID、病例/对照数与来源见 `E:/MVMR/协变量GWAS数据集信息.md`（OpenGWAS 官方 catalog）。

- 暴露：MDD 本地 PGC 2025 no23andMe（412,305 例 / 1,588,397 对照），198 个 LD clumping 后 GWS 工具。
- 结局：FinnGen R13 `G6_SPASMODIC_TORTICOLLIS`（1,185 例 / 499,001 对照，GRCh38），按 rsID 抽取。
- 每个协变量对其余工具 SNP 的效应由 OpenGWAS `/associations` API 逐 SNP 并发补齐（`trio02b/c/d`，约 1,000 SNP/暴露 → 每个暴露约 1,000 SNP 覆盖）。
- 复现种子 `set.seed(20261125)`。

### 1.2 六个分析模型

| 模型名 | 失眠 | 神经质 | 疼痛 | SNP 数 |
| :--- | :--- | :--- | :--- | :--- |
| **main** | ukb-b-3957 | GCST90029028 | **back** | 195 |
| pain_headache | ukb-b-3957 | GCST90029028 | headache | 195 |
| pain_neck | ukb-b-3957 | GCST90029028 | neck/shoulder | 195 |
| ins_alt | ukb-a-13 | GCST90029028 | back | 195 |
| neu_alt | ukb-b-3957 | GCST005232 | back | 194 |
| both_alt | ukb-a-13 | GCST005232 | back | 194 |

方法：MVMR-IVW（主）、MVMR-Egger（含截距）、MV-LASSO 特征选择、同工具集单变量 MR、逐步加入协变量、留一法、工具强度 F、共线性条件数。

---

## 2. 结果

### 2.1 主结果：6 模型中 MDD 直接效应全部显著

| 模型 | MDD OR (95% CI) | p | MVMR-Egger MDD p |
| :--- | :--- | :--- | :--- |
| **main（back pain）** | **1.634 (1.153–2.314)** | **0.0057** | 0.006 |
| pain_headache | 1.605 (1.127–2.286) | 0.0087 | — |
| pain_neck | 1.657 (1.169–2.349) | 0.0045 | — |
| ins_alt | 1.640 (1.157–2.324) | 0.0054 | — |
| neu_alt | 1.632 (1.153–2.311) | 0.0058 | 0.0063 |
| both_alt | 1.641 (1.158–2.325) | 0.0053 | 0.0058 |

- MDD OR 稳定在 **1.60–1.66**，跨所有疼痛表型与失眠/神经质数据源均显著（p=0.0045–0.0087）。
- MVMR-Egger 斜率同向且显著；MV-LASSO 在主模型选出 **MDD + pain_back**，其余模型多仅选出 MDD。
- 协变量本身均不显著（失眠 p=0.48、神经质 p=0.96、疼痛 p=0.13 量级）。

### 2.2 工具强度与共线性

| 暴露 | 平均 F | F>10 比例 |
| :--- | :--- | :--- |
| **MDD** | **44.0** | **100%** |
| 失眠 | 5.2 | 18% |
| 神经质 | 12.0 | 42% |
| 疼痛(back) | 4.2 | 13% |

- MDD 为强工具；三个协变量普遍弱工具。条件数 16–24（中等共线性）。

### 2.3 逐步加入协变量（main 模型）

| 校正组合 | MDD OR (95% CI) | p |
| :--- | :--- | :--- |
| 无（单变量） | 1.505 (1.100–2.060) | 0.011 |
| + 失眠 | 1.520 (1.087–2.126) | 0.014 |
| + 神经质 | 1.563 (1.114–2.194) | 0.0098 |
| + 疼痛(back) | 1.664 (1.183–2.339) | 0.0034 |
| + 失眠+神经质 | 1.554 (1.103–2.190) | 0.012 |
| + 失眠+疼痛 | 1.632 (1.156–2.303) | 0.0053 |
| + 神经质+疼痛 | 1.648 (1.165–2.331) | 0.0048 |
| **全部 3 个** | **1.634 (1.153–2.314)** | **0.0057** |

- **所有逐步模型 MDD 均显著**（p=0.0034–0.014），单变量到全模型 OR 由 1.51 升至 1.63。
- LOO（逐一剔除 195 SNP）：MDD β 范围 0.435–0.536，中位 0.492，**100% 为正、100% p<0.05**，无单一 SNP 主导。

---

## 3. 综合解读（事实 / 推断 / 不确定性）

### 事实
1. 本 trio 数据中，MDD 对斜颈的直接效应在 6 个 MVMR 模型中均显著（OR 1.60–1.66, p=0.0045–0.0087），Egger 同向、LOO 全正、LASSO 保留 MDD。
2. 结果跨 3 种疼痛表型、2 套失眠、2 套神经质数据源均稳定。
3. MDD 工具强（F=44），协变量工具弱（F=4–12）；结局仅 1,185 例。

### 与既往 MVMR 的关键差异（必须说明）
- 既往 `E:/MVMR/`（6 协变量）、`new5/`（5 协变量）、`cov4/`（4 协变量）模型均只剩 **91 个 SNP**（因要求 SNP 在全部暴露中有数据，BMI/教育覆盖成为瓶颈），MDD 在这些模型中**不显著**，或仅在纳入疼痛时名义显著。
- 本次 trio 模型保留 **195 个 SNP**（协变量少、覆盖约束宽松），MDD 工具强度完整保留，故效应显著。
- **这不是"协变量校正后效应更稳健"的证据，而是项目已反复出现的"工具集选择驱动点估计"的又一实例**：从 91 SNP 到 195 SNP，MDD 由不显著变为显著。同一现象在正向 MR 的 194/195 SNP 口径、7 组合结局依赖中均已观察到。

### 推断（谨慎）
- 在强工具集下，MDD 对斜颈的直接效应在校正失眠/神经质/疼痛后仍为正向显著，且对协变量具体定义不敏感——这与"MDD 效应独立于这三种精神/疼痛表型"相容。
- 但鉴于：(a) 协变量工具普遍弱、(b) 结局功效低、(c) 效应显著性随工具集规模剧烈变化，该结果应定级为**提示性**，不能作为确证因果或"已排除多效性"的证据。

### 不确定性 / 局限（必须保留）
1. **工具集依赖是首要问题**：91 SNP（既往）与 195 SNP（本次）给出相反的显著性判断；无法仅凭本结果判定哪个工具集"正确"。
2. **样本重叠**：MDD 含 UKB；失眠、神经质、疼痛工具均含 UKB 成分；重叠可使 MVMR 估计偏向暴露效应，方向不可预测。
3. **弱工具偏倚**：失眠 F=5.2、疼痛 F=4.2，系数可靠性受限；MVMR 对弱工具敏感。
4. **表型代理**：失眠/疼痛均为 UKB 自报（非临床诊断）；疼痛三种表型均非颈肌张力障碍特异。
5. **结局功效低**：斜颈 1,185 例；"显著"可能受winner's curse影响，需独立队列复现。
6. F 统计量为 (beta/se)² 近似，未做第一-stage R² 精确计算；MVMR 依赖 InSIDE / 工具有效性假设。

---

## 4. 结论定级

- **定级：提示性阳性，但高度工具集依赖**。
- 合理表述：*"在三协变量 MVMR 中，使用 195 个强工具（MDD F=44）时，校正失眠、神经质与疼痛后 MDD 对痉挛性斜颈的直接效应显著（OR 1.63, 95% CI 1.15–2.31, p=0.006），且跨三种疼痛表型与多种数据源稳定。然而，本项目既往使用 91 个受限工具的 MVMR 模型中该效应不显著；显著性随工具集规模变化，且协变量工具偏弱、结局样本量小、存在样本重叠，故该结果应视为提示性，需独立验证。"*

---

## 5. 文件清单与可复现

| 类别 | 文件 |
| :--- | :--- |
| 下载数据（7 套） | `E:/MVMR/*_gws.tsv`（insomnia/insomnia_alt/neuroticism/neuroticism_alt/pain_headache/pain_back/pain_neck_shoulder）；元数据 `trio01_download_metadata.json`；筛选记录 `probe_counts.json`/`probe_more_counts.json`/`search_better_covariates.py` |
| 输入构建 | `trio02_build_effects.py`、`trio02b/c/d_fetch/patch*.py`（API 效应补齐）；`trio03b_build_model.R`（6 模型矩阵）；`trio_input/api_effects_*.tsv`、`trio_models/mv_*.rds` |
| 分析脚本 | `trio04_analyze.R`（主/Egger/LASSO/单变量/F/共线性）、`trio05_robustness.R`（逐步/LOO）、`trio06_figures.R`（图） |
| 结果表 | `trio_results/main_all.tsv`、`egger_all.tsv`、`lasso_all.tsv`、`univariable_all.tsv`、`instrument_strength.tsv`、`collinearity.tsv`、`stepwise_main.tsv`、`loo_main.tsv` |
| 图 | `trio_results/Fig1_model_forest.png/.pdf`、`Fig2_stepwise.png/.pdf`、`Fig3_loo.png/.pdf` |
| 日志 | `trio_results/analysis_log.txt`、`trio02c_fetch.log`、`trio04_stdout.txt`、`trio05_stdout.txt` |

**复现种子**：`set.seed(20261125)`。OpenGWAS token 有效期至 2026-12-09。
