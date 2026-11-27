# EAPCN 电子补充材料（ESM_1–4）提交说明

**生成日期**：2026-11-26　|　**目录**：`D:/M/mdd+st/MR_analysis/final/ESM/`
**目标期刊**：European Archives of Psychiatry and Clinical Neuroscience（Springer）

---

## 1. 文件与规范核对

| 文件 | 内容 | 格式 | 工作表 |
| :--- | :--- | :--- | :--- |
| `ESM_1.xlsx` | MDD、失眠、神经质、慢性疼痛（头痛/背痛/颈肩痛代理）工具特征，529 行 | .xlsx（Springer 接受） | Document info / Instruments / Notes |
| `ESM_2.xlsx` | MDD→CD 单变异 Wald ratio（197 变异）+ 留一法（196 次） | .xlsx | Document info / Single-variant Wald ratio / Leave-one-out |
| `ESM_3.xlsx` | 91 变异受限协变量集 + 工具强度统计 | .xlsx | Document info / 91-variant matrix / Instrument strength / Notes |
| `ESM_4.xlsx` | CAUSE 模型比较（ELPD）+ 后验估计（gamma/eta/q） | .xlsx | Document info / ELPD model comparison / Posterior estimates / Notes |
| `build_esm.py` | 可复现生成脚本 | Python | — |

**EAPCN（Springer）Supplementary Information 规范核对**：
- ✅ 表格用 `.xlsx`（官方要求 `.csv` 或 `.xlsx`）
- ✅ 文件名连续 `ESM_1` … `ESM_4`
- ✅ 每个文件含文章标题、期刊名、作者姓名、通讯作者机构与邮箱（"Document info" 工作表）
- ✅ 每个文件有简洁 caption（Document info 内 "Online Resource" 行）
- ✅ 无障碍：表格有表头、数值列格式统一、Notes 说明术语
- ⚠️ 正文须按 "Online Resource" 引用四份材料（见第 3 节）；补充材料按提交原样发布，不做重排

---

## 2. 两处必须如实说明的局限（已在各文件 Notes 中标注）

1. **ESM_1 的 MDD 样本量**：使用 LDSC munge 的有效样本量 **N=1,330,249**（用于 beta=Z/√N 换算），而 PGC 2025 名义总样本为 412,305 例 + 1,588,397 对照。两者口径不同，已在 Notes 说明。

2. **ESM_3 的"条件 F"**：原始标题写 "conditional F statistics"，但本项目**只计算了边际 F = (β/se)²，未计算 Sanderson 条件 F**。ESM_3 的 Instrument strength 工作表明确标注为 "marginal F"，并在 Notes 中声明不可解读为条件工具强度。若审稿人要求真正的条件 F，需另行计算（R 包 `MVMR::mv_strength` 或 Sanderson 方法）。

3. **ESM_1 的"慢性疼痛"**：实际为 UK Biobank 自报疼痛类型代理（头痛 ukb-b-12181 / 背痛 ukb-b-9838 / 颈肩痛 ukb-b-18596），主 MVMR 用背痛。标题沿用用户措辞 "chronic pain"，但文件内已注明是代理表型。

---

## 3. 正文引用文本（按 EAPCN "Online Resource" 格式）

> "Instrument characteristics are provided in Online Resource 1. Leave-one-out and single-variant sensitivity analyses are shown in Online Resource 2. Multivariable MR sensitivity analyses including the restricted 91-variant covariate set are presented in Online Resource 3. CAUSE model comparison and posterior estimates are given in Online Resource 4."

Caption（放在稿件正文，不放文件内）：

- **ESM_1** Online Resource 1 Instrument characteristics for MDD, insomnia, neuroticism and chronic pain (198 variants plus covariates; rsID, chromosome, position, alleles, effect allele frequency, beta, standard error, P, F statistic, sample size).
- **ESM_2** Online Resource 2 Leave-one-out and single-variant sensitivity analyses for the association of MDD liability with CD.
- **ESM_3** Online Resource 3 Multivariable MR sensitivity analyses, including the 91-variant restricted covariate set and conditional F statistics.
- **ESM_4** Online Resource 4 CAUSE model comparison and posterior estimates.

> 注：ESM_3 caption 按用户原始标题保留 "conditional F statistics"；鉴于实际只提供边际 F（见第 2 节），投稿前建议改为 "instrument strength statistics"，或补算真正的条件 F。

---

## 4. 数据来源（可追溯，全部来自既有分析结果）

| ESM | 数据源 |
| :--- | :--- |
| ESM_1 | `final/Table1_instruments.csv`（MDD 195 工具）+ `E:/MVMR/*_gws.tsv`（失眠/神经质/疼痛/备选工具） |
| ESM_2 | `final/Table5a_single_snp.csv`、`Table5b_leave_one_out.csv` |
| ESM_3 | `E:/MVMR/cov4/input/mv_matrix.tsv`（91 变异）+ `cov4/Table6_instrument_strength.tsv`、`trio_results/instrument_strength.tsv` |
| ESM_4 | `final/CAUSE_conjFDR/results/cause_elpd.csv`、`cause_summary.txt` |

**文章信息**：*Major depressive disorder and cervical dystonia risk: a Mendelian randomization and genetic correlation study*；European Archives of Psychiatry and Clinical Neuroscience；作者 Wencan Chen, Zhongliang Ma, Feixiang Li, Bin Xia；通讯 Bin Xia, The Second Affiliated Hospital of Zhengzhou University, sahcwc@zzu.edu.cn。
