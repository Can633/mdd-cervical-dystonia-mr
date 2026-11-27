# EAPCN 投稿图稿说明（Fig. 1–3）

**生成日期**：2026-11-26　|　**目录**：`D:/M/mdd+st/MR_analysis/final/figures_EAPCN/`
**目标期刊**：European Archives of Psychiatry and Clinical Neuroscience（Springer）

---

## 1. 交付文件与规格

| 文件 | 内容 | 尺寸 | 格式 |
| :--- | :--- | :--- | :--- |
| `Fig1.eps` / `Fig1.pdf` | MDD→斜颈 Wald ratio 散点 + 5 条 MR 斜率 | 174 × 105 mm | 矢量 EPS（Helvetica 嵌入）/ PDF |
| `Fig2.eps` / `Fig2.pdf` | a 条件估计 / b 逐步加入 / c 独立复制 | 174 × 200 mm | 同上 |
| `Fig3.eps` / `Fig3.pdf` | a LDSC rG / b MiXeR 因果变异 / c 局部 rG 示意 | 174 × 195 mm | 同上 |
| `draw_fig1.R` / `draw_fig2.R` / `draw_fig3.R` | 可编辑源脚本（ggplot2, R 4.5.3） | — | R |

**符合 EAPCN（Springer）Artwork 规范**：
- 矢量图首选 EPS，字体 Helvetica（Type1，已嵌入声明 `%%DocumentNeededResources: font Helvetica`）
- 图宽 174 mm（single-column text area），高均 ≤234 mm
- 字号 7.6–9 pt（图内文字统一），线宽 ≥0.3 pt
- 多面板用小写 a/b/c 标注，图内不含标题/图注，图注置于稿件正文
- RGB 配色，色盲友好；关键区分不单靠颜色（线型/标签并用）

---

## 2. 图注（直接放入稿件正文，勿放入图文件）

**Fig. 1 Association of genetic liability to major depressive disorder with cervical dystonia.** Scatter plot of per-variant Wald ratios with the inverse-variance weighted, MR-Egger, weighted median, weighted mode and MR-RAPS slopes. Odds ratios are expressed per unit increase in log-odds of MDD liability; error bars are 95% confidence intervals. IVW inverse-variance weighted, MR Mendelian randomization, RAPS robust adjusted profile score

**Fig. 2 Multivariable and replication analyses.** a Conditional estimates from the three-covariate multivariable model and pairwise covariate models. b Stepwise addition of covariates. c Replication in an independent MDD genome-wide association study free of outcome overlap, with sensitivity analyses excluding palindromic variants, variants with allele frequency differences above 0.10 and variants with nominal outcome association. Horizontal bars are 95% confidence intervals

**Fig. 3 Shared genetic architecture of major depressive disorder and cervical dystonia.** a Genome-wide genetic correlation estimated by linkage disequilibrium score regression. b Estimated numbers of causal variants unique to each trait and shared, from the bivariate causal mixture model. c Local genetic correlation across 204 linkage disequilibrium blocks; the dashed line is the Bonferroni threshold. MDD major depressive disorder, CD cervical dystonia

> 注：EAPCN 要求图注以加粗 **Fig.** + 加粗图号开头，图号后与图注末尾均不加标点。上述图注按用户提供的文本原样保留，投稿排版时请按此规则加粗。

---

## 3. 数据来源与数值核对（可追溯）

### Fig. 1
- 195 个 SNP：来自 `final/primary_harmonised.rds`（β_outcome / se_outcome），横轴为 β_exposure。
- 五条斜率（log-OR）：IVW=0.4091、MR-Egger=0.2289、加权中位数=0.3247、加权众数=0.2442（`final/Table2_main_MR.csv`）；MR-RAPS=0.4189（`MR_RAPS/MR_RAPS_results.tsv`，RAPS simple L2）。
- 误差线为各 SNP 的 95% CI（±1.96×se_outcome）。

### Fig. 2
- 面板 a：三协变量模型（MDD+失眠+神经质+疼痛，195 SNP，MDD OR=1.634, P=0.006）与四个 pairwise 模型（来自 `E:/MVMR/trio_results/main_all.tsv` 与 `stepwise_main.tsv`）。
- 面板 b：逐步加入协变量（`E:/MVMR/trio_results/stepwise_main.tsv`，195 SNP）。
- 面板 c：独立 MDD 暴露 GWAS **ieu-b-102**（Howard 2019, PGC, PMID 30718901；含 UKB、排除 23andMe；与 FinnGen 结局无样本重叠）复制，47 SNP，IVW OR=1.92 (1.13–3.28), P=0.016；三项敏感性：排除回文变异 OR=2.06 (1.14–3.70) P=0.016、剔除 |ΔEAF|>0.10 OR=2.21 (1.32–3.72) P=0.0026、剔除结局名义关联 SNP OR=1.87 (1.15–3.02) P=0.011（来源 `E:/MR_ieu-b-102/Table3b_sensitivity_IVW.csv`）。四项与正文/表 2 口径一致。
- **重要更正（2026-11-27）**：Fig.2c 初版误用了第三套数据（noUKBB 暴露，OR 1.202、P=0.318），与正文和表 2 采用的 ieu-b-102 不一致。现已按正文/表 2 的 ieu-b-102 数据重画，正文与表 2 无需改动。a/b/c 三个面板现均基于与正文一致的结果。

### Fig. 3
- 面板 a：LDSC 全基因组 rG=0.275（SE 0.0697，95% CI 0.138–0.412，P=7.98×10⁻⁵），来源 `genetic_correlation/ldsc_results.csv`。
- 面板 b：MiXeR 双变量模型因果变异分量，MDD 独有≈29,090、共享≈730、CD 独有≈133（按 pi 分量 × 1,190,321 HapMap3 SNP 近似），来源 `MiXeR/results/MiXeR_summary.tsv`；单例 h² MDD=0.048、CD=0.0014。
- **面板 c 诚实声明**：本项目的 LOGODetect 完整运行（204 区块，5,000 次 MC/区块）结论为**全部区块未达 Bonferroni 阈值**（P<0.05/204=2.45×10⁻⁴），程序仅输出"No significant region is identified"，**未保留逐 block 的 rG/p 值**。因此面板 c 为**示意性表达**（阈值线 + 全部阴性文字说明），**未绘制任何逐区块点估计**，以免编造数据。若后续重跑 LOGODetect 并保留逐 block 统计量，可将该面板替换为真实散点图。

---

## 4. 使用建议
1. 投稿时上传 `Fig1.eps`、`Fig2.eps`、`Fig3.eps`（矢量首选），PDF 作为校对预览。
2. 图注按第 2 节放入稿件正文相应位置。
3. 若期刊要求单栏 84 mm 宽版本，可修改脚本中 `width=174` 为 `width=84` 重出（散点图/森林图在 84 mm 下可能偏挤，需相应放大字号）。
4. 所有数值均来自本项目既有分析结果，无编造；Fig.3c 的局限已在正文与投稿说明中明确标注。
