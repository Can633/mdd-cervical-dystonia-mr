# Shared polygenic architecture between major depressive disorder and cervical dystonia — analysis code and summary results

This repository accompanies the manuscript

> **Shared polygenic architecture and a provisional causal signal linking major depressive disorder to cervical dystonia: a genome-wide genetic correlation and Mendelian randomization study**
> Wencan Chen, Zhongliang Ma, Bin Xia (corresponding: sahcwc@zzu.edu.cn)
> Submitted to *European Archives of Psychiatry and Clinical Neuroscience*

It contains every analysis script used to produce the manuscript, the summary result tables behind each table and figure, the narrative analysis reports, and the console logs that record software versions. It does **not** contain individual-level data, and it does not redistribute third-party genome-wide association summary statistics; download routes for all inputs are in [DATA_SOURCES.md](DATA_SOURCES.md).

---

## What the study shows

1. **Shared polygenic architecture.** Major depressive disorder (MDD) and cervical dystonia (CD) are genetically correlated (rG = 0.275, SE 0.070, P = 8.0 × 10⁻⁵), and a bivariate causal mixture model attributes roughly 85% of CD's common causal variants to the shared component.
2. **A provisional causal signal.** Genetic liability to MDD is associated with CD in univariable MR (OR 1.51, 95% CI 1.10–2.06), survives adjustment for insomnia, neuroticism and pain in multivariable MR (OR 1.63, 1.15–2.31), replicates in an exposure sample free of outcome overlap (OR 1.92, 1.13–3.28), and is absent in the reverse direction (OR 1.002, 0.994–1.010).

The manuscript deliberately frames the causal inference as provisional: the point estimate is small, the outcome sample has 1,185 cases, the pleiotropy-robust estimators are compatible with the null, and a formal model comparison (CAUSE) could not discriminate causal from sharing models. Reporting those limits in full is part of the design, not an omission.

---

## Layout

```
data/
├── README.md                  this file
├── DATA_SOURCES.md            every input GWAS: source, sample size, accession, download route
├── MANIFEST.csv               every file: kind, manuscript element it produces, description, size
├── CITATION.cff               metadata for a Zenodo / GitHub citation
├── LICENSE                    MIT (code); text and figures remain under the manuscript's copyright
├── code/
│   ├── 00_environment/        software versions and package list
│   ├── 01_primary_mr/         univariable MR pipeline
│   ├── 02_replication_howard2019/   overlap-free replication (ieu-b-102)
│   ├── 03_reverse_isolated_dystonia/ reverse MR against Laabs 2024
│   ├── 04_mvmmr/              multivariable MR (insomnia, neuroticism, pain)
│   ├── 05_ldsc_genetic_correlation/ LDSC, LOGODetect, genetic correlation figures
│   ├── 06_mixer/              bivariate causal mixture model
│   ├── 07_cause/              CAUSE
│   ├── 08_mr_raps/            MR-RAPS and robust variants
│   ├── 09_steiger_audit/      Steiger / r² estimator audit
│   ├── 10_figures/            Fig. 1–3 drawing scripts
│   └── 11_supplementary/      builder for Online Resources 1–4
├── results/                   summary tables, one folder per analysis
├── figures/                   Fig. 1–3 as PDF and EPS
├── docs/                      narrative reports and methodological memos
└── logs/                      console output of each run
```

---

## Manuscript element → script → result file

| Manuscript element | Script | Result file |
| :--- | :--- | :--- |
| Table 1 (data sources) | — | `results/01_instruments/Table0_dataset_info.csv` |
| Table 2 — univariable rows | `code/01_primary_mr/final_analysis.R` | `results/02_primary_mr/Table2_main_MR.csv`, `Table3_sensitivity_all_methods.csv` |
| Table 2 — MVMR rows | `code/04_mvmmr/trio04_analyze.R` | `results/05_mvmmr/main_all.tsv`, `egger_all.tsv` |
| Table 2 — MR-RAPS rows | `code/08_mr_raps/run_mr_raps.R` | `results/09_mr_raps/MR_RAPS_results.tsv` |
| Table 2 — replication rows | `code/02_replication_howard2019/02_mr_analysis.R` | `results/03_replication/Table2_main_MR.csv` |
| Table 2 — reverse rows | `code/03_reverse_isolated_dystonia/01_reverse_mr.R` | `results/04_reverse_laabs/Rev_Table2_main_MR.csv` |
| Table 3 (architecture) | `code/05_ldsc_genetic_correlation/01_run_ldsc.sh`, `code/06_mixer/02_run_mixer.sh` | `results/06_ldsc/ldsc_results.csv`, `results/07_mixer/MiXeR_summary.tsv` |
| Fig. 1 | `code/10_figures/draw_fig1.R` | `results/02_primary_mr/Table2_main_MR.csv` |
| Fig. 2a–b | `code/04_mvmmr/trio06_figures.R` | `results/05_mvmmr/main_all.tsv`, `stepwise_main.tsv` |
| Fig. 2c | `code/02_replication_howard2019/03_figures.R` | `results/03_replication/Table3b_sensitivity_IVW.csv` |
| Fig. 3a–b | `code/05_ldsc_genetic_correlation/05_figures_gc.R` | `results/06_ldsc/ldsc_results.csv` |
| Fig. 3c | `code/10_figures/draw_fig3.R` | `results/07_mixer/MiXeR_summary.tsv` |
| Online Resources 1–4 | `code/11_supplementary/build_esm.py` | `results/01_instruments`, `02_primary_mr`, `05_mvmmr`, `04_reverse_laabs` |

---

## Reproduction in brief

```bash
# 1. primary univariable MR (Tables 2, 4–8; Fig. 1)
Rscript code/01_primary_mr/final_analysis.R

# 2. multivariable MR (Fig. 2a–b; Online Resource 3)
python code/04_mvmmr/trio01_download.py        # fetch covariate sumstats
python code/04_mvmmr/trio02_build_effects.py
Rscript code/04_mvmmr/trio03_build_harmonised.R
Rscript code/04_mvmmr/trio04_analyze.R
Rscript code/04_mvmmr/trio05_robustness.R

# 3. genetic correlation (Table 3; Fig. 3a–b)
bash code/05_ldsc_genetic_correlation/01_run_ldsc.sh
python code/05_ldsc_genetic_correlation/03_parse_ldsc.py
bash code/05_ldsc_genetic_correlation/02_logodetect_run.sh

# 4. causal mixture model (Fig. 3c) and CAUSE
bash code/06_mixer/02_run_mixer.sh
python code/06_mixer/03_parse_results.py
Rscript code/07_cause/01_prepare_cause_input.R
Rscript code/07_cause/02_run_cause.R

# 5. replication, reverse MR, MR-RAPS
Rscript code/02_replication_howard2019/02_mr_analysis.R
Rscript code/03_reverse_isolated_dystonia/01_reverse_mr.R
Rscript code/08_mr_raps/run_mr_raps.R
```

Scripts are included exactly as they were run, including the local paths they expect. They are provided for transparency and for reuse of the method, not as a one-command pipeline: input data must be placed where each script expects it, as described in the header of each file.

---

## Three conventions that matter when reading the numbers

1. **Three sample-size scales are used deliberately.** The nominal PGC 2025 sample is 412,305 cases and 1,588,397 controls (2,000,702 individuals). LD score regression and the Steiger estimator use per-variant effective N (mean 1,105,086). LOGODetect needs a single scalar, for which 1,330,249 was used, because its statistic depends on P values and effect directions rather than on N. See `docs/ldsc_sample_size_memo.md`.
2. **R² = 0.0053 is a liability-scale quantity.** It is the sum of squared per-SNP correlations from `TwoSampleMR::get_r_from_lor()` with prevalence 0.15. The same instruments give ≈0.036 if the naive observed-scale sum Σ2p(1−p)β² is taken instead; the two differ by ≈1/[P(1−P)] at a case fraction of 0.206. See `code/09_steiger_audit/` and `docs/steiger_r2_audit.md`.
3. **FinnGen contributes to the PGC MDD 2025 meta-analysis.** Exposure and outcome are therefore not independent samples. The manuscript addresses this with an unconstrained cross-trait LDSC intercept, an overlap-free replication in ieu-b-102, and a quantitative bound on phenotype overlap (~415 cases, 0.1% of the PGC sample).

## What is deliberately not here

- **conjFDR** and **stratified LD score regression** were run during development but are not reported in the manuscript: no variant reached conjFDR < 0.05 (minimum ccFDR 0.088), and the cell-type enrichment estimates for cervical dystonia were uninterpretable because the partitioned heritability contributions were negative. Their code is not included so that the repository matches the manuscript exactly.
- **Full GWAS summary statistics** are not redistributed; only the instruments and derived summary tables are included.
- **Individual-level data** are not used anywhere in this work.

---

## Citation

If you use this code, please cite the manuscript above and the Zenodo deposit of this repository (DOI to be minted on acceptance). `CITATION.cff` is ready for GitHub's "Cite this repository" button.

## License

Code: MIT (see `LICENSE`). Result tables and figures: reuse permitted with attribution to the manuscript.

## Contact

Bin Xia, MD — Department of Neurology, The Second Affiliated Hospital of Zhengzhou University, Zhengzhou, Henan, China — sahcwc@zzu.edu.cn

---

## 中文说明

本仓库是投稿时随稿件提供的代码与汇总结果，目的是让审稿人能核对每一个数字的来源。目录结构见上表；`MANIFEST.csv` 逐个文件说明了它在稿件中对应哪张表、哪幅图。

三点需要注意：

1. 三个样本量口径是刻意区分的（标称 2,000,702、逐变异有效 N 均值 1,105,086、LOGODetect 的标量 1,330,249），不是笔误，理由见 `docs/ldsc_sample_size_memo.md`。
2. R² = 0.0053 是责任性尺度（liability scale）的量；用观察尺度直接求和会得到约 0.036，两者相差 1/[P(1−P)]，见 `docs/steiger_r2_audit.md`。
3. conjFDR 与 S-LDSC 虽做过，但未写入稿件，因此代码也不放进来，以保持仓库与稿件严格一致。

仓库里不含任何个体数据，也不重新分发第三方 GWAS 汇总统计量；下载地址见 `DATA_SOURCES.md`。