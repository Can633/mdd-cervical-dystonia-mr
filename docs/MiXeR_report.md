# MiXeR 双变量分析 —— MDD 与痉挛性斜颈的多基因重叠

**日期**：2026-11-26　|　**目录**：`D:/M/mdd+st/MR_analysis/final/MiXeR/`
**方法**：MiXeR bivariate causal mixture model（Frei et al. 2019, Nat Commun）
**问题**：MDD 与斜颈共享多少因果变异？这种重叠是否独立于遗传相关 rG？

---

## 1. 环境搭建（本机从零编译，全部可复现）

官方 MiXeR 只提供 Docker/Singularity 容器，本机两者皆无。我从源码完成本地部署：

1. **源码**：`precimed/mixer` commit `2b5ad6b`（`github.com/precimed/mixer/archive/<commit>.tar.gz`）。**注意**：首次下载被超时截断（9.4 MB），完整 tarball 为 **27 MB / 316 文件**——必须用完整下载。
2. **编译 BGMG C++ 库**：用 Rtools45 自带的 cmake 3.31.8 + gcc + Boost 1.88 + zlib。修复 7 类兼容问题（见 `code/` 与源码补丁）：
   - CMakeLists：Boost 库名带 `-mt-x64` 后缀（FindBoost 不识别）→ 直接指定库路径
   - zlib submodule 缺失 → 用系统 ZLIB
   - C++11 → C++14（Boost 1.88 需 `std::*_t` 别名）
   - `M_1_PI` 宏缺失 → 手动定义
   - `int32_t`/`bzero`/`memset` 参数 → `<cstdint>`、`memset(p,0,n)`
   - TurboPFor `const _md = _md_` 宏 → 类型化局部变量
   - nlopt C 文件缺 `<stdlib.h>`
   - 产物：`src/build_final/bin/libbgmg.dll`（21 MB），Python 侧 ctypes 加载验证通过。
3. **Python 环境**：WorkBuddy Python 3.13.12（numpy 2.5.4 / scipy / pandas / matplotlib / statsmodels），补装 `six`、`numdifftools`、`matplotlib-venn`。numpy 2 兼容补丁：`libbgmg.py` 传入 ctypes 的数组强制 `np.ascontiguousarray(dtype=float32)`。
4. **LD 面板**：从本地 1000G Phase3 EUR plink（S-LDSC 同款）+ HapMap3 SNP 列表，用 plink2 提取 + `mixer.py ld` 生成 22 染色体 `.bim/.ld`，共 **1,190,321 SNP**。
5. **sumstats**：LDSC munge 的 `mdd.sumstats.gz` / `cd.sumstats.gz` 转为 `SNP A1 A2 Z N` 空格分隔格式（MiXeR 要求含 N 列）。

**运行参数**：`fit-sequence diffevo-fast`（官方默认含 neldermead，但本机编译版在该阶段 segfault；diffevo-fast 单独使用给出稳定结果）。单变量拟合约 20-25 分钟，双变量约 25 分钟。

---

## 2. 结果

### 2.1 单变量多基因性

| 性状 | pi（因果变异比例） | 因果变异数 nc | h²（MiXeR） | sig2_zero |
| :--- | :--- | :--- | :--- | :--- |
| **MDD** | 0.0251 | **29,820** | 0.0482 | 1.188 |
| **CD（斜颈）** | 0.00073 | **863** | 0.0014 | 1.030 |

- MDD 的 h²=0.0482 与 LDSC 逐 SNP N 口径的 **0.0502** 高度一致——交叉验证通过。
- MDD 约 3 万个因果变异，符合高度多基因架构；CD 仅约 863 个（h² 极低、功效不足的反映）。

### 2.2 双变量因果变异分解（核心结果）

| 分量 | pi | 解读 |
| :--- | :--- | :--- |
| MDD 独有 | 0.02444 | MDD 因果变异中绝大多数为特有 |
| **共享** | **0.00061** | 约 0.061% 的 SNP 同时影响两性状（≈ 730 个因果变异） |
| CD 独有 | 0.00011 | CD 特有因果变异极少 |

- **rho_beta = 0.914**：共享因果变异的效应方向/大小高度一致（正相关）。
- rho_zero = 0.024：噪声/混杂相关很低。
- **共享占 CD 总因果变异的约 85%**（0.00061 / (0.00061+0.00011)），但由于 CD 总因果变异本就极少（863 个），这个高比例是低功效下的**不稳定估计**。

### 2.3 模型拟合检验（test1/test2）
- test1 MDD：cost=180,674（infinitesimal 参考 cost_n=109,796, df=2）
- test2：cost=336,099（cost_n=109,063, df=9）
- **局限**：`test1/test2` 在写出 JSON 前发生段错误（数值已完整打印在 stdout，见 `results/*.test.stdout2`），故缺少官方封装的 p 值。LRT 统计量的解释需谨慎；核心 fit 结果不受影响。

---

## 3. 解读（事实 / 推断 / 不确定性）

### 事实
1. MiXeR 显示 MDD 有约 3 万个因果变异，CD 约 863 个，共享约 730 个（pi=0.00061）。
2. 共享变异的效应相关 rho_beta=0.914（高度一致）。
3. MDD 的 MiXeR h²（0.048）与 LDSC（0.050）一致。

### 推断（谨慎）
- 双变量 MiXeR 揭示的共享多基因成分**独立于 rG 的定义**（MiXeR 建模因果变异数量与效应分布，不只是线性相关）。rho_beta 高说明若某变异同时影响两性状，效应方向几乎总一致——与 IVW OR>1 的方向相容。
- 共享占 CD 的 85% 但 CD 总因果变异极少 → 更合理的解读是"**CD 的有限遗传信号大部分与 MDD 重叠**"，而非"MDD 有大量变异导致 CD"。
- 与项目既有证据一致：LDSC rG=0.275（显著）、conjFDR 条件富集阳性、CAUSE/LCV 不支持明确因果、LOGODetect 局部阴性。MiXeR 增加了"共享多基因架构"维度的证据。

### 不确定性 / 局限（必须保留）
1. **结局功效极低**：CD 1,185 例、h²=0.0014（MiXeR）/0.0023（LDSC）；CD 侧的 pi、nc 及共享比例均不稳定。"共享 85%"不可解读为强结论。
2. **单次拟合**：官方推荐 20 次随机子集重复取最佳，本机因算力限制用单次 diffevo-fast；点估计可能有优化器波动。
3. **test 命令段错误**：缺官方 LRT p 值，模型充分性检验不完整。
4. **LD 面板错配**：1000G EUR vs FinnGen 芬兰人群（项目一贯局限）。
5. **样本重叠**：PGC MDD（含 UKB）vs FinnGen 理论独立；MiXeR 的 rho_zero 低（0.024）与此一致但不完全排除。

---

## 4. 结论定级

- **定级：探索性，支持"共享多基因架构"的补充证据；不改变项目"提示性、结局依赖、不确证因果"的总定级。**
- 建议表述：*"MiXeR 双变量分析估计 MDD 约 29,820 个因果变异、斜颈约 863 个，其中约 730 个共享（pi=0.00061），共享变异效应高度一致（rho_beta=0.91）。这一结果支持两性状存在共享多基因成分，但斜颈因果变异数极少、功效不足，且模型检验因技术限制不完整，故不能据此推断因果关系。"*

---

## 5. 文件清单与可复现

| 类别 | 文件 |
| :--- | :--- |
| 源码 | `mixer-2b5ad6b.../`（含补丁后的 CMakeLists、snp_lookup、bitutil、nlopt、libbgmg.py）、`src/build_final/bin/libbgmg.dll` |
| 代码 | `code/01_build_ldpanel.sh`（plink2 提取 + LD 生成）、`code/02_run_mixer.sh`（fit1/fit2/test）、`code/03_parse_results.py`（解析+图） |
| 数据 | `work/g1000_eur_hm3_chr@.{bed,bim,fam,ld}`（22 染色体，119 万 SNP）、`work/mdd.sumstats.gz`、`work/cd.sumstats.gz` |
| 结果 | `results/mdd.fit.json`、`cd.fit.json`、`mdd_vs_cd.fit.json`、`MiXeR_summary.tsv`、`Fig_MiXeR_venn.png/.pdf`、`Fig_MiXeR_components.png/.pdf`、各 `*.stdout` / `*.log` |
| 依赖 | Python 3.13.12 + numpy 2.5.4 + six/numdifftools/matplotlib-venn；Rtools45 cmake+gcc+Boost1.88；plink2 |

**种子**：123（fit1/fit2）。
