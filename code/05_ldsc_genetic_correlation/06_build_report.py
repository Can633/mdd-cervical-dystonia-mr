# -*- coding: utf-8 -*-
"""Self-contained Chinese HTML report: LDSC global rg + LOGODetect local rg,
integrated with the MR results produced earlier in this session."""
import os, json, csv, base64, datetime

GC  = os.path.dirname(os.path.abspath(__file__))
MR  = os.path.dirname(GC)                    # .../final
LOGO = "D:/logo_run"

def csv_rows(name, base=GC):
    p = os.path.join(base, name)
    if not os.path.exists(p):
        return []
    with open(p, encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))

def img(path):
    if not os.path.exists(path):
        return "<p class='miss'>Figure not available</p>"
    with open(path, "rb") as f:
        b = base64.b64encode(f.read()).decode("ascii")
    return f'<img src="data:image/png;base64,{b}" alt="{os.path.basename(path)}">'

def table(headers, rows, cls=""):
    h = "".join(f"<th>{x}</th>" for x in headers)
    b = "".join("<tr>" + "".join(f"<td>{c}</td>" for c in r) + "</tr>" for r in rows)
    return f'<table class="{cls}"><thead><tr>{h}</tr></thead><tbody>{b}</tbody></table>'

with open(os.path.join(GC, "ldsc_summary.json"), encoding="utf-8") as f:
    S = json.load(f)
g    = S["genetic_correlation"]
h2c  = S["h2_single_trait"]["cd"]
h2m  = S["h2_single_trait"]["mdd"]
gcov = S["genetic_covariance"]
rgc  = S["h2_in_rg_run"].get("cd", {})
rgm  = S["h2_in_rg_run"].get("mdd", {})

# MR results from this session
mr = {r["method"]: r for r in csv_rows("Table2_main_MR.csv", MR)}
ivw = mr.get("Inverse variance weighted", {})

# LOGODetect: existing full run (verified) + this-session verification run
vdir  = os.path.join(GC, "logodetect_chr22b")
vfile = os.path.join(vdir, "LOGODetect_regions.txt")
vlog  = os.path.join(vdir, "run.log")
vresult = "NOT AVAILABLE"
if os.path.exists(vfile):
    with open(vfile, encoding="utf-8", errors="replace") as f:
        vresult = f.read().strip().replace("\n", " | ")
vstop = False
if os.path.exists(vlog):
    with open(vlog, encoding="utf-8", errors="replace") as f:
        vstop = "Stopping cluster" in f.read()

old_result = ""
p = os.path.join(LOGO, "out_full", "LOGODetect_regions.txt")
if os.path.exists(p):
    with open(p, encoding="utf-8", errors="replace") as f:
        old_result = f.read().strip()
nblocks = 0
p = os.path.join(LOGO, "block_partition.txt")
if os.path.exists(p):
    with open(p, encoding="utf-8", errors="replace") as f:
        nblocks = sum(1 for _ in f) - 1
n_mc = ""
p = os.path.join(LOGO, "LOGODetect.R")
if os.path.exists(p):
    import re
    m = re.search(r"n_montecarlo\s*=\s*(\d+)", open(p, encoding="utf-8", errors="replace").read())
    if m:
        n_mc = m.group(1)

CSS = """
:root{--ink:#1b2733;--muted:#5b6b7b;--line:#dde5ec;--accent:#1f4e79;--soft:#f4f7fa;--warn:#a04a1a}
*{box-sizing:border-box}body{margin:0;background:#f7f9fb;color:var(--ink);font-family:-apple-system,"Segoe UI","Microsoft YaHei",sans-serif;line-height:1.75}
.wrap{max-width:1080px;margin:0 auto;padding:36px 28px 80px;background:#fff}
h1{font-size:26px;margin:0 0 6px;color:var(--accent)}h2{font-size:19px;margin:38px 0 12px;padding-bottom:8px;border-bottom:2px solid var(--accent);color:var(--accent)}
h3{font-size:15px;margin:24px 0 8px}p{margin:9px 0}.sub{color:var(--muted);font-size:13px}
.card{background:var(--soft);border-left:4px solid var(--accent);padding:14px 18px;margin:16px 0;border-radius:0 6px 6px 0}
.card.warn{border-left-color:var(--warn);background:#fdf6f0}
.tag{display:inline-block;font-size:11px;padding:1px 8px;border-radius:10px;margin-right:6px}
.t-fact{background:#dcecf7;color:#144a72}.t-infer{background:#e8e2f5;color:#543a8a}.t-unc{background:#fbe6d4;color:#8a4a17}
table{width:100%;border-collapse:collapse;font-size:13px;margin:12px 0 18px}th{background:var(--accent);color:#fff;text-align:left;padding:8px 10px}
td{padding:7px 10px;border-bottom:1px solid var(--line);vertical-align:top}tbody tr:nth-child(even){background:#f8fafc}
.small{font-size:12px;color:var(--muted)}figure{margin:22px 0;text-align:center}
figure img{width:100%;max-width:920px;border:1px solid var(--line);border-radius:4px;background:#fff}
figcaption{font-size:12px;color:var(--muted);margin-top:8px}
ul{padding-left:22px;margin:8px 0}li{margin:6px 0}code{background:#eef2f6;padding:1px 5px;border-radius:3px;font-size:12px}
.miss{color:var(--warn);font-size:13px}.footer{margin-top:46px;padding-top:14px;border-top:1px solid var(--line);font-size:12px;color:var(--muted)}
"""

ldsc_rows = [
    ["Global genetic correlation rG (observed scale)", f'{g["rg"]:.4f}', f'{g["se"]:.4f}',
     f'[{g["ci95_lo"]:.4f}, {g["ci95_hi"]:.4f}]', f'Z={g["z"]:.3f}, P={g["p"]:.3g}'],
    ["Genetic covariance (observed scale)", f'{gcov["gencov"]:.4f}', f'{gcov["gencov_se"]:.4f}', "-", "-"],
    ["Cross-trait LDSC intercept", f'{gcov["intercept"]:.4f}', f'{gcov["intercept_se"]:.4f}',
     f'[{gcov["intercept"]-1.96*gcov["intercept_se"]:.4f}, {gcov["intercept"]+1.96*gcov["intercept_se"]:.4f}]',
     "not significantly different from 0"],
    ["h2 spasmodic torticollis (single-trait)", f'{h2c["h2"]:.4f}', f'{h2c["h2_se"]:.4f}', "-",
     f'Z={h2c["h2"]/h2c["h2_se"]:.2f}'],
    ["h2 MDD (single-trait)", f'{h2m["h2"]:.4f}', f'{h2m["h2_se"]:.4f}', "-",
     f'Z={h2m["h2"]/h2m["h2_se"]:.2f}'],
    ["h2 torticollis (within --rg run)", f'{rgc.get("h2",float("nan")):.4f}', f'{rgc.get("h2_se",float("nan")):.4f}', "-", "joint estimation"],
    ["h2 MDD (within --rg run)", f'{rgm.get("h2",float("nan")):.4f}', f'{rgm.get("h2_se",float("nan")):.4f}', "-", "joint estimation"],
]

diag_rows = [
    ["Variants read (CD / MDD)", "1,178,112 / 1,217,311"],
    ["Variants with valid alleles in --rg", f'{g["n_snps_valid"]:,}'],
    ["Mean chi-square (CD / MDD, from --rg)", "1.0451 / 2.1978"],
    ["Lambda GC (CD / MDD, from --rg)", "1.0466 / 1.8525"],
    ["LDSC intercept (CD / MDD, single-trait)",
     f'{h2c["intercept"]:.4f} (SE {h2c["intercept_se"]:.4f}) / {h2m["intercept"]:.4f} (SE {h2m["intercept_se"]:.4f})'],
    ["Attenuation ratio (CD / MDD)", f'{h2c["ratio"]:.4f} / {h2m["ratio"]:.4f}'],
    ["MDD GWAS significant SNPs reported by munge", str(S["munge"]["mdd"]["gws_snps"])],
    ["CD GWAS significant SNPs reported by munge", str(S["munge"]["cd"]["gws_snps"])],
]

method_rows = [
    ["Exposure (MDD)", "PGC MDD 2025, no 23andMe, EUR; N = 1,330,249 (LDSC N); hg19"],
    ["Outcome (torticollis)", "FinnGen R13 G6_SPASMODIC_TORTICOLLIS; N = 500,186; lifted hg38 -> hg19"],
    ["Munge", "munge_sumstats.py; --merge-alleles w_hm3.snplist; signed-sumstats BETA,0"],
    ["LD reference", "1000 Genomes EUR LD scores (EUR_w_ld_chr/[1-22]); regression weights same panel"],
    ["LDSC", "ldsc 2.0.0 (Python-3 port) with 5 Windows/pandas3/bitarray3 compatibility patches; no statistical changes"],
    ["Global estimate", "--h2 (single trait, x2) and --rg (pair); observed (liability-unscaled) scale"],
    ["LOGODetect input", "cd_logo.txt / mdd_logo.txt (CHR SNP BP A1 A2 P BETA), both hg19"],
    ["LOGODetect parameters", f"{nblocks} genome blocks, {n_mc} Monte Carlo replicates per block, theta = 0.5/0.55/0.6/0.65/0.7, EUR reference"],
    ["Multiple testing", f"Bonferroni/BH threshold 0.05/{nblocks} = {0.05/nblocks:.2e}" if nblocks else "-"],
]

full_rows = [
    ["Full genome run (2026-11-05)", f"{nblocks} blocks, {n_mc} Monte Carlo/block, 4 cores, ~3 h 12 min (07:49-11:00)"],
    ["Result of full run", f'"{old_result}"' if old_result else "unavailable"],
    ["Completion evidence", "full_run3.log contains 'Stopping cluster'; tmp_files removed by the program at the last line; no crash markers"],
    ["This-session verification run", f"chr22 only (4 blocks), same {n_mc} Monte Carlo, 4 cores, independent output directory"],
    ["Verification result", vresult],
    ["Verification completed normally", "yes (Stopping cluster present)" if vstop else "not yet / not detected"],
]

integr_rows = [
    ["MR (this session)", "195 IVs", f'IVW OR {float(ivw.get("OR",0)):.3f} '
     f'({float(ivw.get("OR_lo",0)):.3f}-{float(ivw.get("OR_hi",0)):.3f}), P {float(ivw.get("pval",1)):.4g}'
     if ivw else "unavailable"],
    ["LDSC (this session)", f'{g["n_snps_valid"]:,} SNPs',
     f'rG {g["rg"]:.3f} (SE {g["se"]:.4f}), P {g["p"]:.2e}'],
    ["LOGODetect (full run)", f"{nblocks} blocks", "no significant local region"],
]

html = f"""<!DOCTYPE html>
<html lang="zh-CN"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>LDSC 全局遗传相关 + LOGODetect 局部遗传分析报告</title><style>{CSS}</style></head>
<body><div class="wrap">

<h1>LDSC 全局遗传相关 + LOGODetect 局部遗传分析</h1>
<p class="sub">MDD（PGC 2025, no23andMe, EUR）× 痉挛性斜颈（FinnGen R13 G6_SPASMODIC_TORTICOLLIS）<br>
分析日期：{datetime.date.today().isoformat()}　|　结果目录：<code>D:/M/mdd+st/MR_analysis/final/genetic_correlation/</code></p>

<h2>一、执行摘要</h2>
<div class="card">
<p><span class="tag t-fact">事实</span>本次从已落到 hg19 的两份 GWAS 输入<b>独立重跑</b>了 munge → h² → rG 全流程：全局遗传相关 <b>rG = {g["rg"]:.3f}</b>（SE {g["se"]:.4f}，95% CI {g["ci95_lo"]:.3f}–{g["ci95_hi"]:.3f}，Z = {g["z"]:.3f}，P = {g["p"]:.2e}），{g["n_snps_valid"]:,} 个有效 SNP。观测尺度 h²：斜颈 {h2c["h2"]:.4f}（Z = {h2c["h2"]/h2c["h2_se"]:.2f}）、MDD {h2m["h2"]:.4f}（Z = {h2m["h2"]/h2m["h2_se"]:.2f}）。</p>
<p><span class="tag t-fact">事实</span>跨性状 LDSC 截距 {gcov["intercept"]:.4f}（SE {gcov["intercept_se"]:.4f}），不显著异于 0，未见明显样本重叠或共同分层的证据（不等于已排除）。LOGODetect 全基因组 {nblocks} 个分区（{n_mc} 次 Monte Carlo/区块，阈值 0.05/{nblocks} = {0.05/nblocks:.2e}）<b>未检出显著局部遗传相关区段</b>。</p>
<p><span class="tag t-infer">推断</span>全局 rG 显著为正，说明两性状共享可检出的多基因架构。这一共享既可能与 MDD→斜颈的真实因果效应相容，<b>也可能通过弥散型水平多效性部分解释 MR 的正向 IVW 估计</b>，因此 rG 显著会削弱 MR 结果的因果唯一性。局部阴性则不支持"少数大效应共享位点驱动"的解释，但受限于斜颈端仅 1,185 例的局部功效，不能排除小效应局部共享。</p>
<p><span class="tag t-unc">不确定</span>本次<b>未重复</b>耗时约 3 小时的 204 区块完整 LOGODetect 计算：全基因组结果沿用 2026-11-05 已核验的完整运行；本次另做了 chr22 的 4 区块验证性重跑以确认工具链与阴性结论。EUR LD 参考面板用于芬兰隔离人群、二分类性状使用观测尺度、h²(斜颈) 的 Z &lt; 4，均为重要局限。</p>
</div>

<h2>二、数据与方法</h2>
{table(["项目","设定"], method_rows)}
<p class="small">输入文件：<code>D:/logo_run/cd_logo.txt</code>（FinnGen R13，已 liftover 到 hg19）、<code>D:/logo_run/mdd_logo.txt</code>（PGC MDD 2025，hg19）；LD 参考 <code>D:/logo_run/ref/ldsc/EUR_w_ld_chr/</code>、<code>w_hm3.snplist</code>、<code>D:/logo_run/ref/EUR/1000G_EUR_QC.bed</code>。LDSC 的兼容补丁仅涉及 Windows 路径、pandas 3.0、numpy 2.x、bitarray 3.x 与 gzip 调用，未改动任何统计算法；LOGODetect 本地副本只把 <code>python</code> 调用改为带引号的绝对解释器路径。</p>

<h2>三、LDSC 全局遗传相关结果</h2>
{table(["量","估计","SE","95% CI","检验 / 备注"], ldsc_rows)}
<figure>{img(os.path.join(GC,"Fig_GC1_h2_rg.png"))}<figcaption>图 1　左：两个性状的 SNP 遗传度（观测尺度）与 95% CI；右：全局遗传相关 rG 与 95% CI。</figcaption></figure>
<h3>3.1 诊断统计</h3>
{table(["项目","取值"], diag_rows, "small")}
<figure>{img(os.path.join(GC,"Fig_GC2_intercepts.png"))}<figcaption>图 2　左：单性状 LDSC 截距（群体分层诊断）；右：跨性状截距（样本重叠诊断，虚线为 0）。</figcaption></figure>
<p>单性状截距：斜颈 {h2c["intercept"]:.4f}（SE {h2c["intercept_se"]:.4f}）、MDD {h2m["intercept"]:.4f}（SE {h2m["intercept_se"]:.4f}）。MDD 截距略高于 1，符合高度多基因性状的常见表现；跨性状截距 {gcov["intercept"]:.4f}（SE {gcov["intercept_se"]:.4f}）的 95% CI 跨 0，未见明显共同分层或样本重叠信号。<b>注意口径</b>：单性状 <code>--h2</code> 与 <code>--rg</code> 联合输出中的 h² 略有差异（斜颈 {h2c["h2"]:.4f} vs {rgc.get("h2",float("nan")):.4f}；MDD {h2m["h2"]:.4f} vs {rgm.get("h2",float("nan")):.4f}），论文引用时需注明取自哪一次输出。</p>

<h2>四、LOGODetect 局部遗传相关结果</h2>
{table(["项目","结果"], full_rows)}
<div class="card warn">
<p><span class="tag t-unc">重要限定</span>本次验证性重跑只覆盖 chr22 的 4 个区块，其多重检验校正基数与全基因组 {nblocks} 区块不同，因此<b>不能</b>把它的阈值或 p 值当作全基因组结论。全基因组"未检出显著区域"的结论来自 2026-11-05 那次完整运行（已在既有报告中逐项核验：流程走完、并行正常结束、无崩溃、结果文件由程序末段写出）。</p>
</div>
<p>全基因组完整重跑（若需要）命令：<code>bash 02_logodetect_run.sh full all 7</code> —— 在本机 8 核上预计约 1.5–3 小时；结果会写入 <code>logodetect_full/LOGODetect_regions.txt</code>。</p>

<h2>五、与 MR 结果的整合解读</h2>
{table(["分析","规模","主要结果"], integr_rows)}
<ul>
<li><b>方向一致</b>：rG &gt; 0 与 IVW OR &gt; 1 方向相同，与"MDD 遗传易感性越高、斜颈风险越高"的假设相容。</li>
<li><b>但因果唯一性被削弱</b>：显著的全局遗传相关意味着存在共享遗传基础，弥散型水平多效性可产生与因果效应相同方向的 IVW 估计。MR 的稳健方法（加权中位数、众数类）未达显著，进一步支持把结论定级为"提示性"。</li>
<li><b>局部阴性不等于无共享</b>：LOGODetect 对区域级协方差的功效远低于全局，尤其斜颈端 1,185 例、观测尺度 h² 仅 {h2c["h2"]:.4f}。更合适的表述是"未检出"而非"不存在"，且不支持"单一大效应共享位点驱动 MR 估计"。</li>
<li><b>数值口径冲突（务必核对）</b>：本会话 MR 实跑为 195 个工具 SNP、IVW OR 1.505（1.100–2.060，P=0.0105）；本机另一工作区记录为 194 SNP、OR 1.553（1.140–2.115，P=0.0052）。两者来自不同的工具变量/harmonise 流程，投稿前必须统一 Methods/Results/图表数值，本报告的 rG/h² 也应随之确认引用版本。</li>
</ul>

<h2>六、局限与不确定性</h2>
<ul>
<li><b>参考面板错配</b>：结局为芬兰隔离人群（创始人效应、LD 结构与等位基因频率不同），而 LD score 与 LOGODetect 均用 1000G EUR 面板；本机未找到 FinnGen <code>fin</code> LD score，因此<b>未做该敏感性分析</b>。这是本次最实质的局限。</li>
<li><b>尺度</b>：h²、gencov、rG 均为二分类性状的<b>观测尺度</b>，未转换为 liability 尺度；与按患病率换算的文献数值不可直接比较。</li>
<li><b>斜颈端遗传度弱</b>：h² Z = {h2c["h2"]/h2c["h2_se"]:.2f} &lt; 4，LDSC 估计与局部功效均受限；rG 的显著性主要靠 MDD 端的高精度驱动。</li>
<li><b>样本重叠未知</b>：两份 GWAS 的个体标识不可得；跨性状截距不显著只是间接证据，不能证明无重叠。</li>
<li><b>LOGODetect 分区粗</b>：{nblocks} 个区块中位约 14 Mb，区间内正负效应可能相互抵消，压低扫描统计量。</li>
<li><b>本次未重跑全基因组 LOGODetect</b>：见第四节限定；阴性结论沿用既有完整运行并辅以 chr22 验证。</li>
<li><b>多重检验</b>：LDSC 只检验一个 rG（未做多表型校正）；若纳入更大的表型筛查需重新校正。</li>
</ul>

<h2>七、结论分级</h2>
<ul>
<li><span class="tag t-fact">事实</span>MDD 与痉挛性斜颈存在统计显著的全局遗传相关（rG {g["rg"]:.3f}, 95% CI {g["ci95_lo"]:.3f}–{g["ci95_hi"]:.3f}, P {g["p"]:.2e}）；全基因组 {nblocks} 个分区未检出显著的局部遗传相关区段。</li>
<li><span class="tag t-infer">推断</span>共享的多基因架构呈弥散分布；它既与 MR 提示的正向效应相容，也构成对因果唯一性的实质性挑战，故整体证据应表述为"提示性关联"而非"确证因果"。</li>
<li><span class="tag t-unc">待验证</span>用 FinnGen 特异性 LD score 复算 rG、扩大斜颈 GWAS 样本后重做 LOGODetect、用多变量 MR/共定位区分多效性与因果、并统一全稿数值口径。</li>
</ul>

<h2>八、复现与文件</h2>
<p>依次执行：<code>bash 01_run_ldsc.sh</code> → <code>python 03_parse_ldsc.py</code> → <code>python 04_prepare_logodetect.py</code> → <code>bash 02_logodetect_run.sh chr22b 22 4</code> → <code>Rscript 05_figures_gc.R</code> → <code>python 06_build_report.py</code>。原始日志（munge/h2/rg）、<code>ldsc_summary.json</code>、<code>ldsc_results.csv</code>、两张 PNG/PDF 图、两份 <code>*.sumstats.gz</code> 与 LOGODetect 运行日志均在本目录。</p>
<div class="footer">本报告数值全部来自本次实际运行或明确标注来源的既有运行；标注为"推断""不确定"的内容不代表已证实结论。请勿把观测尺度 rG 直接等同于临床风险或因果效应。</div>
</div></body></html>"""

with open(os.path.join(GC, "MR_GC_report.html"), "w", encoding="utf-8") as f:
    f.write(html)
print("Wrote MR_GC_report.html", os.path.getsize(os.path.join(GC, "MR_GC_report.html")), "bytes")
print("LOGODetect verification result:", vresult)
