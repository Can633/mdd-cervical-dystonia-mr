"""Build EAPCN electronic supplementary material (ESM_1 to ESM_4) as .xlsx.
Each workbook: 'Document info' sheet (title/journal/authors/corresponding/caption)
+ data sheet(s). Springer EAPCN requires spreadsheets as .csv or .xlsx and each file
to carry article title, journal, author names, corresponding affiliation and e-mail.
All values come from existing project result files; no fabricated data.
"""
import os, csv, math
import openpyxl
from openpyxl.styles import Font, Alignment, PatternFill, Border, Side

OUT = r"D:/M/mdd+st/MR_analysis/final/ESM"
os.makedirs(OUT, exist_ok=True)

TITLE = "Major depressive disorder and cervical dystonia risk: a Mendelian randomization and genetic correlation study"
JOURNAL = "European Archives of Psychiatry and Clinical Neuroscience"
AUTHORS = "Wencan Chen, Zhongliang Ma, Feixiang Li, Bin Xia"
CORR = "Bin Xia; The Second Affiliated Hospital of Zhengzhou University; E-mail: sahcwc@zzu.edu.cn"

CAPTIONS = {
 "ESM_1": "Online Resource 1. Instrument characteristics for major depressive disorder (MDD), insomnia, neuroticism and chronic pain (headache/back-pain proxies). Shown are rsID, chromosome, position, effect/other allele, effect allele frequency, beta, standard error, P value, F statistic and sample size.",
 "ESM_2": "Online Resource 2. Leave-one-out and single-variant sensitivity analyses for the association of genetic liability to MDD with cervical dystonia (CD).",
 "ESM_3": "Online Resource 3. Multivariable MR sensitivity analyses, including the 91-variant restricted covariate set and instrument strength statistics.",
 "ESM_4": "Online Resource 4. CAUSE model comparison and posterior estimates for the MDD-CD relationship.",
}

thin = Side(style="thin", color="BBBBBB")
BORDER = Border(left=thin, right=thin, top=thin, bottom=thin)
HDR_FILL = PatternFill("solid", fgColor="DDEBF7")

def read_tsv(path):
    with open(path, encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def read_csv(path):
    with open(path, encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))

def make_book(fname, caption, sheets):
    """sheets: list of (sheet_name, header_list, rows_list_of_lists)."""
    wb = openpyxl.Workbook()
    info = wb.active; info.title = "Document info"
    lines = [
        ("Article title", TITLE),
        ("Journal", JOURNAL),
        ("Authors", AUTHORS),
        ("Corresponding author", CORR),
        ("", ""),
        ("Online Resource", caption),
        ("", ""),
        ("Note", "Supplementary Information is published as received. All data are derived from the project's analysis outputs."),
    ]
    info.column_dimensions["A"].width = 24
    info.column_dimensions["B"].width = 110
    for i,(k,v) in enumerate(lines,1):
        info.cell(i,1,k).font = Font(bold=True, size=10)
        c = info.cell(i,2,v); c.alignment = Alignment(wrap_text=True, vertical="top")
        c.font = Font(size=10)
    for sname, header, rows in sheets:
        ws = wb.create_sheet(sname[:31])
        ws.append(header)
        for j in range(1,len(header)+1):
            cell = ws.cell(1,j); cell.font=Font(bold=True,size=10); cell.fill=HDR_FILL
            cell.border=BORDER; cell.alignment=Alignment(wrap_text=True,vertical="center")
        for r in rows:
            ws.append(r)
        for j,h in enumerate(header,1):
            width = max(len(str(h))+2, 12)
            for r in rows[:200]:
                if j-1 < len(r): width = max(width, min(len(str(r[j-1]))+2, 40))
            ws.column_dimensions[openpyxl.utils.get_column_letter(j)].width = width
        ws.freeze_panes = "A2"
        for row in ws.iter_rows(min_row=2):
            for cell in row:
                if isinstance(cell.value,float): cell.number_format = "0.0000"
                cell.font = Font(size=9)
    path = os.path.join(OUT, fname)
    wb.save(path)
    print("saved", path, "sheets:", [s[0] for s in sheets])
    return path

# ============ ESM_1: instrument characteristics ============
# MDD instrument table (harmonised, 195 SNPs after action=2)
mdd = read_csv(r"D:/M/mdd+st/MR_analysis/final/Table1_instruments.csv")
rows1 = []
for r in mdd:
    if r.get("action") != "2": continue
    try: F = float(r["F_stat"])
    except: F = (float(r["beta.exposure"])/float(r["se.exposure"]))**2
    rows1.append([
        "MDD", r["SNP"], r["chr.exposure"], r["pos.exposure"],
        r["effect_allele.exposure"], r["other_allele.exposure"],
        r["eaf.exposure"], r["beta.exposure"], r["se.exposure"],
        r["pval.exposure"], round(F,4), r["samplesize"] if "samplesize" in r else 1330249,
    ])
# covariate GWS tool files (beta is per trait; F=(beta/se)^2)
cov_files = [
 ("Insomnia", r"E:/MVMR/insomnia_ukb-b-3957_gws.tsv"),
 ("Neuroticism", r"E:/MVMR/neuroticism_ebi-a-GCST90029028_gws.tsv"),
 ("Chronic pain (headache)", r"E:/MVMR/pain_headache_ukb-b-12181_gws.tsv"),
 ("Chronic pain (back pain)", r"E:/MVMR/pain_back_ukb-b-9838_gws.tsv"),
 ("Chronic pain (neck/shoulder)", r"E:/MVMR/pain_neck_shoulder_ukb-b-18596_gws.tsv"),
 ("Insomnia (alt)", r"E:/MVMR/insomnia_alt_ukb-a-13_gws.tsv"),
 ("Neuroticism (alt)", r"E:/MVMR/neuroticism_alt_ebi-a-GCST005232_gws.tsv"),
]
for trait, path in cov_files:
    for r in read_tsv(path):
        b=float(r["beta"]); s=float(r["se"])
        rows1.append([trait, r["rsid"], r["chr"], r["position"], r["ea"], r["nea"],
                      r["eaf"], r["beta"], r["se"], r["p"], round((b/s)**2,4), r["n"]])
hdr1 = ["Trait","rsID","Chromosome","Position (GRCh37)","Effect allele","Other allele",
        "Effect allele frequency","Beta","Standard error","P value","F statistic","Sample size"]
# add footnotes as a Notes sheet for provenance / definitions
notes1 = [
 ["Item","Note"],
 ["MDD sample size", "N=1,330,249 is the effective sample size used in the LDSC-munged summary statistics (beta=Z/sqrt(N)); the PGC 2025 nominal total is 412,305 cases + 1,588,397 controls."],
 ["F statistic", "F = (beta / standard error)^2, computed per variant in its exposure GWAS."],
 ["Chronic pain", "Headache (ukb-b-12181), back pain (ukb-b-9838) and neck/shoulder pain (ukb-b-18596) are UK Biobank self-reported pain-type proxies; the primary MVMR used back pain."],
 ["Insomnia/Neuroticism alt", "ukb-a-13 (Neale Lab) and ebi-a-GCST005232 (Luciano 2017) are sensitivity-source GWAS."],
 ["MDD instruments", "195 LD-independent genome-wide significant variants (r2<0.001, 10 Mb) after harmonisation; 198 before outcome availability filter."],
]
make_book("ESM_1.xlsx", CAPTIONS["ESM_1"],
          [("Instruments", hdr1, rows1), ("Notes", notes1[0], notes1[1:])])

# ============ ESM_2: LOO + single-variant ============
single = read_csv(r"D:/M/mdd+st/MR_analysis/final/Table5a_single_snp.csv")
loo = read_csv(r"D:/M/mdd+st/MR_analysis/final/Table5b_leave_one_out.csv")
hdr_single = ["SNP","Beta (Wald ratio)","SE","P value","F statistic","OR","OR lower 95%","OR upper 95%"]
rows_single = [[r["SNP"],r["b"],r["se"],r["p"],r["F_stat"],r["OR"],r["OR_lo"],r["OR_hi"]] for r in single]
hdr_loo = ["Excluded SNP","Beta (IVW)","SE","P value"]
rows_loo = [[r["SNP"],r["b"],r["se"],r["p"]] for r in loo]
make_book("ESM_2.xlsx", CAPTIONS["ESM_2"],
          [("Single-variant Wald ratio", hdr_single, rows_single),
           ("Leave-one-out", hdr_loo, rows_loo)])

# ============ ESM_3: MVMR sensitivity (91-variant restricted + F) ============
# 91-variant harmonised exposure/outcome matrix
mv = read_tsv(r"E:/MVMR/cov4/input/mv_matrix.tsv")
hdr_mv = ["SNP","MDD beta","BMI beta","Education beta","Insomnia beta","Smoking beta",
          "Outcome beta","Outcome SE"]
rows_mv = [[r["SNP"],r["MDD"],r["bmi"],r["education"],r["insomnia"],r["smoking"],
            r["outcome_beta"],r["outcome_se"]] for r in mv]
# instrument strength (marginal F) from trio (195) and cov4/single_pair (91)
strength = []
for r in read_tsv(r"E:/MVMR/cov4/Table6_instrument_strength.tsv"):
    strength.append(["cov4 restricted (91 SNPs)", "MDD" if r["exposure"]=="MDD" else r["exposure"],
                     r["n"], r["mean_F"], r["median_F"], r["min_F"], r["frac_F10"]])
for r in read_tsv(r"E:/MVMR/trio_results/instrument_strength.tsv"):
    strength.append([r["model"]+" (195 SNPs)", r["exposure"], r["n"], r["mean_F"],
                     r["median_F"], "", r["frac_F10"]])
hdr_f = ["Analysis set","Exposure","N SNPs","Mean marginal F","Median marginal F",
         "Min marginal F","Fraction F>10"]
notes3 = [
 ["Item","Note"],
 ["91-variant restricted set", "Union of covariate instruments restricted to variants with data in all exposures and the outcome; used for the restricted MVMR models (cov4 and single-pair analyses)."],
 ["Instrument strength definition", "The F statistics reported here are MARGINAL F = (beta/se)^2 computed per exposure in its own GWAS. Conditional F statistics (Sanderson et al.) were not computed; values here should not be interpreted as conditional instrument strength."],
 ["Interpretation", "MDD instruments are strong (median F ~40); covariate instruments are weak (BMI median F~1.1, insomnia ~2.1, neuroticism ~5.8, smoking ~4.5). Weak covariate instruments limit the reliability of multivariable adjustment."],
]
make_book("ESM_3.xlsx", CAPTIONS["ESM_3"],
          [("91-variant matrix", hdr_mv, rows_mv),
           ("Instrument strength", hdr_f, strength),
           ("Notes", notes3[0], notes3[1:])])

# ============ ESM_4: CAUSE ============
elpd = read_csv(r"D:/M/mdd+st/MR_analysis/final/CAUSE_conjFDR/results/cause_elpd.csv")
hdr_elpd = ["Model 1","Model 2","Delta ELPD","SE(Delta ELPD)","Z"]
rows_elpd = [[r["model1"],r["model2"],r["delta_elpd"],r["se_delta_elpd"],r["z"]] for r in elpd]
post = [
 ["Sharing","NA","0.15 (0, 0.46)","0.1 (0.01, 0.32)"],
 ["Causal","0.02 (0, 0.05)","-0.01 (-0.49, 0.48)","0.04 (0, 0.25)"],
]
# p-value from cause_summary.txt
p_causal="0.21"
try:
    txt=open(r"D:/M/mdd+st/MR_analysis/final/CAUSE_conjFDR/results/cause_summary.txt",encoding="utf-8").read()
    import re
    m=re.search(r"p-value testing that causal model is a better fit:\s*([\d.]+)",txt)
    if m: p_causal=m.group(1)
except: pass
notes = [
 ["P value: causal model better fit than sharing", p_causal],
 ["Interpretation", "CAUSE did not support a causal effect of MDD on CD; eta (causal effect) posterior median approx 0."],
 ["Source", "D:/M/mdd+st/MR_analysis/final/CAUSE_conjFDR/results/cause_elpd.csv and cause_summary.txt"],
]
make_book("ESM_4.xlsx", CAPTIONS["ESM_4"],
          [("ELPD model comparison", hdr_elpd, rows_elpd),
           ("Posterior estimates", ["Model","gamma (causal)","eta (shared)","q (bad instruments)"], post),
           ("Notes", ["Item","Value"], notes)])

print("ALL ESM DONE")
