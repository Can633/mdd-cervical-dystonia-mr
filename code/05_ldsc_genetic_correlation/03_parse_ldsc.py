# -*- coding: utf-8 -*-
"""Parse LDSC logs into structured, citable tables."""
import os, re, json, csv, datetime

OUT = os.path.dirname(os.path.abspath(__file__))

def read(name):
    with open(os.path.join(OUT, name), encoding="utf-8", errors="replace") as f:
        return f.read()

def one(pattern, text, cast=float, default=None):
    m = re.search(pattern, text)
    if not m:
        return default
    try:
        return cast(m.group(1))
    except Exception:
        return default

def pair(pattern, text):
    """returns (estimate, se) for 'X: 0.0032 (0.0009)'"""
    m = re.search(pattern, text)
    if not m:
        return (None, None)
    return (float(m.group(1)), float(m.group(2)))

h2cd  = read("h2_cd.log")
h2mdd = read("h2_mdd.log")
rglog = read("rg_cd_mdd.log")
mcd   = read("munge_cd.log")
mmdd  = read("munge_mdd.log")

def h2_block(t):
    h2, h2se = pair(r"Total Observed scale h2:\s*([-\d.]+)\s*\(([\d.]+)\)", t)
    ic, icse = pair(r"Intercept:\s*([-\d.]+)\s*\(([\d.]+)\)", t)
    return {
        "h2": h2, "h2_se": h2se,
        "lambda_gc": one(r"Lambda GC:\s*([\d.]+)", t),
        "mean_chi2": one(r"Mean Chi\^2:\s*([\d.]+)", t),
        "intercept": ic, "intercept_se": icse,
        "ratio": one(r"Ratio:\s*([-\d.]+)", t),
        "ratio_se": one(r"Ratio:\s*[-\d.]+\s*\(([\d.]+)\)", t),
        "n_snps_after_merge": one(r"After merging with regression SNP LD,\s*([\d]+)\s+SNPs remain", t, int),
    }

single = {"cd": h2_block(h2cd), "mdd": h2_block(h2mdd)}

# --- rg run: two h2 blocks, genetic covariance, correlation ---
blocks = re.split(r"Heritability of phenotype", rglog)
rg_h2 = {}
for b in blocks[1:]:
    key = "cd" if b.strip().startswith("1\n") or b.strip().startswith("1\r") else "mdd"
    d = h2_block(b)
    rg_h2[key] = d

gcov, gcov_se = pair(r"Total Observed scale gencov:\s*([-\d.]+)\s*\(([\d.]+)\)", rglog)
gci, gci_se   = pair(r"Intercept:\s*([-\d.]+)\s*\(([\d.]+)\)", rglog.split("Genetic Covariance")[-1])
rg   = one(r"Genetic Correlation:\s*([-\d.]+)", rglog)
rgse = one(r"Genetic Correlation:\s*[-\d.]+\s*\(([\d.]+)\)", rglog)
z    = one(r"Z-score:\s*([-\d.]+)", rglog)
p    = one(r"P:\s*([\d.eE+-]+)", rglog, float)
nvalid = one(r"([\d]+)\s+SNPs with valid alleles", rglog, int)
ci_lo, ci_hi = (rg - 1.96 * rgse, rg + 1.96 * rgse) if rg is not None and rgse else (None, None)

result = {
    "analysis_date": datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
    "exposure": "Major depressive disorder (PGC 2025, no23andMe, EUR)",
    "outcome": "Spasmodic torticollis (FinnGen R13 G6_SPASMODIC_TORTICOLLIS)",
    "inputs": {
        "cd_logo": "D:/logo_run/cd_logo.txt (hg19-lifted)",
        "mdd_logo": "D:/logo_run/mdd_logo.txt (hg19)",
        "ld_score_reference": "D:/logo_run/ref/ldsc/EUR_w_ld_chr/",
        "merge_alleles": "D:/logo_run/ref/ldsc/w_hm3.snplist",
        "N_cd": 500186, "N_mdd": 1330249,
        "ldsc_version": "2.0.0 (Windows/pandas3/bitarray3 compatibility patches, statistics unchanged)",
    },
    "munge": {
        "cd": {"n_written": one(r"Writing summary statistics for\s*([\d]+)\s+SNPs", mcd, int),
               "n_nonmissing": one(r"\((\d+) with nonmissing beta\)", mcd, int),
               "mean_chi2": one(r"Mean chi\^2 =\s*([\d.]+)", mcd),
               "lambda_gc": one(r"Lambda GC =\s*([\d.]+)", mcd),
               "gws_snps": one(r"(\d+) Genome-wide significant SNPs", mcd, int)},
        "mdd": {"n_written": one(r"Writing summary statistics for\s*([\d]+)\s+SNPs", mmdd, int),
                "n_nonmissing": one(r"\((\d+) with nonmissing beta\)", mmdd, int),
                "mean_chi2": one(r"Mean chi\^2 =\s*([\d.]+)", mmdd),
                "lambda_gc": one(r"Lambda GC =\s*([\d.]+)", mmdd),
                "gws_snps": one(r"(\d+) Genome-wide significant SNPs", mmdd, int)},
    },
    "h2_single_trait": single,
    "h2_in_rg_run": rg_h2,
    "genetic_covariance": {
        "gencov": gcov, "gencov_se": gcov_se,
        "intercept": gci, "intercept_se": gci_se,
        "mean_z1z2": one(r"Mean z1\*z2:\s*([-\d.]+)", rglog),
    },
    "genetic_correlation": {
        "rg": rg, "se": rgse, "z": z, "p": p,
        "ci95_lo": ci_lo, "ci95_hi": ci_hi,
        "n_snps_valid": nvalid,
        "h2_z_cd": (rg_h2.get("cd", {}).get("h2") or 0) / (rg_h2.get("cd", {}).get("h2_se") or 1),
        "h2_z_mdd": (rg_h2.get("mdd", {}).get("h2") or 0) / (rg_h2.get("mdd", {}).get("h2_se") or 1),
    },
}

with open(os.path.join(OUT, "ldsc_summary.json"), "w", encoding="utf-8") as f:
    json.dump(result, f, indent=2, ensure_ascii=False)

rows = [
    ("rg", "Genetic correlation (observed scale)", rg, rgse, ci_lo, ci_hi, z, p, nvalid),
    ("gencov", "Genetic covariance (observed scale)", gcov, gcov_se, None, None, None, None, None),
    ("h2_cd_single", "h2 CD, single-trait --h2", single["cd"]["h2"], single["cd"]["h2_se"], None, None,
     single["cd"]["h2"]/single["cd"]["h2_se"] if single["cd"]["h2_se"] else None, None, single["cd"]["n_snps_after_merge"]),
    ("h2_mdd_single", "h2 MDD, single-trait --h2", single["mdd"]["h2"], single["mdd"]["h2_se"], None, None,
     single["mdd"]["h2"]/single["mdd"]["h2_se"] if single["mdd"]["h2_se"] else None, None, single["mdd"]["n_snps_after_merge"]),
    ("h2_cd_in_rg", "h2 CD, within --rg run", rg_h2.get("cd",{}).get("h2"), rg_h2.get("cd",{}).get("h2_se"), None, None, None, None, None),
    ("h2_mdd_in_rg", "h2 MDD, within --rg run", rg_h2.get("mdd",{}).get("h2"), rg_h2.get("mdd",{}).get("h2_se"), None, None, None, None, None),
]
with open(os.path.join(OUT, "ldsc_results.csv"), "w", encoding="utf-8-sig", newline="") as f:
    w = csv.writer(f)
    w.writerow(["id","quantity","estimate","se","ci95_lo","ci95_hi","z","p","n_snps"])
    for r in rows:
        w.writerow(["" if v is None else v for v in r])

g = result["genetic_correlation"]
print("rg = %.4f (SE %.4f), 95%% CI [%.4f, %.4f], Z = %.3f, P = %.3g" %
      (g["rg"], g["se"], g["ci95_lo"], g["ci95_hi"], g["z"], g["p"]))
print("h2 CD  = %.4f (SE %.4f), Z = %.2f" % (single["cd"]["h2"], single["cd"]["h2_se"], single["cd"]["h2"]/single["cd"]["h2_se"]))
print("h2 MDD = %.4f (SE %.4f), Z = %.2f" % (single["mdd"]["h2"], single["mdd"]["h2_se"], single["mdd"]["h2"]/single["mdd"]["h2_se"]))
print("valid SNPs =", g["n_snps_valid"])
print("Wrote ldsc_summary.json / ldsc_results.csv")
