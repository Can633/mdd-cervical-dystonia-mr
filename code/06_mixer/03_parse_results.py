"""Parse MiXeR results from fit JSON (test stdout parsed separately due to Windows segfault on save)."""
import json, os, re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib_venn import venn2

R = r"D:/M/mdd+st/MR_analysis/final/MiXeR/results"
def load(n):
    p = os.path.join(R, n + ".json")
    return json.load(open(p)) if os.path.isfile(p) else None

mdd, cd, bi = load("mdd.fit"), load("cd.fit"), load("mdd_vs_cd.fit")
out = []
def add(cat, k, v): out.append(f"{cat}\t{k}\t{v}")

for name, d in [("fit1_MDD", mdd), ("fit1_CD", cd)]:
    if not d: continue
    p = d["params"]; ci = d.get("ci", {})
    add(name,"pi",p["pi"] if not isinstance(p["pi"],list) else p["pi"][0]); add(name,"pi_CI",ci.get("pi","NA"))
    add(name,"nc_causal_variants",ci.get("nc","NA")); add(name,"nc_CI",ci.get("nc@p9","NA"))
    add(name,"h2",ci.get("h2","NA")); add(name,"sig2_zero",p["sig2_zero"] if not isinstance(p["sig2_zero"],list) else p["sig2_zero"][0])
    fun = d["optimize"][0][1]["fun"]; add(name,"cost",fun)

if bi:
    p = bi["params"]; ci = bi.get("ci",{})
    add("fit2","pi_trait1_unique",p["pi"][0]); add("fit2","pi_trait2_unique",p["pi"][1])
    add("fit2","pi_shared",p["pi"][2]); add("fit2","rho_beta",p["rho_beta"])
    add("fit2","rho_zero",p["rho_zero"]); add("fit2","sig2_beta",p["sig2_beta"])
    add("fit2","sig2_zero",p["sig2_zero"])
    add("fit2","h2_T1",ci.get("h2_T1","NA")); add("fit2","h2_T2",ci.get("h2_T2","NA"))
    add("fit2","rho_beta_CI",ci.get("rho_beta","NA")); add("fit2","rho_zero_CI",ci.get("rho_zero","NA"))
    add("fit2","cost",bi["optimize"][0][1]["fun"])

# parse test stdout (segfault before json save, but numbers are printed)
for tag, fn, pats in [
    ("test1_MDD","mdd.test.stdout2",{"cost_n":r"cost_n:\s*([\d.]+)","cost_df":r"cost_df:\s*([\d.]+)","cost":r"\bcost:\s*([\d.]+)"}),
    ("test1_CD","cd.test.stdout2",{"cost_n":r"cost_n:\s*([\d.]+)","cost_df":r"cost_df:\s*([\d.]+)","cost":r"\bcost:\s*([\d.]+)"}),
    ("test2","mdd_vs_cd.test.stdout2",{"cost_n":r"cost_n:\s*([\d.]+)","cost_df":r"cost_df:\s*([\d.]+)","cost":r"\bcost:\s*([\d.]+)"})]:
    fp = os.path.join(R,fn)
    if not os.path.isfile(fp): continue
    txt = open(fp,encoding="utf-8",errors="replace").read()
    for k,pat in pats.items():
        ms = re.findall(pat,txt)
        if ms: add(tag,k,ms[-1])   # last = final fitted model

open(os.path.join(R,"MiXeR_summary.tsv"),"w").write("\n".join(out)+"\n")
print("\n".join(out))

# Venn diagram: use causal variant counts (nc) from univariate fits vs shared from fit2
# MiXeR convention: shared = pi[2] fraction; unique = pi[0], pi[1]
if bi:
    pi = np.array(bi["params"]["pi"],dtype=float)
    fig,ax = plt.subplots(figsize=(7,5.5))
    v = venn2(subsets=(pi[0],pi[1],pi[2]),
              set_labels=("MDD","Cervical dystonia"), ax=ax)
    for id_,val in [("10",pi[0]),("01",pi[1]),("11",pi[2])]:
        lbl = v.get_label_by_id(id_)
        if lbl: lbl.set_text(f"{val:.5f}")
    ax.set_title("MiXeR: polygenic overlap (pi proportions, not to scale)",fontsize=11)
    plt.tight_layout()
    for ext in ["png","pdf"]:
        fig.savefig(os.path.join(R,f"Fig_MiXeR_venn.{ext}"),dpi=200)
    # clean bar chart of the three components (avoids overlapping tiny labels)
    fig2, ax2 = plt.subplots(figsize=(7,3.5))
    cats = ["MDD unique", "Shared", "CD unique"]
    vals = [pi[0], pi[2], pi[1]]
    bars = ax2.barh(cats, vals, color=["#E8737A","#C9A063","#7FB77E"])
    ax2.set_xlabel("pi (fraction of causal variants)")
    ax2.set_title("MiXeR bivariate: causal variant components")
    for b, vv in zip(bars, vals):
        ax2.text(vv*1.02, b.get_y()+b.get_height()/2, f"{vv:.5f}", va="center", fontsize=10)
    ax2.set_xlim(0, pi[0]*1.35)
    plt.tight_layout()
    for ext in ["png","pdf"]:
        fig2.savefig(os.path.join(R,f"Fig_MiXeR_components.{ext}"),dpi=200)
    print("Venn + components saved")
print("DONE")
