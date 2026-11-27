"""Build MVMR input for trio (insomnia/neuroticism/pain) with multiple pain proxies.
Fetch each exposure's effects on the union instrument set via OpenGWAS associations API.
"""
import json, csv, os, urllib.request, urllib.parse, time

TOKEN = "eyJhbGciOiJSUzI1NiIsImtpZCI6ImFwaS1qd3QiLCJ0eXAiOiJKV1QifQ.eyJpc3MiOiJhcGkub3Blbmd3YXMuaW8iLCJhdWQiOiJhcGkub3Blbmd3YXMuaW8iLCJzdWIiOiI5ODEzMzQ2ODZAcXEuY29tIiwiaWF0IjoxNzk1NTg3MTIyLCJleHAiOjE3OTY3OTY3MjJ9.QPaSV_vvlqxe8-5kOYXgybef-cvtnhwgVL13UBK9k4eRPIEKFn6NgDrhgsdnWJrrFFwE46YUhychthKepeDJkiTSB9y88Yzx_4ObN0dQqD7mfGu2WU35numwzT0t7Tw6F10PKf0LOd6fZhT8lFq9HMgTHTTROelJg0SRYu9Q7GjCP5lkMUncO09O7Xu38vcPlFqAZVbxpv2IZhXfRA_K-4YUjX0-ekU8a2ULQqZF9vdcVCIvXchY74p4m0BeV6b35TEvljwzJAVJAkmrAYq95W0vR2z1ppOG7DdjNpy4OdFxYl1w6Ztcvq6VHa1m40A7VrESRDcSIZyiW0mTNLzLeQ"
BASE = "https://api.opengwas.io/api"
def post(path, params=None, timeout=180):
    url = BASE + path + "?" + urllib.parse.urlencode(params or {})
    req = urllib.request.Request(url, data=b"", method="POST", headers={"Authorization":"Bearer "+TOKEN})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.loads(r.read().decode("utf-8"))

OUT = "E:/MVMR"
IN = OUT + "/trio_input"
os.makedirs(IN, exist_ok=True)

def read_tsv(fn):
    with open(fn, encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def load_gws(fn, rskey="rsid"):
    d = {}
    for r in read_tsv(fn):
        rs = r.get(rskey) or ""
        if not rs or r.get("beta") in (None,"") or r.get("se") in (None,""): continue
        d[rs] = {"SNP":rs, "b":r["beta"], "se":r["se"], "eaf":r.get("eaf"),
                 "ea":r.get("ea"), "nea":r.get("nea"), "p":r.get("p")}
    return d

# exposures: MDD + covariates (multiple pain proxies)
EXPOSURES = {
    "MDD": None,  # loaded from local
    "insomnia": "E:/MVMR/insomnia_ukb-b-3957_gws.tsv",
    "insomnia_alt": "E:/MVMR/insomnia_alt_ukb-a-13_gws.tsv",
    "neuroticism": "E:/MVMR/neuroticism_ebi-a-GCST90029028_gws.tsv",
    "neuroticism_alt": "E:/MVMR/neuroticism_alt_ebi-a-GCST005232_gws.tsv",
    "pain_headache": "E:/MVMR/pain_headache_ukb-b-12181_gws.tsv",
    "pain_back": "E:/MVMR/pain_back_ukb-b-9838_gws.tsv",
    "pain_neck_shoulder": "E:/MVMR/pain_neck_shoulder_ukb-b-18596_gws.tsv",
}
GWASID = {
    "insomnia":"ukb-b-3957", "insomnia_alt":"ukb-a-13",
    "neuroticism":"ebi-a-GCST90029028", "neuroticism_alt":"ebi-a-GCST005232",
    "pain_headache":"ukb-b-12181", "pain_back":"ukb-b-9838", "pain_neck_shoulder":"ukb-b-18596",
}

# MDD
mdd_rows = read_tsv("D:/M/mdd+st/MR_analysis/tmp/exposure_full.tsv")
own = {"MDD":{}}
for r in mdd_rows:
    rs = r.get("rsid") or ""
    if not rs: continue
    own["MDD"][rs] = {"SNP":rs,"b":r["beta"],"se":r["standard_error"],
                      "eaf":r["effect_allele_frequency"],"ea":r["effect_allele"],
                      "nea":r["other_allele"],"p":r["p_value"]}
for label,fn in EXPOSURES.items():
    if label != "MDD":
        own[label] = load_gws(fn)
    print(f"{label:20s} own GWS={len(own[label])}", flush=True)

# union instrument set
union = set()
for d in own.values(): union |= set(d)
print("Union instruments:", len(union), flush=True)

# fetch associations for missing pairs
def fetch(gwasid, snps):
    out = {}
    B = 100
    snps = sorted(snps)
    for i in range(0, len(snps), B):
        batch = snps[i:i+B]
        for attempt in range(3):
            try:
                r = post("/associations", {"id":gwasid, "variant":",".join(batch),
                         "align_alleles":1, "palindromes":1, "maf_threshold":0.3}, timeout=180)
                for x in r:
                    rs = x.get("rsid") or x.get("variant") or x.get("id")
                    if rs and x.get("beta") is not None and x.get("se") is not None:
                        out[rs] = {"SNP":rs,"b":x["beta"],"se":x["se"],"eaf":x.get("eaf"),
                                   "ea":x.get("ea") or x.get("effect_allele"),
                                   "nea":x.get("nea") or x.get("other_allele"),"p":x.get("p")}
                break
            except Exception as e:
                if attempt==2: print(f"   batch {i//B} FAIL {str(e)[:80]}", flush=True)
                time.sleep(1)
        if (i//B)%10==0: print(f"   {gwasid} {i}/{len(snps)}", flush=True)
    return out

effects = {}
for label in EXPOSURES:
    if label == "MDD":
        effects[label] = own[label]
        continue
    missing = [s for s in union if s not in own[label]]
    print(f"Fetching {label} ({GWASID[label]}) for {len(missing)} extra SNPs...", flush=True)
    extra = fetch(GWASID[label], missing)
    merged = dict(own[label])
    for rs,v in extra.items():
        vv=dict(v); vv["SNP"]=rs; merged[rs]=vv
    effects[label]=merged
    print(f"   -> coverage {len(merged)}/{len(union)}", flush=True)

# write per-exposure effect tables
for label,d in effects.items():
    fn=f"{IN}/exp_{label}.tsv"
    with open(fn,"w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=["SNP","b","se","eaf","ea","nea","p"],delimiter="\t",extrasaction="ignore")
        w.writeheader()
        for rs in sorted(d): w.writerow(d[rs])

json.dump({"union_n":len(union),"coverage":{k:len(v) for k,v in effects.items()}},
          open(f"{IN}/build_summary.json","w"),indent=2)
print("DONE effects", flush=True)
