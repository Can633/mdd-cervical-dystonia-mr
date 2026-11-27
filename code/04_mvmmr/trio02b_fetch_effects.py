"""Fetch each covariate's effects for union SNPs via per-SNP concurrent API calls (validated method)."""
import json, time, csv, urllib.request, urllib.parse, os
from concurrent.futures import ThreadPoolExecutor, as_completed

TOKEN = "eyJhbGciOiJSUzI1NiIsImtpZCI6ImFwaS1qd3QiLCJ0eXAiOiJKV1QifQ.eyJpc3MiOiJhcGkub3Blbmd3YXMuaW8iLCJhdWQiOiJhcGkub3Blbmd3YXMuaW8iLCJzdWIiOiI5ODEzMzQ2ODZAcXEuY29tIiwiaWF0IjoxNzk1NTg3MTIyLCJleHAiOjE3OTY3OTY3MjJ9.QPaSV_vvlqxe8-5kOYXgybef-cvtnhwgVL13UBK9k4eRPIEKFn6NgDrhgsdnWJrrFFwE46YUhychthKepeDJkiTSB9y88Yzx_4ObN0dQqD7mfGu2WU35numwzT0t7Tw6F10PKf0LOd6fZhT8lFq9HMgTHTTROelJg0SRYu9Q7GjCP5lkMUncO09O7Xu38vcPlFqAZVbxpv2IZhXfRA_K-4YUjX0-ekU8a2ULQqZF9vdcVCIvXchY74p4m0BeV6b35TEvljwzJAVJAkmrAYq95W0vR2z1ppOG7DdjNpy4OdFxYl1w6Ztcvq6VHa1m40A7VrESRDcSIZyiW0mTNLzLeQ"
BASE = "https://api.opengwas.io/api"
def post(path, params=None, timeout=60):
    url = BASE + path + "?" + urllib.parse.urlencode(params or {})
    req = urllib.request.Request(url, data=b"", method="POST", headers={"Authorization":"Bearer "+TOKEN})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.loads(r.read().decode("utf-8"))

OUT = "E:/MVMR"
IN = OUT + "/trio_input"
COV = {
    "insomnia":"ukb-b-3957", "insomnia_alt":"ukb-a-13",
    "neuroticism":"ebi-a-GCST90029028", "neuroticism_alt":"ebi-a-GCST005232",
    "pain_headache":"ukb-b-12181", "pain_back":"ukb-b-9838", "pain_neck_shoulder":"ukb-b-18596",
}

# union SNPs from MDD own instruments
def read_tsv(fn):
    with open(fn, encoding="utf-8") as f: return list(csv.DictReader(f, delimiter="\t"))
mdd = read_tsv("D:/M/mdd+st/MR_analysis/tmp/exposure_full.tsv")
union = set(r["rsid"] for r in mdd if r.get("rsid"))
# add covariate own GWS SNPs
for gid in COV.values():
    fn = None
    for label,g in COV.items():
        if g==gid:
            # find file
            pass
import glob
for fn in glob.glob(OUT+"/*_gws.tsv"):
    for r in read_tsv(fn):
        if r.get("rsid"): union.add(r["rsid"])
union = sorted(union)
print("Union SNPs:", len(union), flush=True)

def fetch_one(gid, snp):
    for attempt in range(3):
        try:
            r = post("/associations", {"id":gid,"variant":snp,"align_alleles":1,
                     "palindromes":1,"maf_threshold":0.3}, timeout=60)
            if r:
                x = r[0]
                b,se = x.get("beta"), x.get("se")
                if b is not None and se is not None:
                    return snp, {"beta":b,"se":se,"eaf":x.get("eaf"),
                                 "ea":x.get("ea"),"nea":x.get("nea"),"p":x.get("p"),"n":x.get("n")}
            return snp, None
        except Exception:
            time.sleep(1+attempt)
    return snp, None

def extract(gid, snps, workers=10):
    res={}; t=time.time()
    with ThreadPoolExecutor(max_workers=workers) as ex:
        futs={ex.submit(fetch_one,gid,s):s for s in snps}
        done=0
        for f in as_completed(futs):
            s,v=f.result()
            if v: res[s]=v
            done+=1
            if done%100==0: print(f"  {gid}: {done}/{len(snps)} ({round(time.time()-t,0)}s)",flush=True)
    return res

summary={}
for label,gid in COV.items():
    print(f"=== {label} ({gid}) ===", flush=True)
    res=extract(gid, union, workers=10)
    summary[label]={"id":gid,"n_fetched":len(res)}
    fn=f"{IN}/api_effects_{label}.tsv"
    with open(fn,"w",newline="",encoding="utf-8") as f:
        w=csv.writer(f,delimiter="\t")
        w.writerow(["SNP","beta","se","eaf","ea","nea","p","n"])
        for s,v in res.items():
            w.writerow([s,v["beta"],v["se"],v.get("eaf"),v.get("ea"),v.get("nea"),v.get("p"),v.get("n")])
    print(f"  -> {len(res)} SNPs -> {fn}", flush=True)

json.dump(summary, open(f"{IN}/api_fetch_summary.json","w"), indent=2)
print("DONE", flush=True)
