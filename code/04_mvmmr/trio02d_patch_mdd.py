"""Patch: add MDD instrument SNPs' effects to 4 exposures fetched with incomplete union."""
import json, time, csv, urllib.request, urllib.parse
from concurrent.futures import ThreadPoolExecutor, as_completed
TOKEN="eyJhbGciOiJSUzI1NiIsImtpZCI6ImFwaS1qd3QiLCJ0eXAiOiJKV1QifQ.eyJpc3MiOiJhcGkub3Blbmd3YXMuaW8iLCJhdWQiOiJhcGkub3Blbmd3YXMuaW8iLCJzdWIiOiI5ODEzMzQ2ODZAcXEuY29tIiwiaWF0IjoxNzk1NTg3MTIyLCJleHAiOjE3OTY3OTY3MjJ9.QPaSV_vvlqxe8-5kOYXgybef-cvtnhwgVL13UBK9k4eRPIEKFn6NgDrhgsdnWJrrFFwE46YUhychthKepeDJkiTSB9y88Yzx_4ObN0dQqD7mfGu2WU35numwzT0t7Tw6F10PKf0LOd6fZhT8lFq9HMgTHTTROelJg0SRYu9Q7GjCP5lkMUncO09O7Xu38vcPlFqAZVbxpv2IZhXfRA_K-4YUjX0-ekU8a2ULQqZF9vdcVCIvXchY74p4m0BeV6b35TEvljwzJAVJAkmrAYq95W0vR2z1ppOG7DdjNpy4OdFxYl1w6Ztcvq6VHa1m40A7VrESRDcSIZyiW0mTNLzLeQ"
BASE="https://api.opengwas.io/api"
def post(path,params=None,timeout=60):
    url=BASE+path+"?"+urllib.parse.urlencode(params or {})
    req=urllib.request.Request(url,data=b"",method="POST",headers={"Authorization":"Bearer "+TOKEN})
    with urllib.request.urlopen(req,timeout=timeout) as r: return json.loads(r.read().decode("utf-8"))
IN="E:/MVMR/trio_input"
COV={"neuroticism_alt":"ebi-a-GCST005232","pain_headache":"ukb-b-12181",
     "pain_back":"ukb-b-9838","pain_neck_shoulder":"ukb-b-18596"}
mdd_snps=[]
with open("D:/M/mdd+st/MR_analysis/tmp/exposure_full.tsv",encoding="utf-8") as f:
    for r in csv.DictReader(f,delimiter="\t"):
        if r.get("rsid"): mdd_snps.append(r["rsid"])
def fetch_one(gid,snp):
    for attempt in range(3):
        try:
            r=post("/associations",{"id":gid,"variant":snp,"align_alleles":1,"palindromes":1,"maf_threshold":0.3},timeout=60)
            if r:
                x=r[0]; b,se=x.get("beta"),x.get("se")
                if b is not None and se is not None:
                    return snp,{"beta":b,"se":se,"eaf":x.get("eaf"),"ea":x.get("ea"),"nea":x.get("nea"),"p":x.get("p"),"n":x.get("n")}
            return snp,None
        except Exception: time.sleep(1+attempt)
    return snp,None
for nm,gid in COV.items():
    fn=f"{IN}/api_effects_{nm}.tsv"
    existing={}
    with open(fn,encoding="utf-8") as f:
        for r in csv.DictReader(f,delimiter="\t"): existing[r["SNP"]]=r
    need=[s for s in mdd_snps if s not in existing]
    print(f"{nm}: existing={len(existing)}, patching {len(need)} MDD SNPs",flush=True)
    res={}
    with ThreadPoolExecutor(max_workers=10) as ex:
        futs={ex.submit(fetch_one,gid,s):s for s in need}
        done=0
        for f in as_completed(futs):
            s,v=f.result()
            if v:
                res[s]=[s,v["beta"],v["se"],v.get("eaf"),v.get("ea"),v.get("nea"),v.get("p"),v.get("n")]
            done+=1
            if done%50==0: print(f"  {gid}: {done}/{len(need)}",flush=True)
    with open(fn,"w",newline="",encoding="utf-8") as f:
        w=csv.writer(f,delimiter="\t"); w.writerow(["SNP","beta","se","eaf","ea","nea","p","n"])
        for s,v in existing.items():
            w.writerow([v["SNP"],v["beta"],v["se"],v.get("eaf"),v.get("ea"),v.get("nea"),v.get("p"),v.get("n")])
        for s,row in res.items(): w.writerow(row)
    newcover=sum(1 for s in mdd_snps if s in existing or s in res)
    print(f"  -> MDD coverage now {newcover}/198, file lines {len(existing)+len(res)}",flush=True)
print("DONE",flush=True)
