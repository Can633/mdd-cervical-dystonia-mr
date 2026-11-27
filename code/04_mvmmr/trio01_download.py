"""Download all candidate insomnia/neuroticism/pain GWAS GWS instruments to E:/MVMR.
Uses urllib only (requests unavailable in this Python env).
"""
import json, csv, urllib.request, urllib.parse, time

TOKEN = "eyJhbGciOiJSUzI1NiIsImtpZCI6ImFwaS1qd3QiLCJ0eXAiOiJKV1QifQ.eyJpc3MiOiJhcGkub3Blbmd3YXMuaW8iLCJhdWQiOiJhcGkub3Blbmd3YXMuaW8iLCJzdWIiOiI5ODEzMzQ2ODZAcXEuY29tIiwiaWF0IjoxNzk1NTg3MTIyLCJleHAiOjE3OTY3OTY3MjJ9.QPaSV_vvlqxe8-5kOYXgybef-cvtnhwgVL13UBK9k4eRPIEKFn6NgDrhgsdnWJrrFFwE46YUhychthKepeDJkiTSB9y88Yzx_4ObN0dQqD7mfGu2WU35numwzT0t7Tw6F10PKf0LOd6fZhT8lFq9HMgTHTTROelJg0SRYu9Q7GjCP5lkMUncO09O7Xu38vcPlFqAZVbxpv2IZhXfRA_K-4YUjX0-ekU8a2ULQqZF9vdcVCIvXchY74p4m0BeV6b35TEvljwzJAVJAkmrAYq95W0vR2z1ppOG7DdjNpy4OdFxYl1w6Ztcvq6VHa1m40A7VrESRDcSIZyiW0mTNLzLeQ"
BASE = "https://api.opengwas.io/api"
def post(path, params=None, timeout=180):
    url = BASE + path + "?" + urllib.parse.urlencode(params or {})
    req = urllib.request.Request(url, data=b"", method="POST", headers={"Authorization":"Bearer "+TOKEN})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.loads(r.read().decode("utf-8"))

OUT = "E:/MVMR"
cat = json.load(open(OUT + "/opengwas_catalog.json", encoding="utf-8"))

# label, id, role (for trio analysis)
DATASETS = [
    ("insomnia",       "ukb-b-3957",         "insomnia"),
    ("insomnia_alt",   "ukb-a-13",           "insomnia"),
    ("neuroticism",    "ebi-a-GCST90029028", "neuroticism"),
    ("neuroticism_alt","ebi-a-GCST005232",   "neuroticism"),
    ("pain_headache",  "ukb-b-12181",        "pain"),
    ("pain_back",      "ukb-b-9838",         "pain"),
    ("pain_neck_shoulder","ukb-b-18596",     "pain"),
]

summary = []
for label, gid, role in DATASETS:
    fn = f"{OUT}/{label}_{gid}_gws.tsv"
    try:
        hits = post("/tophits", {"id": gid, "pval": 5e-8, "preclumped": 1}, timeout=180)
    except Exception as e:
        print("FAIL", label, gid, repr(e), flush=True)
        continue
    cols = ["chr","position","rsid","ea","nea","eaf","beta","se","p","n"]
    with open(fn, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in hits:
            w.writerow(r)
    meta = cat.get(gid, {})
    info = {
        "label": label, "id": gid, "role": role,
        "trait": meta.get("trait"), "author": meta.get("author"), "year": meta.get("year"),
        "pmid": meta.get("pmid"), "consortium": meta.get("consortium"),
        "sample_size": meta.get("sample_size"), "ncase": meta.get("ncase"),
        "ncontrol": meta.get("ncontrol"), "population": meta.get("population"),
        "unit": meta.get("unit"), "build": meta.get("build"), "note": meta.get("note"),
        "n_gws_preclumped": len(hits), "file": fn,
    }
    summary.append(info)
    print(f"{label:20s} {gid:22s} GWS={len(hits):4d} N={meta.get('sample_size')} -> {fn}", flush=True)
    time.sleep(0.5)

json.dump(summary, open(OUT + "/trio01_download_metadata.json","w"), indent=2, ensure_ascii=False)
print("DONE. files:", len(summary), flush=True)
