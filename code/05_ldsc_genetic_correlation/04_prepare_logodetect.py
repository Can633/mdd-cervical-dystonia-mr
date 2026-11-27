# -*- coding: utf-8 -*-
"""Create a local copy of LOGODetect.R that calls the patched Python explicitly.

Rationale: R's system("python ...") resolves to the WorkBuddy Python 3.13,
which has no pandas. Pointing to the Qianwen Python 3.14.6 (pandas 3.0.6,
numpy 2.5.4, scipy 1.18.1) by absolute path avoids PATH ambiguity.
No statistical code is changed.
"""
import os

OUT = os.path.dirname(os.path.abspath(__file__))
SRC = "D:/logo_run/LOGODetect.R"
DST = os.path.join(OUT, "LOGODetect_local.R")
PY  = "C:/Users/chenx/AppData/Local/Qianwen/User Data/qwen-agent/resources/runtimes/python/3.14.6/python.exe"

with open(SRC, encoding="utf-8", errors="replace") as f:
    txt = f.read()

anchor = "opt = parse_args(OptionParser(option_list=option_list))"
assert anchor in txt, "parse_args anchor not found"
inject = f'\n# local patch: explicit python interpreter (PATH-independent)\npython_bin = \'"{PY}"\'\n'
txt = txt.replace(anchor, anchor + inject, 1)

n = txt.count("paste0('python ',")
assert n >= 5, f"expected >=5 python calls, found {n}"
txt = txt.replace("paste0('python ',", "paste0(python_bin, ' ',")

with open(DST, "w", encoding="utf-8", newline="\n") as f:
    f.write(txt)

print("Wrote", DST)
print("Replaced", n, "python invocations; no statistical code modified")
