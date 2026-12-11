"""After the Snellius relaxations (snel/out/rows_*.jsonl): relaxed Omega along every route against the class model.
Omega with exactly the model's convention (model bulk, same mu limits, same dmu*), so relaxed and model profiles
differ only by dE. python validate.py -> validate.json"""
import glob
import json
import numpy as np
from families import KEYS
st = json.load(open("snel/states.json"))
rows = {}
for f in glob.glob("snel/out/rows_*.jsonl"):
    for l in open(f):
        r = json.loads(l)
        if r.get("status") == "ok":
            rows[r["key"]] = r
W = json.load(open("/private/tmp/claude-501/s/678187491168/scratchpad/p10b/window.json"))
FIT = json.load(open("/private/tmp/claude-501/s/678187491168/scratchpad/p10c/fit.json"))
EBULK = FIT["class"]["pb"]["6,6,8"][0] + FIT["class"]["cs"]["12,8"][0]
out = {}
for key, n in KEYS.items():
    pid = f"{key}_parent"
    if pid not in rows:
        continue
    R = json.load(open(sorted(glob.glob(f"paths/{key}_*.json"))[-1]))
    E0 = rows[pid]["E"]; res = {}
    for lim, r in R.items():
        mu = W["limits"][lim]["mu_CsBr"]; dmu = r["dmu"]
        for route in ("free", "plane", "capped"):
            prof = []
            ids = [s for s, v in st.items() if v["key"] == key and any(x[0] == lim and x[1] == route for x in v["routes"])]
            steps = {x[2]: s for s in ids for x in st[s]["routes"] if x[0] == lim and x[1] == route}
            for k, (c, p, om_model) in enumerate(r[route]["path"]):
                s = steps.get(k)
                if s is None or s not in rows:
                    prof.append([c, p, om_model, None]); continue
                om = rows[s]["E"] - E0 - p * (EBULK - mu + dmu) - c * mu
                prof.append([c, p, om_model, om])
            res[f"{lim}/{route}"] = prof
    out[key] = res
json.dump(out, open("validate.json", "w"))
for key, res in out.items():
    for k, prof in res.items():
        v = [(a[2], a[3]) for a in prof if a[3] is not None]
        if v:
            m, x = np.array(v).T
            print(key, k, f"model max {m.max():.2f} relaxed max {x.max():.2f}  rms diff {np.sqrt(((x - m) ** 2).mean()):.2f}")
