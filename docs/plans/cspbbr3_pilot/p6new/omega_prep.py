"""Labels (p6cal/labels.py) and facet shapes (p6cal/facets.py) on the rebuilt map: unchanged structures keep the old
values, the 729 new ones are computed from their as-built (and relaxed) structures in p2b/relax/new.
python p6new/omega_prep.py -> p6new/labels.json, p6new/facets.json"""
import json, sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent; ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "p6cal"))
import labels as L      # noqa: E402
import facets as F      # noqa: E402

SEL = json.load(open(ROOT / "p2b/map_select.json"))
SRC = {k: ROOT / v for k, v in SEL["kept_from"].items()} | {k: ROOT / "p2b/relax/new" for k in SEL["new"]}
lab = json.load(open(ROOT / "p6cal/labels.json"))
for k in SEL["new"]:
    lab[k] = L.label(*L.read(SRC[k] / "xyz_in" / f"{k}.xyz"))
json.dump(lab, open(HERE / "labels.json", "w"))
fo = json.load(open(ROOT / "p6cal/facets.json")); res = {}
for k in SEL["dots"]:
    if k in fo["dots"] and k not in SEL["new"]:
        res[k] = fo["dots"][k]; continue
    sb, Xb = F.read(SRC[k] / "xyz_in" / f"{k}.xyz"); sr, Xr = F.read(SRC[k] / "out/xyz" / f"{k}.xyz")
    o = sorted(range(len(sb)), key=lambda i: F.ORD[sb[i]]); sb = [sb[i] for i in o]; Xb = Xb[o]; Xr = Xr[o]
    out, lay, cnt, fa, fh = F.analyse(sb, Xb)
    dev = np.linalg.norm(F.align(Xb, Xr) - Xr, axis=1); lay_a = np.array(lay)
    rms = lambda m: round(float(np.sqrt((dev[m] ** 2).mean())), 3) if m.any() else None  # noqa: E731
    surf = np.isin(lay_a, list("abdo"))
    res[k] = {"out": out, "lay": "".join(lay), "sites": [cnt[t] for t in range(1, 5)], "fa": [round(fa[f], 3) for f in ("100", "110", "111")], "fh": fh,
              "rms_core": rms(lay_a == "c"), "rms_inner": rms(lay_a == "i"), "rms_surf": rms(surf), "rms_x": rms(lay_a == "x"),
              "rms_f": [rms(lay_a == t) for t in "abdo"]}
json.dump({"dots": res, "ref": fo["ref"]}, open(HERE / "facets.json", "w"), separators=(",", ":"))
print(len(lab), "labels;", len(res), "dots with facets,", sum(k in SEL["new"] for k in res), "new")
