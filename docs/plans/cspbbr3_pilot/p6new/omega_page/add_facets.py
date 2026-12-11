"""Adds the shape analysis of ../facets.py to the Wulff-dot page data (run after build_dots.py and facets.py):
dots.json gets out, sites, fa, rms_core/inner/surf/x/f per dot; every structure chunk dNN.json gets "L", the per-atom
layer string (c core, i inner, a/b/d {100}/{110}/{111} surface site, o open site, x halide; atom order Cs, Pb, Br, Cl as
the chunk); shapes.json holds the ideal-shape references. python omega_page/add_facets.py (from p6cal)"""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
F = json.load(open(HERE.parent / "facets.json")); D = F["dots"]      # p6new/facets.json (omega_prep.py)
dots = json.load(open(HERE / "data" / "dots.json"))
for r in dots:
    r.update({k: v for k, v in D[r["key"]].items() if k != "lay"})
json.dump(dots, open(HERE / "data" / "dots.json", "w"), separators=(",", ":"))
for f in sorted((HERE / "data").glob("d[0-9][0-9].json")):
    ch = json.load(open(f))
    for k, v in ch.items():
        assert len(D[k]["lay"]) == sum(v["c"]); v["L"] = D[k]["lay"]
    json.dump(ch, open(f, "w"), separators=(",", ":"))
json.dump(F["ref"], open(HERE / "data" / "shapes.json", "w"), separators=(",", ":"))
print(len(dots), "dots updated")
