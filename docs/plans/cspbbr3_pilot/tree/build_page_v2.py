"""Family-tree page v2 (QD_builder c304ac6 scan, p2b): template_v2.html + dots, lineage, shapes, packed structures and
the build recipe of every dot (first cut that gives it: centre and facet distances; preset and builder commit shared).
python build_page_v2.py ../p2b/res ../p2b/structs.json template_v2.html out.html"""
import glob
import json
import sys
from pathlib import Path

import base64
import gzip

import numpy as np


def bitmap(s):
    """pack_xyz.py columns (all x, all y, all z; species blocks Cs, Pb, Br, Cl) -> a uint8 grid (as build_page.py)."""
    raw = np.frombuffer(gzip.decompress(base64.b64decode(s["z"])), np.uint8)
    n = sum(s["c"])
    G = raw.reshape(3, n).T.astype(int)
    A = np.zeros(G.max(0) + 1, np.uint8)
    A[G[:, 0], G[:, 1], G[:, 2]] = np.repeat([1, 2, 3, 4], s["c"])
    return {"d": list(map(int, A.shape)), "z": base64.b64encode(gzip.compress(A.tobytes(), 9)).decode()}

res, structs, tpl, out = Path(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4]
dots = json.load(open(res / "dots.json"))
lin = json.load(open(res / "lineage.json"))["edges"]
shapes = {s["key"]: s for s in json.load(open(res / "shapes.json"))}
S = json.load(open(structs))
B = json.load(open(res / "builder.json"))
idx = {d["key"]: i for i, d in enumerate(dots)}
first = {}
for f in sorted(glob.glob(str(res / "rows_*.jsonl"))):
    for l in open(f):
        r = json.loads(l)
        if r.get("status") == "ok" and r.get("key"):
            k = r["key"]
            if k not in first or r["cut"] < first[k]["cut"]:
                first[k] = r
D = []
for d in dots:
    sh, r = shapes.get(d["key"], {}), first[d["key"]]
    D.append({"key": d["key"], "pb": d["Pb"], "cs": d["Cs"], "br": d["Br"], "cl": d["Cl"], "n": d["n_atoms"],
              "d": d["d_nm"], "cn": d.get("PbCN"), "cen": d["centres"], "carves": d["carves"], "cube": d["cube"],
              "main": sh.get("main"), "frac": {k: round(v, 3) for k, v in (sh.get("frac") or {}).items()},
              "rc": [r["centre"], [round(float(r["fd"][f]), 4) for f in ("100", "110", "111")], len(d["cuts"])]})
cif = B["cif"]
cif = cif[cif.index("examples/"):] if "examples/" in cif else cif
data = {"dots": D, "edges": [[idx[a], idx[b], f] for a, b, f in lin],
        "structs": {k: bitmap(S[k]) for k in idx if k in S},
        "recipe": {"qdb": B["qd_builder"], "mode": "remove", "cif": cif, "preset": B["preset"]}}
html = Path(tpl).read_text().replace("/*DATA*/", json.dumps(data, separators=(",", ":")))
Path(out).write_text(html)
print(len(D), "dots,", len(data["edges"]), "links,", len(data["structs"]), "structures,", len(html) / 1e6, "MB")
