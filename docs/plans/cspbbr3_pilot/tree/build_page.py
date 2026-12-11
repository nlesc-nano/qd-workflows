"""Family-tree page of the CsPbBr3 dense scan: template.html + dots, lineage, shapes, packed structures and, when
given, the layer-step states of page_data.py.
python build_page.py ../p2/res structs.json template.html out.html [steps_page.json]"""
import base64
import gzip
import json
import sys
from pathlib import Path

import numpy as np

res, structs, tpl, out = Path(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4]
dots = json.load(open(res / "dots.json"))
lin = json.load(open(res / "lineage.json"))["edges"]
shapes = {s["key"]: s for s in json.load(open(res / "shapes.json"))}
S = json.load(open(structs))
idx = {d["key"]: i for i, d in enumerate(dots)}


def bitmap(s):
    """pack_xyz.py columns (all x, all y, all z; species blocks Cs, Pb, Br, Cl) -> the bitmap of page_data.py."""
    raw = np.frombuffer(gzip.decompress(base64.b64decode(s["z"])), np.uint8)
    n = sum(s["c"])
    G = raw.reshape(3, n).T.astype(int)
    A = np.zeros(G.max(0) + 1, np.uint8)
    A[G[:, 0], G[:, 1], G[:, 2]] = np.repeat([1, 2, 3, 4], s["c"])
    return {"d": list(map(int, A.shape)), "z": base64.b64encode(gzip.compress(A.tobytes(), 9)).decode()}


D = []
for d in dots:
    sh = shapes.get(d["key"], {})
    D.append({"key": d["key"], "pb": d["Pb"], "cs": d["Cs"], "br": d["Br"], "cl": d["Cl"], "n": d["n_atoms"],
              "d": d["d_nm"], "cn": d.get("PbCN"), "cen": d["centres"], "carves": d["carves"], "cube": d["cube"],
              "main": sh.get("main"), "frac": {k: round(v, 3) for k, v in (sh.get("frac") or {}).items()}})
E = [[idx[a], idx[b], f] for a, b, f in lin]
data = {"dots": D, "edges": E, "structs": {k: bitmap(S[k]) for k in idx if k in S}}
if len(sys.argv) > 5:
    P = json.load(open(sys.argv[5]))
    ref = lambda r: None if r is None else (-(idx[r[2:]] + 1) if isinstance(r, str) else r)
    data.update(mmax=P["mmax"], states=P["states"],
                steps=[[idx[a], idx[b], f, [[ref(r), nm] for r, nm in chain]] for a, b, f, chain in P["steps"]])
    data["structs"].update(P["structs"])
html = Path(tpl).read_text().replace("/*DATA*/", json.dumps(data, separators=(",", ":")))
Path(out).write_text(html)
print(len(D), "dots,", len(E), "links,", len(data.get("states", [])), "step states,", len(data["structs"]), "structures,",
      len(html) / 1e6, "MB")
