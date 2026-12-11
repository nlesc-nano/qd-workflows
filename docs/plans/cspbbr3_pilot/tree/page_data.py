"""Layer-step states for the family-tree page: the chains of the direct links (lineage edges) and the built states.
A structure is a bitmap of the a/2 grid over its bounding box (0 empty, 1 Cs, 2 Pb, 3 Br, 4 added halide; +4 for an
atom of the new layer, i.e. beyond the parent's position of a plane that moved), C order, gzip + base64.
python page_data.py tasks.json steps_res_dir dots.json lineage.json out.json [MMAX]"""
import base64
import glob
import gzip
import json
import sys
from pathlib import Path

import numpy as np

H = 5.94863082 / 2
CODE = {"Cs": 1, "Pb": 2, "Br": 3, "Cl": 4}
T = json.load(open(sys.argv[1]))
res = Path(sys.argv[2])
wulff = {d["key"] for d in json.load(open(sys.argv[3]))}
lin = {(a, b) for a, b, _ in json.load(open(sys.argv[4]))["edges"]}
MMAX = int(sys.argv[6]) if len(sys.argv) > 6 else 600
rows = {}
for f in sorted(glob.glob(str(res / "rows_*.jsonl"))):
    for l in open(f):
        r = json.loads(l)
        if r.get("status") == "ok" and r.get("key"):
            rows[r["tid"]] = r
task_of = {t["tid"]: t for t in T["tasks"]}
by_cut = {t["cut_key"]: t["tid"] for t in T["tasks"]}
steps_by = {s["step"]: s for s in T["steps"]}


def pack(key):
    """Bitmap of the builder structure <key>, with the new layer of the step of the task that wrote the file."""
    f = res / "xyz" / f"{key}.xyz"
    if not f.exists():
        return None
    lines = f.read_text().split("\n")
    head = lines[1].split()
    at = [l.split() for l in lines[2:] if l.strip()]
    sym = [a[0] for a in at]
    X = np.array([[float(v) for v in a[1:4]] for a in at])
    new = np.zeros(len(sym), bool)
    if head[:1] == ["tid"] and head[2] == "origin" and head[3] != "nan":
        t = task_of[int(head[1])]
        st = steps_by[t["steps"][0][0]]
        g = (X - np.array([float(v) for v in head[3:6]])) / H
        assert np.abs(g - np.rint(g)).max() < 0.05, key
        nfam = sum(abs(int(c)) for c in st["family"])
        for nn, h in t["planes"]:
            if sum(abs(v) for v in nn) == nfam and h > st["d_parent"] + 1e-6:
                new |= (g @ np.array(nn)) * H / np.linalg.norm(nn) > st["d_parent"]
        G = np.rint(g).astype(int)
    else:
        g = (X - X[sym.index("Pb")]) / H
        G = np.rint(g).astype(int)
        assert np.abs(g - G).max() < 0.05, key
    G -= G.min(0)
    A = np.zeros(G.max(0) + 1, np.uint8)
    A[G[:, 0], G[:, 1], G[:, 2]] = np.array([CODE[s] for s in sym]) + 4 * new
    assert np.count_nonzero(A) == len(sym), key
    return {"d": list(map(int, A.shape)), "z": base64.b64encode(gzip.compress(A.tobytes(), 9)).decode()}


states, sidx, structs, steps = [], {}, {}, []
cnt = {"steps": 0, "states": 0, "wulff": 0, "missing": 0}
for s in T["steps"]:
    if s["m_parent"] > MMAX or (s["parent"], s["child"]) not in lin:
        continue
    chain = []
    for st in s["states"]:
        if "is" in st:
            chain.append(["w:" + st["is"], st["n_moved"]]); cnt["wulff"] += 1
            continue
        r = rows.get(by_cut[st["cut_key"]])
        if r is None:
            chain.append([None, st["n_moved"]]); cnt["missing"] += 1
            continue
        k = r["key"]
        if k in wulff:
            chain.append(["w:" + k, st["n_moved"]]); cnt["wulff"] += 1
            continue
        if k not in sidx:
            p = pack(k)
            if p is None:
                chain.append([None, st["n_moved"]]); cnt["missing"] += 1
                continue
            sidx[k] = len(states)
            states.append({"key": k, "pb": r["Pb"], "cs": r["Cs"], "br": r["Br"], "cl": r["Cl"], "n": r["n_atoms"],
                           "cn": r.get("PbCN")})
            structs[k] = p
        chain.append([sidx[k], st["n_moved"]]); cnt["states"] += 1
    steps.append([s["parent"], s["child"], s["family"], chain])
    cnt["steps"] += 1
json.dump({"mmax": MMAX, "states": states, "steps": steps, "structs": structs}, open(sys.argv[5], "w"), separators=(",", ":"))
print(cnt, len(states), "unique states;", sum(x["n"] for x in states), "atoms;", Path(sys.argv[5]).stat().st_size / 1e6, "MB")
