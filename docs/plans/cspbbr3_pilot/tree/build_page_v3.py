"""Family-tree page v3: the p2b scan (QD_builder c304ac6) with its layer-step states, and the map rebuilt on it.
Map (rules of the 2026-12-08 map): Wulff dots up to 600 Pb plus the children of their steps; step states of parents
up to 200 Pb (all dot-to-dot steps). Each map structure is compared by structure key with the old map (p4relax,
p4relax_steps): "kept" = the same as-built structure, already relaxed; "new" = to relax; "removed" = old map structures
the new builder no longer gives. Writes the page and map_select.json (the lists for the relaxations).
Relaxed structures: the chunk files of the relaxed-map page (MAPDATA/s*.json, keyed by structure key), copied next to
the page and loaded on demand.
python build_page_v3.py P2B OLDROOT template_v3.html outdir map_select.json MAPDATA   (writes outdir/index.html, data/)"""
import base64
import collections
import glob
import gzip
import json
import shutil
import sys
from pathlib import Path

import numpy as np

P2B, OLD, tpl, outdir, sel_out, MAPDATA = (Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3], Path(sys.argv[4]), sys.argv[5],
                                          Path(sys.argv[6]))
H = 5.94863082 / 2
CODE = {"Cs": 1, "Pb": 2, "Br": 3, "Cl": 4}
DOT_MMAX, STEP_MMAX, PAGE_MMAX = 600, 200, 600
NORM = sorted(tuple(int(v) for v in n) for n in [(a, b, c) for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1)]
              if any(n))

res = P2B / "res"
dots = json.load(open(res / "dots.json"))
lin = json.load(open(res / "lineage.json"))["edges"]
shapes = {s["key"]: s for s in json.load(open(res / "shapes.json"))}
S = json.load(open(P2B / "structs.json"))
B = json.load(open(res / "builder.json"))
idx = {d["key"]: i for i, d in enumerate(dots)}
dot_of = {d["key"]: d for d in dots}
first = {}
for f in sorted(glob.glob(str(res / "rows_*of48.jsonl"))):
    for l in open(f):
        r = json.loads(l)
        if r.get("status") == "ok" and r.get("key") and (r["key"] not in first or r["cut"] < first[r["key"]]["cut"]):
            first[r["key"]] = r

T = json.load(open(P2B / "steps/tasks.json"))
rows = {}
for f in sorted(glob.glob(str(P2B / "steps/res/rows_*.jsonl"))):
    for l in open(f):
        r = json.loads(l)
        if r.get("status") == "ok" and r.get("key"):
            rows[r["tid"]] = r
task_of = {t["tid"]: t for t in T["tasks"]}
by_cut = {t["cut_key"]: t["tid"] for t in T["tasks"]}
steps_by = {s["step"]: s for s in T["steps"]}
xyzdir = P2B / "steps/res/xyz"


def bitmap(sym, X, new=None):
    g = (X - X[sym.index("Pb")]) / H
    G = np.rint(g).astype(int)
    assert np.abs(g - G).max() < 0.05
    G -= G.min(0)
    A = np.zeros(G.max(0) + 1, np.uint8)
    A[G[:, 0], G[:, 1], G[:, 2]] = np.array([CODE[s] for s in sym]) + 4 * (new if new is not None else 0)
    assert np.count_nonzero(A) == len(sym)
    return {"d": list(map(int, A.shape)), "z": base64.b64encode(gzip.compress(A.tobytes(), 9)).decode()}


def read(f):
    L = Path(f).read_text().split("\n")
    at = [l.split() for l in L[2:] if l.strip()]
    return L[1].split(), [a[0] for a in at], np.array([[float(v) for v in a[1:4]] for a in at])


def pack_state(key):
    """As page_data.py: the bitmap with the new layer of the step of the task that wrote the file."""
    f = xyzdir / f"{key}.xyz"
    if not f.exists():
        return None
    head, sym, X = read(f)
    new = np.zeros(len(sym), bool)
    if head[:1] == ["tid"] and head[2] == "origin" and head[3] != "nan":
        t = task_of[int(head[1])]
        st = steps_by[t["steps"][0][0]]
        g = (X - np.array([float(v) for v in head[3:6]])) / H
        nfam = sum(abs(int(c)) for c in st["family"])
        for nn, h in t["planes"]:
            if sum(abs(v) for v in nn) == nfam and h > st["d_parent"] + 1e-6:
                new |= (g @ np.array(nn)) * H / np.linalg.norm(nn) > st["d_parent"]
    return bitmap(sym, X, new)


def bitmap_from_packed(s):
    raw = np.frombuffer(gzip.decompress(base64.b64decode(s["z"])), np.uint8)
    n = sum(s["c"])
    G = raw.reshape(3, n).T.astype(int)
    A = np.zeros(G.max(0) + 1, np.uint8)
    A[G[:, 0], G[:, 1], G[:, 2]] = np.repeat([1, 2, 3, 4], s["c"])
    return {"d": list(map(int, A.shape)), "z": base64.b64encode(gzip.compress(A.tobytes(), 9)).decode()}


# ---------- the new map
map_dots = {d["key"] for d in dots if d["Pb"] <= DOT_MMAX}
map_dots |= {s["child"] for s in T["steps"] if s["m_parent"] <= DOT_MMAX}
state_rec = {}                                   # key -> record of a step state (not a Wulff dot)
for s in T["steps"]:
    if s["m_parent"] > PAGE_MMAX:
        continue
    for st in s["states"]:
        if "is" in st:
            continue
        r = rows.get(by_cut[st["cut_key"]])
        if r is None or r["key"] in idx:
            continue
        k = r["key"]
        e = state_rec.setdefault(k, {"key": k, "pb": r["Pb"], "cs": r["Cs"], "br": r["Br"], "cl": r["Cl"], "n": r["n_atoms"],
                                     "cn": r.get("PbCN"), "mp": s["m_parent"], "tid": r["tid"]})
        if s["m_parent"] < e["mp"]:
            e["mp"] = s["m_parent"]
map_states = {k for k, e in state_rec.items() if e["mp"] <= STEP_MMAX}

old_dots = {l.strip().replace(".xyz", "") for l in open(OLD / "p4relax/keys.txt") if l.strip()}
old_states = {s["key"] for s in json.load(open(OLD / "p4relax_steps/states.json"))}
old_all = old_dots | old_states
new_all = map_dots | map_states
kept, new, removed = new_all & old_all, new_all - old_all, old_all - new_all
status = lambda k: "out" if k not in new_all else ("kept" if k in kept else "new")
print(f"new map: {len(map_dots)} dots + {len(map_states)} step states = {len(new_all)};",
      f"old map: {len(old_dots)} + {len(old_states)} = {len(old_all)}")
print(f"kept {len(kept)} (relaxation reused), new {len(new)} (to relax), removed {len(removed)}")
for nm, ks in (("kept", kept), ("new", new), ("removed", removed)):
    print(f"  {nm}: dots {len(ks & (map_dots | old_dots))}, step states {len(ks - (map_dots | old_dots))}")

# ---------- page data
D = []
for d in dots:
    sh, r = shapes.get(d["key"], {}), first[d["key"]]
    D.append({"key": d["key"], "pb": d["Pb"], "cs": d["Cs"], "br": d["Br"], "cl": d["Cl"], "n": d["n_atoms"],
              "d": d["d_nm"], "cn": d.get("PbCN"), "cen": d["centres"], "carves": d["carves"], "cube": d["cube"],
              "main": sh.get("main"), "frac": {k: round(v, 3) for k, v in (sh.get("frac") or {}).items()},
              "rc": [r["centre"], [round(float(r["fd"][f]), 4) for f in ("100", "110", "111")], len(d["cuts"])],
              "ms": status(d["key"])})
structs = {k: bitmap_from_packed(S[k]) for k in idx if k in S}
states, sidx, steps = [], {}, []
cnt = collections.Counter()
for s in T["steps"]:
    if s["m_parent"] > PAGE_MMAX:
        continue
    chain = []
    for st in s["states"]:
        if "is" in st:
            chain.append([-(idx[st["is"]] + 1), st["n_moved"]]); cnt["wulff"] += 1
            continue
        r = rows.get(by_cut[st["cut_key"]])
        if r is None:
            chain.append([None, st["n_moved"]]); cnt["missing"] += 1
            continue
        k = r["key"]
        if k in idx:
            chain.append([-(idx[k] + 1), st["n_moved"]]); cnt["wulff"] += 1
            continue
        if k not in sidx:
            p = pack_state(k)
            if p is None:
                chain.append([None, st["n_moved"]]); cnt["missing"] += 1
                continue
            t = task_of[r["tid"]]
            pl = {tuple(n): h for n, h in t["planes"]}
            e = state_rec[k]
            sidx[k] = len(states)
            states.append({"key": k, "pb": e["pb"], "cs": e["cs"], "br": e["br"], "cl": e["cl"], "n": e["n"], "cn": e["cn"],
                           "ms": status(k), "rp": [t["centre"], [round(pl[n], 4) for n in NORM]]})
            structs[k] = p
        chain.append([sidx[k], st["n_moved"]]); cnt["states"] += 1
    steps.append([idx[s["parent"]], idx[s["child"]], s["family"], chain, bool(s["lineage"])])
    cnt["steps"] += 1
print(dict(cnt), len(states), "unique step states on the page")

# removed: old as-built structures (old builder)
REM = []
for k in sorted(removed):
    kind = "dot" if k in old_dots else "step"
    f = OLD / ("p4relax" if kind == "dot" else "p4relax_steps") / "xyz_in" / f"{k}.xyz"
    _, sym, X = read(f)
    c = collections.Counter(sym)
    REM.append({"key": k, "kind": kind, "pb": c["Pb"], "cs": c["Cs"], "br": c["Br"], "cl": c["Cl"], "n": len(sym)})
    structs[k] = bitmap(sym, X)
REM.sort(key=lambda r: (r["kind"] != "dot", r["pb"], r["n"]))

cif = B["cif"]
cif = cif[cif.index("examples/"):] if "examples/" in cif else cif
data = {"dots": D, "edges": [[idx[a], idx[b], f] for a, b, f in lin], "structs": structs, "mmax": PAGE_MMAX,
        "states": states, "steps": steps, "removed": REM, "norm": [list(n) for n in NORM],
        "map": {"dot_mmax": DOT_MMAX, "step_mmax": STEP_MMAX, "old": [len(old_dots), len(old_states)],
                "new": [len(map_dots), len(map_states)]},
        "recipe": {"qdb": B["qd_builder"], "mode": "remove", "cif": cif, "preset": B["preset"]}}
relaxed = {r["key"]: r["ch"] for r in json.load(open(MAPDATA / "states.json")) if r["key"] in structs}
data["relaxed"] = relaxed
(outdir / "data").mkdir(parents=True, exist_ok=True)
for ch in sorted(set(relaxed.values())):
    shutil.copy(MAPDATA / f"s{ch:02d}.json", outdir / "data" / f"s{ch:02d}.json")
print(len(relaxed), "structures with a relaxed geometry, in", len(set(relaxed.values())), "chunk files")
html = Path(tpl).read_text().replace("/*DATA*/", json.dumps(data, separators=(",", ":")))
(outdir / "index.html").write_text(html)
print(len(D), "dots,", len(states), "states,", len(REM), "removed,", len(structs), "structures,", len(html) / 1e6, "MB")

sel = {"dots": sorted(map_dots), "states": sorted(map_states), "kept": sorted(kept), "new": sorted(new),
       "removed": sorted(removed),
       "new_dots": sorted(new & map_dots), "new_states": sorted(new & map_states),
       "kept_from": {k: ("p4relax" if k in old_dots else "p4relax_steps") for k in kept}}
json.dump(sel, open(sel_out, "w"), indent=0)
