"""P2 unique dots and lineage of the CsPbBr3 dense scan (scan_pvk.py rows).
Unique dots: one per structure key, with the cuts that give it, their centres and carving families.
Layer steps: on a cut, one more lattice plane on every plane of one carving family ({100}: 6 planes, {110}: 12,
{111}: 8); the planes of the other families stay. The tightened atom set is again a cut of enum_cuts_pvk.py; cuts the
builder turns into the same dot are merged, so an edge is (parent dot, child dot, families) with parent != child.
Along {100} the planes alternate CsBr and PbBr2, so a step follows the termination by construction.
Lineage = the transitive reduction of the step graph; roots = dots with no parent.
python lineage_pvk.py cuts.json outdir      (reads outdir/rows_*.jsonl, writes dots.json, edges.json, lineage.json)"""
import collections
import glob
import json
import sys
from pathlib import Path

import numpy as np

C = json.load(open(sys.argv[1]))
out = Path(sys.argv[2])
A = C["a"]; H = A / 2
R = C["rows"]
FAM = ["100", "110", "111"]
rows = [json.loads(l) for f in sorted(glob.glob(str(out / "rows_*.jsonl"))) for l in open(f)]
ok = [r for r in rows if r.get("status") == "ok" and r.get("key")]
print(len(rows), "builds;", len(ok), "ok with Pb;",
      collections.Counter(r.get("status", "?")[:50] for r in rows if r.get("status") != "ok").most_common(5))

# unique dots
dots = {}
for r in ok:
    d = dots.setdefault(r["key"], {"key": r["key"], "m": r["m"], "k": r["k"], "Q": r["Q"], "n_atoms": r["n_atoms"],
                                   "Cs": r["Cs"], "Pb": r["Pb"], "Br": r["Br"], "Cl": r["Cl"], "PbCN": r.get("PbCN"),
                                   "d_nm": r.get("d_nm"), "cuts": [], "centres": set(), "carves": set()})
    d["cuts"].append(r["cut"]); d["centres"].add(r["centre"])
    d["carves"].add("+".join(f for f, c in zip(FAM, r["carve"]) if c))
for d in dots.values():
    d["centres"], d["carves"] = sorted(d["centres"]), sorted(d["carves"])
    d["cube"] = "100" in d["carves"]                 # some cut of it is bounded by {100} planes only
key_of = {r["cut"]: r["key"] for r in ok}

# layer steps between cuts, per centre (same grid and projections as enum_cuts_pvk.py)
RMAX = 2.2 * (C["pbmax"] * A ** 3 * 3 / (4 * np.pi)) ** (1 / 3) + 4.0
n = int(RMAX / H) + 2
ax = np.arange(-n, n + 1)
G = np.array(np.meshgrid(ax, ax, ax, indexing="ij")).reshape(3, -1).T
odd = (G % 2).sum(1)
G = G[(odd == 0) | (odd == 3) | (odd == 2)]
CENTRES = {"Pb": (1, 1, 1), "Cs": (0, 0, 0)}
index = {(r[0], round(r[1], 3), round(r[2], 3), round(r[3], 3)): i for i, r in enumerate(R)}
steps = collections.defaultdict(set)
beyond = collections.Counter()
for cname, o in CENTRES.items():
    X = (G - np.array(o)) * H
    X = X[np.linalg.norm(X, axis=1) <= RMAX]
    aX = np.sort(np.abs(X), axis=1)
    P = [np.round(aX[:, 2], 4), np.round((aX[:, 2] + aX[:, 1]) / 2 ** 0.5, 4), np.round(aX.sum(1) / 3 ** 0.5, 4)]
    for i, r in enumerate(R):
        if r[0] != cname or i not in key_of:
            continue
        e, carve = [r[1], r[2], r[3]], r[4]
        t = [e[g] if carve[g] else 1e9 for g in range(3)]
        for f in range(3):
            if not carve[f]:
                continue
            others = np.logical_and.reduce([P[g] <= t[g] for g in range(3) if g != f])
            above = P[f][others & (P[f] > e[f] + 1e-4)]
            if not len(above):
                continue
            sel = others & (P[f] <= above.min())
            ce = (cname, *(round(float(P[g][sel].max()), 3) for g in range(3)))
            j = index.get(ce)
            if j is None or j not in key_of:
                beyond[FAM[f]] += 1                          # child beyond the scan (nPb > pbmax) or failed build
                continue
            a, b = key_of[i], key_of[j]
            if a != b:
                steps[(a, b)].add(FAM[f])
edges = [[a, b, sorted(f)] for (a, b), f in steps.items()]
print(len(edges), "dot-to-dot layer steps; children beyond the scan:", dict(beyond))

# transitive reduction (the step graph is acyclic: a step only adds lattice sites)
succ = collections.defaultdict(set)
for a, b, _ in edges:
    succ[a].add(b)
m_of = {k: (d["m"], d["k"], k) for k, d in dots.items()}
reach = {}


def reach_of(a, stack=()):
    if a in reach:
        return reach[a]
    if a in stack:
        raise RuntimeError(f"cycle through {a}")
    s = set()
    for b in succ[a]:
        s.add(b); s |= reach_of(b, stack + (a,))
    reach[a] = s
    return s


sys.setrecursionlimit(100000)
for a in dots:
    reach_of(a)
lin = []
for a, b, f in edges:
    if not any(b in reach[c] for c in succ[a] if c != b):
        lin.append([a, b, f])
parents = collections.Counter(b for _, b, _ in lin)
children = collections.Counter(a for a, _, _ in lin)
roots = sorted((k for k in dots if parents[k] == 0), key=lambda k: m_of[k])
leaves = [k for k in dots if children[k] == 0]
for k, d in dots.items():
    d["root"], d["n_parents"], d["n_children"] = parents[k] == 0, parents[k], children[k]

D = sorted(dots.values(), key=lambda d: (d["m"], d["k"], d["key"]))
json.dump(D, open(out / "dots.json", "w"))
json.dump(edges, open(out / "edges.json", "w"))
json.dump({"edges": lin, "roots": roots}, open(out / "lineage.json", "w"))
print(len(D), "unique dots, m", D[0]["m"], "-", D[-1]["m"], "; charged:", sum(1 for d in D if d["Q"]),
      "; with placeholder halide:", sum(1 for d in D if d["Cl"]))
print(len(lin), "lineage edges (from", len(edges), "steps);", len(roots), "roots;", len(leaves), "dots without a child")
print("roots (m, k, carving families):", [(dots[k]["m"], dots[k]["k"], dots[k]["carves"]) for k in roots[:25]])
bins = [1, 2, 9, 28, 65, 126, 201, 401, 601, 1001, 1501, 2001]
cubes = sorted((d for d in D if d["cube"]), key=lambda d: (d["m"], d["k"]))
print(len(cubes), "cubes (m, k, centres, placeholder halides):", [(d["m"], d["k"], d["centres"], d["Cl"]) for d in cubes])
ck = {d["key"] for d in cubes}
print("cube -> cube lineage edges:", sorted((dots[a]["m"], dots[a]["k"], dots[b]["m"], dots[b]["k"]) for a, b, _ in lin if a in ck and b in ck))
print("   m bin   dots  k<0  k=0  k>0      cubes  with{110}  roots  no child   cuts/dot")
for lo, hi in zip(bins[:-1], bins[1:]):
    s = [d for d in D if lo <= d["m"] < hi]
    if not s:
        continue
    print(f" {lo:4d}-{hi-1:4d} {len(s):6d} {sum(d['k']<0 for d in s):4d} {sum(d['k']==0 for d in s):4d} {sum(d['k']>0 for d in s):4d}"
          f" {sum(d['cube'] for d in s):9d} {sum(any('110' in c for c in d['carves']) for d in s):10d}"
          f" {sum(d['root'] for d in s):6d} {sum(d['n_children']==0 for d in s):9d} {np.mean([len(d['cuts']) for d in s]):10.1f}")
