"""Shapes of the P2 CsPbBr3 dots on a composition map, as the CdSe "shapes in the family" slide.
Labels (Ivan 2026-12-08): [CsPbBr3]_m (PbX2)_k (CsX)_n, a CsPbBr3 core with PbX2 and CsX on the surface, X = Br or the
ligand anion. With X = Br, (m, k, n) and (m + 1, k - 1, n - 1) are the same composition and the same Omega; the plot
takes the representative with k n = 0: m = min(N_Cs, N_Pb), k = N_Pb - m, n = N_Cs - m.
Facets: the cut's polyhedron |u.x| <= e_f over the 26 normals of {100}, {110}, {111}, with e_f the largest atom
projection of the cut (enum_cuts_pvk.py); area fraction per family. A family that carves nothing only touches edges.
python shape_plot_pvk.py cuts.json outdir      (reads outdir/dots.json, writes outdir/shapes.json and shapes_*.png)"""
import itertools
import json
import sys
from pathlib import Path

import numpy as np
from scipy.spatial import ConvexHull, HalfspaceIntersection

C = json.load(open(sys.argv[1]))
out = Path(sys.argv[2])
R = C["rows"]
D = json.load(open(out / "dots.json"))
FAM = ["100", "110", "111"]
N = {"100": [v for v in itertools.product((-1, 0, 1), repeat=3) if sum(map(abs, v)) == 1],
     "110": [v for v in itertools.product((-1, 0, 1), repeat=3) if sum(map(abs, v)) == 2],
     "111": [v for v in itertools.product((-1, 1), repeat=3)]}
NORM = [(f, np.array(v, float) / np.linalg.norm(v)) for f in FAM for v in N[f]]


def areas(e):
    hs = np.array([[*u, -e[FAM.index(f)]] for f, u in NORM])
    P = HalfspaceIntersection(hs, np.zeros(3)).intersections
    hull = ConvexHull(P)
    a = dict.fromkeys(FAM, 0.0)
    for s, eq in zip(hull.simplices, hull.equations):
        tri = P[s]
        ar = 0.5 * np.linalg.norm(np.cross(tri[1] - tri[0], tri[2] - tri[0]))
        f = max(NORM, key=lambda t: t[1] @ eq[:3])[0]
        a[f] += ar
    tot = sum(a.values())
    return {f: a[f] / tot for f in FAM}


rows = []
for d in D:
    # the shape is the Wulff cut before the builder's charge balance trims outer Cs: among the cuts that give this
    # dot, the one with its Pb count and the most Cs (the envelope), then the fewest carving families
    # (a cut where no family carves alone has no defined shape: used only when it is the dot's only cut)
    r = min((R[c] for c in d["cuts"]), key=lambda r: (not any(r[4]), abs(r[5] - d["Pb"]), -r[6], sum(r[4])))
    fr = areas([r[1], r[2], r[3]])
    nu = min(d["Cs"], d["Pb"])
    rows.append({"key": d["key"], "Pb": d["Pb"], "Cs": d["Cs"], "m": nu, "k": d["Pb"] - nu, "n": d["Cs"] - nu,
                 "frac": {f: float(v) for f, v in fr.items()}, "main": max(fr, key=fr.get), "single": bool(max(fr.values()) > 0.995), "cube": d["cube"],
                 "Cl": d["Cl"], "centre": d["centres"][0]})
json.dump(rows, open(out / "shapes.json", "w"))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

COL = {"100": "#2e9e6a", "110": "#8a63c9", "111": "#d9822b"}
NAME = {"100": "{100}", "110": "{110}", "111": "{111}"}
cnt = {f: sum(r["main"] == f for r in rows) for f in FAM}
print("dots", len(rows), "mostly:", cnt, "single family:",
      {f: sum(r["single"] and r["main"] == f for r in rows) for f in FAM})
for f in FAM:
    s = sorted(((r["m"], r["n"] - r["k"]) for r in rows if r["single"] and r["main"] == f))
    print(NAME[f], "only:", s[:40])


SHAPE = {"100": "cubes", "110": "rhombic dodecahedra", "111": "octahedra"}


def panel(ax, yfun, ylab, guides=False):
    for f in FAM:
        s = [r for r in rows if r["main"] == f and not r["single"]]
        ax.scatter([r["m"] for r in s], [yfun(r) for r in s], s=6, c=COL[f], alpha=0.6, lw=0,
                   label=f"mostly {NAME[f]}: {cnt[f]} dots")
    for f in FAM:
        s = [r for r in rows if r["main"] == f and r["single"]]
        ax.scatter([r["m"] for r in s], [yfun(r) for r in s], s=30, c=COL[f], edgecolors="#222", lw=0.8, zorder=3)
        if guides:
            for side, sel in (("CsX", [r for r in s if r["n"] > 0]), ("PbX$_2$", [r for r in s if r["k"] > 0])):
                if len(sel) >= 3:
                    y = float(np.median([yfun(r) for r in sel if r["m"] >= 27] or [yfun(r) for r in sel]))
                    ax.axhline(y, c=COL[f], ls="--", lw=0.9)
                    ax.text(2040, y + (0.12 if y > 0 else -0.12), f"{SHAPE[f]} {NAME[f]}, {side}: {abs(y):.1f}",
                            color=COL[f], ha="right", va="bottom" if y > 0 else "top", fontsize=9.5, weight="bold")
    ax.scatter([], [], s=30, c="#bbb", edgecolors="#222", lw=0.8, label="one facet family only (outlined)")
    ax.axhline(0, c="#888", lw=0.6)
    ax.set_xlabel("m  (CsPbBr$_3$ core units)", fontsize=12)
    ax.set_ylabel(ylab, fontsize=12)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.11), ncol=2, fontsize=9.5, frameon=False)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_xlim(-20, 2050)


fig, ax = plt.subplots(figsize=(9, 7))
panel(ax, lambda r: r["n"] - r["k"], "surface salt:   n CsX  (up)   /   k PbX$_2$  (down)")
ax.text(0.01, 0.99, "CsX-terminated  (n > 0)", transform=ax.transAxes, va="top", fontsize=10, color="#444")
ax.text(0.01, 0.01, "PbX$_2$-terminated  (k > 0)", transform=ax.transAxes, va="bottom", fontsize=10, color="#444")
fig.tight_layout(); fig.savefig(out / "shapes_jn_vs_N.png", dpi=170)

fig, ax = plt.subplots(figsize=(9, 7))
panel(ax, lambda r: (r["n"] - r["k"]) / max(r["m"], 1) ** (2 / 3),
      "(n − k) / m$^{2/3}$   (surface salt per unit of surface)", guides=True)
ax.text(0.01, 0.99, "CsX-terminated  (n > 0)", transform=ax.transAxes, va="top", fontsize=10, color="#444")
ax.text(0.01, 0.01, "PbX$_2$-terminated  (k > 0)", transform=ax.transAxes, va="bottom", fontsize=10, color="#444")
fig.tight_layout(); fig.savefig(out / "shapes_jn_per_surface.png", dpi=170)
