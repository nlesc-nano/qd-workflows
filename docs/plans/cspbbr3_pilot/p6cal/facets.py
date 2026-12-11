"""Shape of the Wulff dots (Ivan, 2026-12-10: is a dot dominated by {100}, {110} or {111}, and where does relaxation
distort it). On the as-built cut (cubic, axes along the lattice, a = 5.9486 A) every cation of the outer salt (Cs with
CsBr outside, Pb with PbBr2 outside, as labels.py) is checked for its 6 same-salt neighbours at +-a along x, y, z:
  1 missing -> {100} facet site, 2 missing on different axes -> {110}, 3 on different axes -> {111},
  a direction missing on both sides or 4+ missing -> "open" (thin ridge, adatom).
Facet area shares weight each site by its area (a^2, sqrt2 a^2, sqrt3 a^2). The layers of every atom: core (the
outer-salt cation with all 8 counter-cations, and the inner-salt cations whose 8 neighbours are all such enclosed
cations), inner (the other cations: the layer under the surface), surface sites by facet, halide. These are atom layers by
depth; the unit label [CsPbBr3]_c of labels.py counts c = the enclosed outer-salt cations. Relaxation:
rms displacement after the best similarity fit (rotation + uniform contraction) of the as-built onto the relaxed
dot, per layer and per facet.
Reference shapes: ideal cube {100}, rhombic dodecahedron {110}, octahedron {111} on the same lattice, Cs- or
Pb-centred, with a complete outer CsBr or PbBr2 shell, and the core / (core + inner + outer) units of each.
python facets.py -> facets.json {"dots": {key: {...}}, "ref": {shape_out_centre: [[N_Pb, N_Cs, c, units, f100, f110, f111 (sites), h100, h110, h111, hother (hull)], ...]}}"""
import json
from pathlib import Path

import numpy as np
from scipy.spatial import ConvexHull

HERE = Path(__file__).resolve().parent; ROOT = HERE.parent
A = 5.9486
ORD = {"Cs": 0, "Pb": 1, "Br": 2, "Cl": 3}
DIRS = np.array([[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]])
CB = np.array([[i, j, k] for i in (-1, 1) for j in (-1, 1) for k in (-1, 1)])        # 8 counter-cations, x2 grid


def read(p):
    L = open(p).read().split("\n"); n = int(L[0]); at = [l.split() for l in L[2:2 + n]]
    return [a[0] for a in at], np.array([[float(x) for x in a[1:4]] for a in at])


def align(P, Q):
    P0, Q0 = P - P.mean(0), Q - Q.mean(0)
    U, s, Vt = np.linalg.svd(P0.T @ Q0); d = np.sign(np.linalg.det(U @ Vt))
    D = np.diag([1, 1, d]); R = U @ D @ Vt; sc = (s * np.diag(D)).sum() / (P0 ** 2).sum()
    return sc * P0 @ R + Q.mean(0)


def site_types(pts):
    """pts: set of integer (x2 grid) positions of one cation salt -> per point: 0 bulk, 1 {100}, 2 {110}, 3 {111}, 4 open."""
    out = {}
    for p in pts:
        miss = [tuple(d) for d in DIRS if (p[0] + 2 * d[0], p[1] + 2 * d[1], p[2] + 2 * d[2]) not in pts]
        if not miss:
            out[p] = 0; continue
        ax = [int(np.nonzero(m)[0][0]) for m in miss]
        out[p] = len(miss) if len(set(ax)) == len(ax) and len(miss) <= 3 else 4
    return out


FAM = [np.array(v, float) / np.linalg.norm(v) for v in ((1, 0, 0), (1, 1, 0), (1, 1, 1))]
COS_TOL = np.cos(np.radians(8.0))


def hull_shares(P):
    """Crystal planes of the envelope: convex hull of the outer-salt cations, each hull face assigned to {100}, {110},
    {111} when its normal is within 8 deg of the family, else 'other' (higher-index planes, steps); area shares. A cube
    with charge-balance holes at its corners and edges keeps its six {100} faces and gets small cut-offs."""
    P = np.asarray(P, float)
    if len(P) < 4 or np.linalg.matrix_rank(P - P.mean(0)) < 3:
        return [0.0, 0.0, 0.0, 1.0]
    h = ConvexHull(P); ar = np.zeros(4)
    for simp, eq in zip(h.simplices, h.equations):
        a, b, c = P[simp]; area = np.linalg.norm(np.cross(b - a, c - a)) / 2
        n = np.sort(np.abs(eq[:3]))[::-1]
        d = [float(n @ np.sort(f)[::-1]) for f in FAM]
        ar[int(np.argmax(d)) if max(d) > COS_TOL else 3] += area
    return [round(float(x / ar.sum()), 3) for x in ar]


def analyse(sp, X):
    g = np.round(X / A * 2).astype(int)
    cs = {tuple(x) for x, s in zip(g, sp) if s == "Cs"}; pb = {tuple(x) for x, s in zip(g, sp) if s == "Pb"}
    full = lambda p, other: all((p[0] + c[0], p[1] + c[1], p[2] + c[2]) in other for c in CB)  # noqa: E731
    cA = sum(full(p, pb) for p in cs); cB = sum(full(p, cs) for p in pb)
    out = "CsBr" if len(cs) > len(pb) or (len(cs) == len(pb) and cA >= cB) else "PbBr2"
    osalt, csalt = (cs, pb) if out == "CsBr" else (pb, cs)
    ty = site_types(osalt)
    enc = {p for p in osalt if full(p, csalt)}
    lay = []
    for x, s in zip(g, sp):
        p = tuple(x)
        if s in ("Br", "Cl"):
            lay.append("x")
        elif p in osalt and ty[p] > 0:
            lay.append("abdo"[ty[p] - 1])
        elif p in enc or (p in csalt and full(p, enc)):
            lay.append("c")
        else:
            lay.append("i")
    cnt = {t: sum(v == t for v in ty.values()) for t in range(5)}
    area = {1: cnt[1], 2: cnt[2] * 2 ** .5, 3: cnt[3] * 3 ** .5}
    tot = sum(area.values()) or 1
    fh = hull_shares([np.array(p) / 2.0 for p in osalt])
    return out, lay, cnt, {f: area[t] / tot for f, t in (("100", 1), ("110", 2), ("111", 3))}, fh


def shape(kind, R, centre, out):
    """Ideal cut on the x2 grid: Pb at even, Cs at odd coordinates. Inner salt inside f <= R (lattice units), outer salt =
    every site touching an inner cation (complete outer shell)."""
    off = 0 if centre == "Pb" else 1                 # shape centred on a Pb (0,0,0) or a Cs (1,1,1) of the x2 grid
    inner_par = 0 if out == "CsBr" else 1            # inner salt: Pb (even) under a CsBr shell, Cs (odd) under PbBr2
    L = 3 * R + 6
    g = np.arange(-L, L + 1); g = g[g % 2 == inner_par]
    P = np.stack(np.meshgrid(g, g, g, indexing="ij"), -1).reshape(-1, 3)
    v = np.abs((P - off) / 2.0)
    fv = {"100": v.max(1), "110": np.maximum(np.maximum(v[:, 0] + v[:, 1], v[:, 1] + v[:, 2]), v[:, 0] + v[:, 2]) / 2,
          "111": v.sum(1) / 3}[kind]
    inner = {tuple(int(x) for x in p) for p in P[fv <= R / 2 + 1e-9]}
    outer = {(p[0] + c[0], p[1] + c[1], p[2] + c[2]) for p in inner for c in CB}
    c = sum(all((p[0] + c_[0], p[1] + c_[1], p[2] + c_[2]) in inner for c_ in CB) for p in outer)
    units = len(inner) + len(outer) - c
    ty = list(site_types(outer).values()); ar = [ty.count(1), ty.count(2) * 2 ** .5, ty.count(3) * 3 ** .5]
    return len(inner), len(outer), c, units, [round(x / (sum(ar) or 1), 3) for x in ar] + hull_shares([np.array(p) / 2.0 for p in outer])


if __name__ == "__main__":
    dots = [r for r in json.load(open(ROOT / "p5map" / "page" / "data" / "states.json")) if r["kind"] == "dot"]
    res = {}
    for r in dots:
        k = r["key"]
        sb, Xb = read(ROOT / "p4relax" / "xyz_in" / f"{k}.xyz"); sr, Xr = read(ROOT / "p4relax" / "out" / "xyz" / f"{k}.xyz")
        o = sorted(range(len(sb)), key=lambda i: ORD[sb[i]]); sb = [sb[i] for i in o]; Xb = Xb[o]; Xr = Xr[o]
        out, lay, cnt, fa, fh = analyse(sb, Xb)
        dev = np.linalg.norm(align(Xb, Xr) - Xr, axis=1); lay_a = np.array(lay)
        rms = lambda m: round(float(np.sqrt((dev[m] ** 2).mean())), 3) if m.any() else None  # noqa: E731
        surf = np.isin(lay_a, list("abdo"))
        res[k] = {"out": out, "lay": "".join(lay), "sites": [cnt[t] for t in range(1, 5)], "fa": [round(fa[f], 3) for f in ("100", "110", "111")], "fh": fh,
                  "rms_core": rms(lay_a == "c"), "rms_inner": rms(lay_a == "i"), "rms_surf": rms(surf), "rms_x": rms(lay_a == "x"),
                  "rms_f": [rms(lay_a == t) for t in "abdo"]}
    ref = {}
    for kind in ("100", "110", "111"):
        for out in ("CsBr", "PbBr2"):
            for cen in ("Pb", "Cs"):
                pts = []
                for R in range(0, 40):
                    ni, no, c, u, fa = shape(kind, R, cen, out)
                    if not ni:
                        continue
                    pb_, cs_ = (ni, no) if out == "CsBr" else (no, ni)
                    if max(pb_, cs_) > 1300:
                        break
                    if not pts or pts[-1][:2] != [pb_, cs_]:
                        pts.append([pb_, cs_, c, u] + fa)
                ref[f"{kind}_{out}_{cen}"] = pts
    json.dump({"dots": res, "ref": ref}, open(HERE / "facets.json", "w"), separators=(",", ":"))
    for k in ("c2a158eeef6331f9",):
        print(k, {a: b for a, b in res[k].items() if a != "lay"})
    for kk, v in ref.items():
        print(kk, [(p[0], p[1], p[2], round(p[2] / p[3], 2)) for p in v[:6]])
