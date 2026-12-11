"""Are PbBr2-terminated CsPbBr3 dots intrinsically less stable than CsBr-terminated ones? (Ivan, 2026-12-10)

Plain formation energy of every relaxed state of the 2026-12-08 map (463 Wulff dots p4relax, 3,840 step states
p4relax_steps; MACE-MH-1 omat_pbe + D3(BJ)) from gas-phase monomers:
    E_form = E(dot) - a E(CsBr) - b E(PbBr2)          for Cs_a Pb_b Br_(a+2b)
    e = E_form / (a + b)  (per CsBr or PbBr2 unit),  de = e - e_bulk,  e_bulk = (E_bulk,fu - E_CsBr - E_PbBr2) / 2
and the surface (excess) energy above bulk with the excess salt counted as monomers
    E_exc = E(dot) - min(a,b) E_bulk,fu - (a-b)_+ E(CsBr) - (b-a)_+ E(PbBr2).
Termination from the AS-BUILT structure (lattice sites, a/2 grid): for each of the 26 low-index directions n
(6 {100}, 12 {110}, 8 {111}) the cations in the outermost cation plane (max n.g); a direction whose top plane holds
>= 3 cations is a facet. {100}: Cs top = CsBr layer, Pb top = PbBr2 layer; {111}: Cs top = CsBr3 layer, Pb top = Pb
layer; {110}: CsPbBr planes, Cs share of the top plane. Pb environment as built: Br neighbours and shared corners
(Br bonded to 2 Pb). Distortion from p4relax*/out/check.json. kept/removed under builder c304ac6 from
p2b/map_select.json.
python term.py -> term.json (one record per state)"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent; ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "p6cal"))
from facets import hull_shares  # noqa: E402

HG = 5.94863082 / 2
meta = json.load(open(ROOT / "p5map/page/data/meta.json"))
E_CS, E_PB = meta["mu"]["CsBr"]["E"], meta["mu"]["PbBr2"]["E"]
E_BULK = meta["bulk"]["E_per_fu"]
E_BULK_U = (E_BULK - E_CS - E_PB) / 2
sel = json.load(open(ROOT / "p2b/map_select.json")); KEPT = set(sel["kept"]); REM = set(sel["removed"])
states = {r["key"]: r for r in json.load(open(ROOT / "p5map/page/data/states.json"))}

DIRS = {"100": [], "110": [], "111": []}
for v in [(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1) if (i, j, k) != (0, 0, 0)]:
    DIRS[{1: "100", 2: "110", 3: "111"}[sum(map(abs, v))]].append(np.array(v))
AX = np.array([[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]])


def rd(p):
    L = open(p).read().split("\n"); n = int(L[0]); sp = []; X = np.empty((n, 3))
    for i, l in enumerate(L[2:2 + n]):
        t = l.split(); sp.append(t[0]); X[i] = t[1:4]
    return np.array(["Br" if s == "Cl" else s for s in sp]), X


from scipy.spatial import cKDTree  # noqa: E402
CSOFF = np.array([[i, j, k] for i in (-1, 1) for j in (-1, 1) for k in (-1, 1)])
BROFF = np.array([v for v in [(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)] if sum(map(abs, v)) == 2])


def align(P, Q):
    P0, Q0 = P - P.mean(0), Q - Q.mean(0)
    U, s, Vt = np.linalg.svd(P0.T @ Q0); d = np.sign(np.linalg.det(U @ Vt))
    D = np.diag([1, 1, d]); R = U @ D @ Vt; sc = (s * np.diag(D)).sum() / (P0 ** 2).sum()
    return sc * P0 @ R + Q.mean(0)


def envs(sp, X0, X1):
    """Per-Pb as-built environment (Br neighbours, shared corners, Cs neighbours of 8), per-Cs Br neighbours (of 12),
    relaxed Pb-Br coordination (< 3.6 A) and shared corners (Br within 3.6 A of 2 Pb), displacement after the
    similarity fit, binned by as-built class."""
    G = np.rint((X0 - X0[0]) / HG).astype(int)
    pos = {s: {tuple(g) for g in G[sp == s]} for s in ("Cs", "Pb", "Br")}
    ipb = np.nonzero(sp == "Pb")[0]; ics = np.nonzero(sp == "Cs")[0]
    dev = np.linalg.norm(align(X0, X1) - X1, axis=1)
    pb_br = np.array([sum(tuple(G[i] + d) in pos["Br"] for d in AX) for i in ipb])
    pb_sh = np.array([sum(tuple(G[i] + d) in pos["Br"] and tuple(G[i] + 2 * d) in pos["Pb"] for d in AX) for i in ipb])
    pb_cs = np.array([sum(tuple(G[i] + d) in pos["Cs"] for d in CSOFF) for i in ipb])
    cs_br = np.array([sum(tuple(G[i] + d) in pos["Br"] for d in BROFF) for i in ics])
    ibr = np.nonzero(sp == "Br")[0]; t = cKDTree(X1[ibr])
    nb = t.query_ball_point(X1[ipb], 3.6)
    pb_br1 = np.array([len(x) for x in nb])
    cnt = np.zeros(len(ibr), int)
    for x in nb:
        cnt[x] += 1
    pb_sh1 = np.array([int((cnt[x] >= 2).sum()) for x in nb])
    h = lambda v, n: np.bincount(np.clip(v, 0, n), minlength=n + 1).tolist()  # noqa: E731
    d2 = lambda m: [int(m.sum()), float((dev[m] ** 2).sum())]  # noqa: E731
    disp = {"pb_br": [d2(np.isin(np.arange(len(sp)), ipb[pb_br == c])) for c in range(7)],
            "pb_cs": [d2(np.isin(np.arange(len(sp)), ipb[pb_cs == c])) for c in range(9)],
            "cs_br": [d2(np.isin(np.arange(len(sp)), ics[cs_br == c])) for c in range(13)],
            "br": d2(sp == "Br")}
    return {"h_pb_br": h(pb_br, 6), "h_pb_sh": h(pb_sh, 6), "h_pb_cs": h(pb_cs, 8), "h_cs_br": h(cs_br, 12),
            "h_pb_br1": h(pb_br1, 8), "h_pb_sh1": h(pb_sh1, 8), "disp": disp,
            "br_loss": int(np.clip(pb_br - pb_br1, 0, None).sum()), "br_gain": int(np.clip(pb_br1 - pb_br, 0, None).sum())}


def as_built(sp, X, X1=None):
    """fam[f] = [facets, top-plane Cs, top-plane Pb, sum d^2 of top Cs, sum d^2 of top Pb] (d: relaxed displacement
    after the similarity fit; an atom on two facets of a family counts once per facet)."""
    G = np.rint((X - X[0]) / HG).astype(int)
    cat = (sp == "Cs") | (sp == "Pb"); Gc, sc = G[cat], sp[cat]
    dev = np.linalg.norm(align(X, X1) - X1, axis=1)[cat] if X1 is not None else np.zeros(len(Gc))
    fam = {}
    for f, dirs in DIRS.items():
        cs = pb = nf = 0; dcs = dpb = 0.0
        for n in dirs:
            p = Gc @ n; top = p == p.max()
            if top.sum() >= 3:
                nf += 1; cs += int((sc[top] == "Cs").sum()); pb += int((sc[top] == "Pb").sum())
                dcs += float((dev[top & (sc == "Cs")] ** 2).sum()); dpb += float((dev[top & (sc == "Pb")] ** 2).sum())
        fam[f] = [nf, cs, pb, dcs, dpb]
    br = {tuple(g) for g in G[sp == "Br"]}; pbs = [tuple(g) for g in G[sp == "Pb"]]; pbset = set(pbs)
    ncoord, nshare = [], []
    for g in pbs:
        nb = [tuple(np.array(g) + d) for d in AX]
        have = [b for b in nb if b in br]
        ncoord.append(len(have))
        nshare.append(sum(tuple(np.array(g) + 2 * d) in pbset and tuple(np.array(g) + d) in br for d in AX))
    ncoord, nshare = np.array(ncoord), np.array(nshare)
    fh = hull_shares(Gc / 2.0)
    return fam, fh, ncoord, nshare


out = []
for kind, d in (("dot", ROOT / "p4relax"), ("step", ROOT / "p4relax_steps")):
    for c in json.load(open(d / "out/check.json")):
        k = c["key"]; s = states[k]
        sp, X = rd(d / "xyz_in" / f"{k}.xyz")
        a, b = int((sp == "Cs").sum()), int((sp == "Pb").sum())
        assert (a, b) == (s["cs"], s["pb"])
        E = c["E"]; Ef = E - a * E_CS - b * E_PB
        exc = E - min(a, b) * E_BULK - max(a - b, 0) * E_CS - max(b - a, 0) * E_PB
        sp1, X1 = rd(d / "out/xyz" / f"{k}.xyz"); assert (sp1 == sp).all()
        fam, fh, nco, nsh = as_built(sp, X, X1)
        env = envs(sp, X, X1)
        out.append({"key": k, "kind": kind, "a": a, "b": b, "n": len(sp), "E": E, "Ef": Ef, "e": Ef / (a + b),
                    "de": Ef / (a + b) - E_BULK_U, "exc": exc, "fam": fam, "fh": fh,
                    "pb_co6": int((nco == 6).sum()), "pb_co5": int((nco == 5).sum()), "pb_co4m": int((nco <= 4).sum()),
                    "pb_sh_lt3": int((nsh < 3).sum()), "pb_sh_mean": float(nsh.mean()),
                    "rms": c["rms"], "rms_in": c["rms_in"], "rms_out": c["rms_out"], "scale": c["scale"], "dmax": c["dmax"],
                    "cn_lost": c["cn_lost"], "cn_gain": c["cn_gain"], "n_gt2": c["n_gt2"], "n_pbpb": c["n_pbpb"],
                    "brbr": c["brbr"], "pbpb": c["pbpb"], "n_pieces": c["n_pieces"], "xa": s["xa"],
                    "cen": s.get("cen"), "main": s.get("main"), "sfam": s.get("fam"),
                    "status": "kept" if k in KEPT else ("removed" if k in REM else "?"), **env})
json.dump({"E_CsBr": E_CS, "E_PbBr2": E_PB, "E_bulk_fu": E_BULK, "e_bulk_u": E_BULK_U, "states": out},
          open(HERE / "term.json", "w"), separators=(",", ":"))
print(len(out), "states; e_bulk per unit", round(E_BULK_U, 4))
