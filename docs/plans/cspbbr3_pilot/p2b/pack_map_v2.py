"""Data of the rebuilt CsPbBr3 map page (QD_builder c304ac6, selection p2b/map_select.json): every state of the new map,
its relaxation taken from the old map where the as-built structure is unchanged (p4relax, p4relax_steps) and from the
Hyperion run otherwise (p2b/relax/new), with
its grand potential at standard concentration and its relaxed and its as-built (start) structure.

Omega0 = E + G_trrot(1 M, T) - N_Cs mu0_CsBr - N_Pb mu0_PbBr2,  mu0_X = E_X + G_trrot,X(1 M, T)
(electronic energy of the map calculator, translational + rotational free energy of an ideal solute at 1 mol/L;
no vibrational free energy, solvation, ligands or anneal correction on either side yet).

python p2b/pack_map_v2.py p5map/free_ref.json outdir
-> outdir/data/states.json (one record per line), outdir/data/s<NN>.json (structures in chunks), outdir/data/meta.json"""
import base64
import collections
import glob
import gzip
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
SEL = json.load(open(HERE / "map_select.json"))
T = 298.15
KB = 8.617333262e-5
HG = 5.94863082 / 2                       # a/2 of the cubic cell: as-built atoms sit on this grid                       # eV/K
H, AMU, NA, KBJ = 6.62607015e-34, 1.66053906660e-27, 6.02214076e23, 1.380649e-23
MASS = {"Cs": 132.90545, "Pb": 207.2, "Br": 79.904}
VOL = 1.0 / (1000.0 * NA)                 # m^3 per solute particle at 1 mol/L


def g_trrot(sym, X, sigma=1):
    """Translational + rotational free energy (eV) of a rigid solute at 1 mol/L and T."""
    m = np.array([MASS[s] for s in sym]) * AMU
    M = m.sum()
    lam3 = (H * H / (2 * np.pi * M * KBJ * T)) ** 1.5
    g = -KB * T * np.log(VOL / lam3)
    Y = (X - (m[:, None] * X).sum(0) / M) * 1e-10
    I = np.einsum("i,ij,ik->jk", m, Y, Y)
    I = np.trace(I) * np.eye(3) - I
    ev = np.sort(np.linalg.eigvalsh(I))
    if len(sym) == 2:                      # linear
        q = 8 * np.pi ** 2 * ev[2] * KBJ * T / (sigma * H * H)
    else:
        q = np.sqrt(np.pi * ev.prod()) / sigma * (8 * np.pi ** 2 * KBJ * T / (H * H)) ** 1.5
    return float(g - KB * T * np.log(q))


def rd(p):
    L = open(p).read().split("\n"); n = int(L[0]); sp = []; X = np.empty((n, 3))
    for i, l in enumerate(L[2:2 + n]):
        t = l.split(); sp.append(t[0]); X[i] = t[1:4]
    return sp, X


ref = json.load(open(sys.argv[1]))
mu = {}
for name, sig in (("CsBr", 1), ("PbBr2", 2)):
    r = ref[name]
    g = g_trrot(r["symbols"], np.array(r["positions"]), sig)
    mu[name] = {"E": r["E"], "G_trrot": g, "mu0": r["E"] + g, "vib_cm": [x * 8065.544 for x in r["vib_eV"]]}
bulk = min((ref[k] for k in ("bulk_cubic", "bulk_2x2x2")), key=lambda b: b["E_per_fu"])
e_bulk = bulk["E_per_fu"]
dg_bulk = e_bulk - mu["CsBr"]["mu0"] - mu["PbBr2"]["mu0"]      # CsBr + PbBr2 (1 M) -> CsPbBr3 (bulk)
print("mu0", {k: round(v["mu0"], 4) for k, v in mu.items()}, "bulk per f.u.", round(e_bulk, 4), "dg_bulk", round(dg_bulk, 4))

dots = {d["key"]: d for d in json.load(open(HERE / "res/dots.json"))}
shapes = {s["key"]: s for s in json.load(open(HERE / "res/shapes.json"))}
SS = json.load(open(HERE / "steps/steps_states.json"))
steps_info = {s["key"]: s for s in SS}
cut2key = {s["cut_key"]: s["key"] for s in SS}
# chains of the family tree: parent and child dot, family, planes moved (lineage steps first)
TS = json.load(open(HERE / "steps/tasks.json"))["steps"]
NPL = {"100": 6, "110": 12, "111": 8}
chain = {}
for s in sorted(TS, key=lambda s: (not s["lineage"], s["m_parent"])):
    for st in s["states"]:
        k = st.get("is") or cut2key.get(st["cut_key"])
        if k:
            chain.setdefault(k, (s["parent"], s["child"], s["family"], st["n_moved"]))
map_dots = set(SEL["dots"])
src = {k: ROOT / SEL["kept_from"][k] for k in SEL["kept"]}
src.update({k: HERE / "relax/new" for k in SEL["new"]})
checks = {}
for d in (ROOT / "p4relax", ROOT / "p4relax_steps", HERE / "relax/new"):
    for c in json.load(open(d / "out/check.json")):
        checks[(d, c["key"])] = c

out = Path(sys.argv[2]); (out / "data").mkdir(parents=True, exist_ok=True)
recs, structs = [], []
for k in sorted(set(SEL["dots"]) | set(SEL["states"])):
        d = src[k]; c = checks[(d, k)]; kind = "dot" if k in map_dots else "step"
        sp0, X0 = rd(d / "xyz_in" / f"{k}.xyz")
        sp1, X1 = rd(d / "out/xyz" / f"{k}.xyz")
        added = np.array([s == "Cl" for s in sp0])
        sp = np.array(["Br" if s == "Cl" else s for s in sp1])
        cls = np.where(sp == "Cs", 0, np.where(sp == "Pb", 1, np.where(added, 3, 2)))
        o = np.argsort(cls, kind="stable"); Xs = X1[o]; Xs -= Xs.mean(0)
        cnt = np.bincount(cls, minlength=4).tolist()
        Ncs, Npb = int((sp == "Cs").sum()), int((sp == "Pb").sum())
        assert (sp == "Br").sum() == Ncs + 2 * Npb, k
        g = g_trrot(list(sp), X1)
        om = c["E"] + g - Ncs * mu["CsBr"]["mu0"] - Npb * mu["PbBr2"]["mu0"]
        m_, kk, nn = min(Ncs, Npb), max(Npb - Ncs, 0), max(Ncs - Npb, 0)
        r = {"key": k, "kind": kind, "cs": Ncs, "pb": Npb, "br": int((sp == "Br").sum()), "xa": int(added.sum()), "n": len(sp),
             "m": m_, "k": kk, "nn": nn, "E": round(c["E"], 5), "gtr": round(g, 4), "om0": round(om, 4),
             "exc0": round(om - m_ * dg_bulk, 4), "brbr": round(c["brbr"], 3), "pbpb": round(c["pbpb"], 3),
             "npp": c["n_pbpb"], "cont": c["continued"], "rms": round(c["rms"], 3), "scale": round(c["scale"], 4),
             "cn0": c["cn_min0"], "cn1": c["cn_min1"], "ms": "new" if k in SEL["new"] else "kept",
             # kept on the map with their registered energy, flagged (Ivan 2026-12-09): Br-Br < 2.9 A, Pb-Pb < 3.6 A
             "flag": [f for f, on in (("BrBr", c["brbr"] < 2.9), ("PbPb", c["n_pbpb"] > 0)) if on]}
        if kind == "dot":
            dd = dots[k]; sh = shapes.get(k, {})
            r.update(d=dd["d_nm"], cube=dd["cube"], cen=dd["centres"][0], main=sh.get("main"))
        else:
            si = steps_info.get(k, {}); r["fam"] = "+".join(si.get("families", []))
            if k in chain:
                a, b, fam, nm = chain[k]; r.update(par=a, chi=b, fam=fam, mv=nm, npl=NPL[fam])
        q = np.round(Xs * 100).astype(np.int16)
        r["_z"] = base64.b64encode(gzip.compress(q.T.copy().tobytes(), 9)).decode(); r["_c"] = cnt
        # as-built start, same atom order: lattice sites in units of a/2 (uint8 after a shift to >= 0)
        Xr = X0[o] - X0[o][0]; G = np.rint(Xr / HG).astype(int); assert np.abs(G * HG - Xr).max() < 0.05, k
        G -= G.min(0); assert G.max() < 256, k
        r["_z0"] = base64.b64encode(gzip.compress(G.T.astype(np.uint8).copy().tobytes(), 9)).decode()
        recs.append(r)
# chunks of about 80k atoms, in order of size within each kind
recs.sort(key=lambda r: (r["kind"] != "dot", r["n"]))
chunk, acc, cur = {}, 0, 0
for r in recs:
    if acc > 80000:
        cur += 1; acc = 0
    r["ch"] = cur; acc += r["n"]
    chunk.setdefault(cur, {})[r["key"]] = {"c": r.pop("_c"), "z": r.pop("_z"), "z0": r.pop("_z0")}
for i, v in chunk.items():
    json.dump(v, open(out / "data" / f"s{i:02d}.json", "w"), separators=(",", ":"))
with open(out / "data/states.json", "w") as fh:
    fh.write("[\n" + ",\n".join(json.dumps(r, separators=(",", ":")) for r in recs) + "\n]\n")
meta = {"T": T, "mu": mu, "bulk": {"E_per_fu": e_bulk, "cell": bulk["cell"], "dg": dg_bulk},
        "bulk_all": {k: ref[k] for k in ("bulk_cubic", "bulk_2x2x2")}, "dimer": ref.get("Cs2Br2", {}).get("E"),
        "n_chunks": len(chunk)}
json.dump(meta, open(out / "data/meta.json", "w"), indent=1)
sz = sum(f.stat().st_size for f in (out / "data").glob("*.json"))
print(len(recs), "states,", len(chunk), "chunks,", round(sz / 1e6, 1), "MB;", collections.Counter(r["kind"] for r in recs))
