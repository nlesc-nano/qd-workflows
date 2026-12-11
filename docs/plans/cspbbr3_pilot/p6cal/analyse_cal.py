"""Calibration analysis (laptop, light): free energies at T = 298.15 K and 1 mol/L.
  G_s = E + G_trrot(1 M) + F_vib (quasi-RRHO: Grimme's free-rotor interpolation below ~100 cm^-1) for free species;
  F_vib of the calibration states (all modes but the 6 lowest);
  TOPO:  dot + Et3PO -> dot.L          dG = dE + [F_PHVA(dot.L) - F_PHVA(dot)] - [G_trrot + F_vib](Et3PO)
  DOPA:  dot + CsX -> dot(X) + CsBr     dG = dE + [F_PHVA(dot(X)) - F_PHVA(dot)] + [G_trrot + F_vib](CsBr - CsX)
  anneal: E_anneal - E_map.
python analyse_cal.py -> cal_results.json"""
import glob, json, sys
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
T = 298.15
KB = 8.617333262e-5; KBJ = 1.380649e-23; H = 6.62607015e-34; AMU = 1.66053906660e-27; NA = 6.02214076e23
VOL = 1e-3 / NA                                       # m^3 per molecule at 1 mol/L
CM = 1.239841984e-4                                   # eV per cm^-1
MASS = {"Cs": 132.905, "Pb": 207.2, "Br": 79.904, "P": 30.974, "O": 15.999, "C": 12.011, "H": 1.008}
W0 = 100.0                                            # cm^-1, qRRHO switch (Grimme 2012)
B_AV = 1e-44                                          # kg m^2, average moment of inertia of the free-rotor limit


def rd(p):
    L = Path(p).read_text().split("\n"); n = int(L[0]); sp = []; X = np.empty((n, 3))
    for i, l in enumerate(L[2:2 + n]):
        t = l.split(); sp.append(t[0]); X[i] = t[1:4]
    return sp, X


def g_trrot(sym, X, sigma=1):
    m = np.array([MASS[s] for s in sym]) * AMU; M = m.sum()
    g = -KB * T * np.log(VOL / (H * H / (2 * np.pi * M * KBJ * T)) ** 1.5)
    Y = (X - (m[:, None] * X).sum(0) / M) * 1e-10
    I = np.einsum("i,ij,ik->jk", m, Y, Y); I = np.trace(I) * np.eye(3) - I
    ev = np.sort(np.linalg.eigvalsh(I))
    if len(sym) == 2:
        q = 8 * np.pi ** 2 * ev[2] * KBJ * T / (sigma * H * H)
    else:
        q = np.sqrt(np.pi * ev.prod()) / sigma * (8 * np.pi ** 2 * KBJ * T / (H * H)) ** 1.5
    return float(g - KB * T * np.log(q))


def f_vib(nu, skip=0, qrrho=True):
    """Vibrational free energy (eV): harmonic ZPE + thermal energy, entropy qRRHO-interpolated; imaginary modes and
    the `skip` lowest |nu| dropped (|nu| < 1 cm^-1 also dropped)."""
    nu = np.array(sorted(nu, key=abs)[skip:]); nu = nu[nu > 1.0]
    x = nu * CM / (KB * T)
    zpe = 0.5 * nu * CM
    u = nu * CM / np.expm1(x)
    s_h = KB * (x / np.expm1(x) - np.log1p(-np.exp(-x)))
    if qrrho:
        mu = H / (8 * np.pi ** 2 * nu * 100 * 2.99792458e8)                   # kg m^2
        mu_eff = mu * B_AV / (mu + B_AV)
        s_r = KB * (0.5 + np.log(np.sqrt(8 * np.pi ** 3 * mu_eff * KBJ * T / H ** 2)))
        w = 1 / (1 + (W0 / nu) ** 4)
        s = w * s_h + (1 - w) * s_r
    else:
        s = s_h
    return float(np.sum(zpe + u - T * s))


def jl(pat):
    return [json.loads(l) for f in sorted(glob.glob(str(HERE / "out" / pat))) for l in open(f)]


out = {"T": T, "notes": "qRRHO w0 100 cm-1; G at 1 mol/L"}
# free species
ref = json.load(open(ROOT / "p5map" / "free_ref.json"))
free = {}
for name, sig in (("CsBr", 1), ("Cs2Br2", 4), ("PbBr2", 2)):
    r = ref[name]
    nu = [x / CM for x in r["vib_eV"]]
    free[name] = {"E": r["E"], "G_trrot": g_trrot(r["symbols"], np.array(r["positions"]), sig), "F_vib": f_vib(nu)}
for r in jl("prec.jsonl"):
    sp, X = rd(HERE / "out" / "prec" / f"{r['species']}.xyz")
    free[r["species"]] = {"E": r["E"], "G_trrot": g_trrot(sp, X), "F_vib": f_vib(r["nu_cm"], skip=6),
                          "n_imag": r["n_imag"], "formula": r["formula"]}
for f in sorted((ROOT / "p7cs" / "out").glob("results.jsonl")):     # Cs solution species (p7cs, 2026-12-09)
    for l in open(f):
        r = json.loads(l)
        sp, X = rd(ROOT / "p7cs" / "out" / f"{r['species']}_best.xyz")
        free[r["species"]] = {"E": r["E"], "G_trrot": g_trrot(sp, X), "F_vib": f_vib(r["nu_cm"], skip=6),
                              "n_imag": r["n_imag"], "formula": r["formula"]}
for v in free.values():
    v["G"] = v["E"] + v["G_trrot"] + v["F_vib"]
out["free"] = free
G = {k: v["G"] for k, v in free.items()}; E = {k: v["E"] for k, v in free.items()}
rx = {}
if "Et3PO" in G:
    for n in (1, 2, 3):
        if f"PbBr2_L{n}" in G:
            rx[f"PbBr2 + {n} L -> PbBr2.L{n}"] = (E[f"PbBr2_L{n}"] - E["PbBr2"] - n * E["Et3PO"], G[f"PbBr2_L{n}"] - G["PbBr2"] - n * G["Et3PO"])
    for n in (1, 2):
        if f"CsPbBr3_L{n}" in G:
            rx[f"CsPbBr3 + {n} L -> CsPbBr3.L{n}"] = (E[f"CsPbBr3_L{n}"] - E["CsPbBr3"] - n * E["Et3PO"], G[f"CsPbBr3_L{n}"] - G["CsPbBr3"] - n * G["Et3PO"])
    for n in (1, 2):
        if f"PbX2_L{n}" in G:
            rx[f"PbX2 + {n} L -> PbX2.L{n}"] = (E[f"PbX2_L{n}"] - E["PbX2"] - n * E["Et3PO"], G[f"PbX2_L{n}"] - G["PbX2"] - n * G["Et3PO"])
def r2(a, b, c, d=(), e=()):
    """sum(products) - sum(reactants) as (dE, dG); names absent -> None"""
    names = list(a) + list(b)
    if not all(n in G for n in names):
        return None
    return (sum(E[n] for n in b) - sum(E[n] for n in a), sum(G[n] for n in b) - sum(G[n] for n in a))
for lab, a, b in (("CsBr + PbBr2 -> CsPbBr3", ["CsBr", "PbBr2"], ["CsPbBr3"]),
                  ("2 CsBr -> Cs2Br2", ["CsBr", "CsBr"], ["Cs2Br2"]),
                  ("4 CsBr + PbBr2 -> Cs4PbBr6", ["CsBr"] * 4 + ["PbBr2"], ["Cs4PbBr6"]),
                  ("CsX + PbBr2 -> CsBr + PbBrX", ["CsX", "PbBr2"], ["CsBr", "PbBrX"]),
                  ("CsX + PbBr2.L1 -> CsBr + PbBrX.L1", ["CsX", "PbBr2_L1"], ["CsBr", "PbBrX_L1"]),
                  ("2 CsX -> Cs2X2", ["CsX", "CsX"], ["Cs2X2"]),
                  ("CsX + 2 PbBr2 -> CsPbBr3 + PbBrX", ["CsX", "PbBr2", "PbBr2"], ["CsPbBr3", "PbBrX"]),
                  ("CsX + 2 PbBr2.L1 -> CsPbBr3.L1 + PbBrX.L1", ["CsX", "PbBr2_L1", "PbBr2_L1"], ["CsPbBr3_L1", "PbBrX_L1"])):
    v = r2(a, b, None)
    if v:
        rx[lab] = v
out["reactions"] = {k: {"dE": v[0], "dG": v[1]} for k, v in rx.items()}

# calibration states
cs = {r["key"]: r for r in json.load(open(HERE / "calset.json"))}
cal = {}
for r in jl("cal.jsonl"):
    c = cs[r["key"]]
    term = "CsBr" if c["cs"] > c["pb"] else "PbBr2" if c["cs"] < c["pb"] else "even"
    cal[r["key"]] = {"kind": c["kind"], "fam": c.get("fam"), "flag": c["flag"], "natoms": r["natoms"], "cs": c["cs"], "pb": c["pb"],
                     "term": term, "E_map": r["E_map"], "E_tight": r["E_tight"], "n_imag": r["n_imag"],
                     "F_vib": f_vib(r["nu_cm"], skip=6), "F_vib_harm": f_vib(r["nu_cm"], skip=6, qrrho=False),
                     "dE_anneal": r["E_anneal"] - r["E_map"], "rms_anneal": r["rms_anneal"]}
out["cal"] = cal

# ligands
meta = {r["name"]: r for r in json.load(open(HERE / "lig.json"))}
rph = {r["name"]: r for r in jl("ref_phva.jsonl")}
Emap = {}
for f in ("p4relax/out/rows_*.jsonl", "p4relax_steps/out/rows_*.jsonl"):
    for p in sorted(glob.glob(str(ROOT / f))):
        for l in open(p):
            q = json.loads(l)
            if q.get("status") == "ok":
                Emap[q["key"]] = q["E"]
    for p in sorted(glob.glob(str(ROOT / f.replace("rows_*", "rows_cont")))):
        for l in open(p):
            q = json.loads(l)
            if "E" in q:
                Emap[q["key"]] = q["E"]
lig = []
for r in jl("lig_[0-9].jsonl"):
    if r.get("status") != "ok":
        continue
    m = meta[r["name"]]; c = cs[r["key"]]
    term = "CsBr" if c["cs"] > c["pb"] else "PbBr2" if c["cs"] < c["pb"] else "even"
    if m["kind"] == "TOPO":
        dE = r["E"] - Emap[r["key"]] - free["Et3PO"]["E"]
        dfree = -(free["Et3PO"]["G_trrot"] + free["Et3PO"]["F_vib"])
    else:
        dE = r["E"] + free["CsBr"]["E"] - Emap[r["key"]] - free["CsX"]["E"]
        dfree = (free["CsBr"]["G_trrot"] + free["CsBr"]["F_vib"]) - (free["CsX"]["G_trrot"] + free["CsX"]["F_vib"])
    row = {"name": r["name"], "key": r["key"], "kind": m["kind"], "role": m["role"], "facets": m["facets"], "pb_br": m["pb_br"],
           "n_group": m["n_group"], "state_kind": c["kind"], "term": term, "natoms_dot": c["n"], "dE": dE,
           "n_imag": r["n_imag"], "relax": r["relax"]["opt"]}
    if r["name"] in rph:
        row["dF_phva"] = f_vib(r["nu_cm"]) - f_vib(rph[r["name"]]["nu_cm"])
        row["dG"] = dE + row["dF_phva"] + dfree
    lig.append(row)
out["lig"] = lig
json.dump(out, open(HERE / "cal_results.json", "w"), indent=1)

# print
print("free species (eV): E, G_trrot, F_vib, G")
for k, v in free.items():
    print(f"  {k:22s} {v['E']:11.4f} {v['G_trrot']:7.3f} {v['F_vib']:7.3f} {v['G']:11.4f}")
print("reactions (dE, dG at 1 M):")
for k, v in rx.items():
    print(f"  {k:45s} {v[0]:7.3f} {v[1]:7.3f}")
print("calibration states:", len(cal))
for k, v in sorted(cal.items(), key=lambda kv: kv[1]["natoms"]):
    print(f"  {k} {v['kind']:4s} {v['term']:5s} {str(v['fam']):4s} N {v['natoms']:5d} Fvib {v['F_vib']:8.2f} ({v['F_vib']/v['natoms']*1000:6.1f} meV/atom)"
          f" imag {v['n_imag']} anneal {v['dE_anneal']:7.3f} rms {v['rms_anneal']:.2f}")
print("ligand states:", len(lig))
grp = defaultdict(list)
for r in lig:
    grp[(r["kind"], r["term"], r["role"], r["pb_br"])].append(r)
for g, L in sorted(grp.items()):
    dE = [r["dE"] for r in L]; dG = [r["dG"] for r in L if "dG" in r]
    print(f"  {g[0]:4s} {g[1]:5s} {g[2]:7s} Pb-Br {g[3]}  n {len(L):3d}  dE {np.median(dE):7.3f} [{min(dE):6.2f},{max(dE):6.2f}]"
          + (f"  dG {np.median(dG):7.3f} [{min(dG):6.2f},{max(dG):6.2f}]" if dG else ""))
