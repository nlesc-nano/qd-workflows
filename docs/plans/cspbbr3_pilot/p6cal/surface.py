"""vdW surface area S of every relaxed map state (Shrake-Rupley, probe 0, Bondi-type radii Cs 3.43, Pb 2.02, Br 1.85 A,
NPT points per atom) and the dots' solvation W = w_A S, w_A fitted on the xtb GFN2-ALPB(hexane, state gsolv) values of
the bare map states computed so far (W_dots.json, eV).
python surface.py -> surface.json {key: S_A2} (on Snellius; ../p4relax*/out/xyz);  python surface.py fit -> w_A"""
import json, sys
from pathlib import Path

import numpy as np
from ase.io import read
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent; ROOT = HERE.parent
RV = {"Cs": 3.43, "Pb": 2.02, "Br": 1.85, "Cl": 1.85}
NPT = 120


def _sphere(n):
    i = np.arange(n) + 0.5; phi = np.arccos(1 - 2 * i / n); th = np.pi * (1 + 5 ** 0.5) * i
    return np.c_[np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)]


U = _sphere(NPT)


def s_vdw(el, x):
    r = np.array([RV[e] for e in el]); n = len(x)
    P = (x[:, None, :] + r[:, None, None] * U[None]).reshape(-1, 3); own = np.repeat(np.arange(n), NPT)
    D = cKDTree(P).sparse_distance_matrix(cKDTree(x), max(RV.values()), output_type="coo_matrix")
    hit = (D.data < r[D.col]) & (D.col != own[D.row])
    buried = np.zeros(len(P), bool); buried[D.row[hit]] = True
    return float(((~buried).reshape(n, NPT).mean(1) * 4 * np.pi * r ** 2).sum())


def path(r):
    return ROOT / ("p4relax" if r["kind"] == "dot" else "p4relax_steps") / "out" / "xyz" / f"{r['key']}.xyz"


if __name__ == "__main__":
    if sys.argv[1:] == ["fit"]:
        S = json.load(open(HERE / "surface.json")); W = json.load(open(HERE / "W_dots.json"))
        k = [k for k in W if k in S]; s = np.array([S[x] for x in k]); w = np.array([W[x] for x in k])
        wA = float(s @ w / (s @ s)); print(f"w_A = {wA * 1e3:.3f} meV/A2 over {len(k)} states;",
                                             "ratio W/(w_A S):", np.round(w / (wA * s), 2).tolist())
        sys.exit()
    S = json.load(open(ROOT / "p5map" / "page" / "data" / "states.json")); out = {}
    for i, r in enumerate(S):
        a = read(path(r)); out[r["key"]] = round(s_vdw(a.get_chemical_symbols(), a.positions), 1)
        if i % 200 == 0:
            print(i, r["key"], r["n"], out[r["key"]], flush=True)
    json.dump(out, open(HERE / "surface.json", "w"))
