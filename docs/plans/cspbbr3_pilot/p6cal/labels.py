"""Core / inner shell / outer shell labels of every network state (Ivan, 2026-12-10; nomenclature of Bodnarchuk et al.,
ACS Energy Lett. 2019): the state Cs_a Pb_b Br_(a+2b) is written with a stoichiometric core and two salt shells,

    CsBr outside:    [CsPbBr3]_c (PbBr2)_p {CsBr}_s        c + p = N_Pb,  c + s = N_Cs
    PbBr2 outside:   [CsPbBr3]_c (CsBr)_s {PbBr2}_p

a pure renaming of the composition; s - p = N_Cs - N_Pb is the map's n - k. The core c is counted on the as-built
lattice cut (not on the relaxed structure): with CsBr outside the Cs that have all 8 Pb neighbours (complete unit
cells), with PbBr2 outside the Pb that have all 8 Cs neighbours. Outside = the salt in excess (N_Cs > N_Pb: CsBr;
equal: the larger core). c is the number of complete CsPbBr3 packages the state holds; c / min(N_Cs, N_Pb) (core
share) is low for open cuts that are mostly shell.
python labels.py -> labels.json {key: {c, p, s, out, cA, cB}}"""
import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent; ROOT = HERE.parent
R_NB = 5.6                                   # Cs-Pb neighbours of the cubic cut are at 5.15 A, the next at 9.9 A
SRC = [ROOT / "p4relax" / "xyz_in", ROOT / "p4relax_steps" / "xyz_in", ROOT / "p8units" / "xyz_in"]


def read(p):
    L = open(p).read().split("\n"); n = int(L[0]); at = [l.split() for l in L[2:2 + n]]
    return np.array([a[0] for a in at]), np.array([[float(x) for x in a[1:4]] for a in at])


def label(sp, X):
    cs, pb = X[sp == "Cs"], X[sp == "Pb"]; a, b = len(cs), len(pb)
    cA = int(sum(len(x) == 8 for x in cKDTree(pb).query_ball_point(cs, R_NB))) if a and b else 0
    cB = int(sum(len(x) == 8 for x in cKDTree(cs).query_ball_point(pb, R_NB))) if a and b else 0
    out = "CsBr" if a > b or (a == b and cA >= cB) else "PbBr2"
    c = cA if out == "CsBr" else cB
    return {"c": c, "p": b - c, "s": a - c, "out": out, "cA": cA, "cB": cB}


def text(v):
    f = lambda t, n, o, q: (f"{o}{t}{q}" + (str(n) if n != 1 else "")) if n else ""  # noqa: E731
    core = f("CsPbBr3", v["c"], "[", "]")
    if v["out"] == "CsBr":
        return core + f("PbBr2", v["p"], "(", ")") + f("CsBr", v["s"], "{", "}")
    return core + f("CsBr", v["s"], "(", ")") + f("PbBr2", v["p"], "{", "}")


if __name__ == "__main__":
    out = {}
    for d in SRC:
        for f in sorted(d.glob("*.xyz")):
            if f.stem not in out:
                out[f.stem] = label(*read(f))
    bad = [k for k, v in out.items() if min(v["c"], v["p"], v["s"]) < 0]
    json.dump(out, open(HERE / "labels.json", "w"))
    print(len(out), "states;", len(bad), "with a negative shell")
    for k in ("c2a158eeef6331f9", "14ee88c5134fdceb", "57a3aeab9a73fab9"):
        print(k, out[k], text(out[k]))
