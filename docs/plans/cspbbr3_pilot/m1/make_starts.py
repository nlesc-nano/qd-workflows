"""Molecular starting geometries for the free m = 1 species: Cs_(1+k) Pb Br_(3+k) for k = -1..3, and Et3PO (TOPO
model) complexes PbBr2.nL (n = 1-3) and CsPbBr3.nL (n = 1-2). Not lattice cuts: Br on random directions around Pb at
2.75 A (no two closer than 75 deg), each Cs on the outside of 2-3 Br, each L bound by O to Pb at 2.55 A away from
the Br, P-O pointing out, random spin. Rejection on short contacts. Start s00 of a bare species is the pilot
MD-quench geometry. python make_starts.py -> starts/<species>/sNN.xyz"""
from pathlib import Path

import numpy as np
from ase import Atoms
from ase.io import read, write

HERE = Path(__file__).resolve().parent
N_START, SEED = 12, 2026
rng = np.random.default_rng(SEED)
tpl = read(HERE.parent / "pilot2/in/L_m1_km1.xyz")
lig_sym = tpl.get_chemical_symbols()[3:]
lig_pos = tpl.positions[3:]
iO, iP = lig_sym.index("O"), lig_sym.index("P")
lig_pos = lig_pos - lig_pos[iO]                       # O at the origin
axis0 = lig_pos[iP] / np.linalg.norm(lig_pos[iP])     # O -> P direction of the template


def rot_to(a, b):
    a, b = a / np.linalg.norm(a), b / np.linalg.norm(b)
    v, c = np.cross(a, b), float(np.dot(a, b))
    if np.linalg.norm(v) < 1e-9:
        return np.eye(3) if c > 0 else -np.eye(3)
    vx = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    return np.eye(3) + vx + vx @ vx * (1 / (1 + c))


def spin(u, th):
    u = u / np.linalg.norm(u)
    K = np.array([[0, -u[2], u[1]], [u[2], 0, -u[0]], [-u[1], u[0], 0]])
    return np.eye(3) + np.sin(th) * K + (1 - np.cos(th)) * K @ K


def unit():
    v = rng.normal(size=3)
    return v / np.linalg.norm(v)


def one(n_cs, n_br, n_l, tries=4000):
    for _ in range(tries):
        dirs = []
        while len(dirs) < n_br:
            u = unit()
            if all(np.degrees(np.arccos(np.clip(np.dot(u, w), -1, 1))) > 75 for w in dirs):
                dirs.append(u)
            elif rng.random() < 0.01:
                break
        if len(dirs) < n_br:
            continue
        br = 2.75 * np.array(dirs)
        cs = []
        ok = True
        for _c in range(n_cs):
            placed = False
            for _t in range(200):
                sub = br[rng.choice(n_br, size=min(n_br, rng.integers(2, 4)), replace=False)]
                m = sub.mean(0)
                p = m + 2.4 * m / np.linalg.norm(m) + rng.normal(scale=0.4, size=3)
                d_br = np.linalg.norm(br - p, axis=1)
                if (d_br.min() > 3.2 and (d_br < 4.0).sum() >= 2 and np.linalg.norm(p) > 3.9
                        and all(np.linalg.norm(p - q) > 4.2 for q in cs)):
                    cs.append(p); placed = True; break
            if not placed:
                ok = False; break
        if not ok:
            continue
        syms = ["Pb"] + ["Br"] * n_br + ["Cs"] * n_cs
        pos = [np.zeros(3), *br, *cs]
        for _l in range(n_l):
            placed = False
            for _t in range(300):
                u = unit()
                if any(np.degrees(np.arccos(np.clip(np.dot(u, w), -1, 1))) < 70 for w in dirs):
                    continue
                R = spin(u, rng.uniform(0, 2 * np.pi)) @ rot_to(axis0, u)
                L = (lig_pos @ R.T) + 2.55 * u
                P_ = np.array(pos)
                d = np.linalg.norm(L[:, None] - P_[None], axis=2)
                d[iO, 0] = 9.9                                  # the O-Pb bond itself
                if d.min() > 2.6:
                    syms += lig_sym; pos += list(L); dirs.append(u); placed = True; break
            if not placed:
                ok = False; break
        if ok:
            return Atoms(syms, positions=np.array(pos))
    return None


SPECIES = {  # name: (n_Cs, n_Br, n_L, pilot quench for s00)
    "PbBr2": (0, 2, 0, "row1_m1_k-1"), "CsPbBr3": (1, 3, 0, "row1_m1_k0"), "Cs2PbBr4": (2, 4, 0, "row1_m1_k1"),
    "Cs3PbBr5": (3, 5, 0, "row1_m1_k2"), "Cs4PbBr6": (4, 6, 0, "cut_m1_k3"),
    "PbBr2_L1": (0, 2, 1, None), "PbBr2_L2": (0, 2, 2, None), "PbBr2_L3": (0, 2, 3, None),
    "CsPbBr3_L1": (1, 3, 1, None), "CsPbBr3_L2": (1, 3, 2, None),
}
for name, (ncs, nbr, nl, q) in SPECIES.items():
    d = HERE / "starts" / name
    d.mkdir(parents=True, exist_ok=True)
    k = 0
    if q:
        write(d / "s00.xyz", read(HERE.parent / f"pilot/out_snellius/raw/{q}_quench.xyz", -1))
        k = 1
    while k < N_START:
        a = one(ncs, nbr, nl)
        if a is None:
            print(name, "gave up at", k); break
        write(d / f"s{k:02d}.xyz", a); k += 1
    print(name, k, "starts")
