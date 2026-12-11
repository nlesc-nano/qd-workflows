"""Cs in solution (Ivan, 2026-12-09: test the Cs side of the pool first). Starts for the Cs species missing from the pool:
Cs-DOPA with TOPO (CsX_L1-3), with DOPA acid (CsX_A1-3; A = HX, Et2PO2H, the acid the Cs-DOPA stock carries in excess),
aggregates (Cs3X3, Cs4X4), mixed dimers (Cs2X2_A2, Cs2X2_L2), CsBr with TOPO (CsBr_L1, CsBr_L2), and the free acid
(A1) and its H-bonded dimer (A2). DOPA modelled as Et2PO2-, TOPO as Et3PO (as in the map and the calibration).
Fragments from RDKit (ETKDG + MMFF); Cs placed on a compact core (Cs-Cs 4.5 A), Br at 3.1 A from a Cs, each ligand bound
by an O to the core at 2.95 A from its nearest Cs on a random direction, O -> P pointing out, random spin; the acid's
P=O binds (its OH is free to H-bond in the relaxation). Rejection on contacts < 2.0 A (H-H 1.7). NSTART starts each.
python make_starts.py -> starts/<species>/sNN.xyz"""
from pathlib import Path

import numpy as np
from ase import Atoms
from ase.io import write
from rdkit import Chem
from rdkit.Chem import AllChem

HERE = Path(__file__).resolve().parent
NSTART, SEED = 12, 2028
rng = np.random.default_rng(SEED)


def frag(smi, anchor_pred):
    m = Chem.AddHs(Chem.MolFromSmiles(smi)); AllChem.EmbedMolecule(m, randomSeed=7); AllChem.MMFFOptimizeMolecule(m)
    s = [a.GetSymbol() for a in m.GetAtoms()]; x = m.GetConformer().GetPositions()
    P = s.index("P"); anc = anchor_pred(m)
    x = x - x[anc]; ax = x[P] / np.linalg.norm(x[P])
    return s, x, ax


def dbl_O(m):                     # the P=O oxygen
    return next(a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() == "O" and a.GetTotalNumHs() == 0 and a.GetFormalCharge() == 0)


FR = {"X": frag("CCP(=O)([O-])CC", lambda m: next(a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() == "O")),
      "L": frag("CCP(=O)(CC)CC", dbl_O),
      "A": frag("CCP(=O)(O)CC", dbl_O)}
SPECIES = {"CsX_L1": (1, 0, "XL"), "CsX_L2": (1, 0, "XLL"), "CsX_L3": (1, 0, "XLLL"),
           "CsX_A1": (1, 0, "XA"), "CsX_A2": (1, 0, "XAA"), "CsX_A3": (1, 0, "XAAA"),
           "Cs3X3": (3, 0, "XXX"), "Cs4X4": (4, 0, "XXXX"), "Cs2X2_A2": (2, 0, "XXAA"), "Cs2X2_L2": (2, 0, "XXLL"),
           "CsBr_L1": (1, 1, "L"), "CsBr_L2": (1, 1, "LL"), "A1": (0, 0, "A"), "A2": (0, 0, "AA")}
CORE = {0: [], 1: [[0, 0, 0]], 2: [[0, 0, 0], [4.5, 0, 0]], 3: [[0, 0, 0], [4.5, 0, 0], [2.25, 3.9, 0]],
        4: [[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]}


def rot_to(a, b):
    a, b = a / np.linalg.norm(a), b / np.linalg.norm(b); v, c = np.cross(a, b), float(a @ b)
    if np.linalg.norm(v) < 1e-9:
        return np.eye(3) if c > 0 else -np.eye(3) + 2 * np.outer(np.eye(3)[np.argmin(np.abs(a))], np.eye(3)[np.argmin(np.abs(a))])
    K = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    return np.eye(3) + K + K @ K * (1 - c) / (np.linalg.norm(v) ** 2)


def spin(ax, ang):
    ax = ax / np.linalg.norm(ax); K = np.array([[0, -ax[2], ax[1]], [ax[2], 0, -ax[0]], [-ax[1], ax[0], 0]])
    return np.eye(3) + np.sin(ang) * K + (1 - np.cos(ang)) * K @ K


def ok(sym, X, new_s, new_x):
    if not len(X):
        return True
    d = np.linalg.norm(np.asarray(X)[:, None] - new_x[None], axis=2)
    hh = np.array([[a == "H" and b == "H" for b in new_s] for a in sym])
    return (d[hh] > 1.7).all() and (d[~hh] > 2.0).all()


def build(ncs, nbr, ligs):
    core = np.array(CORE[ncs], float).reshape(-1, 3)
    if ncs == 4:
        core *= 4.5 / np.linalg.norm(core[0] - core[1])
    sym, X = ["Cs"] * ncs, [list(p) for p in core]
    for _ in range(nbr):
        u = rng.normal(size=3); u /= np.linalg.norm(u); sym.append("Br"); X.append(list(core[0] + 3.1 * u))
    cen = core.mean(0) if ncs else np.zeros(3)
    for k, lg in enumerate(ligs):
        s, x, ax = FR[lg]
        for _try in range(500):
            u = rng.normal(size=3); u /= np.linalg.norm(u)
            if ncs:
                j = int(np.argmax(core @ u - cen @ u)); o = core[j] + 2.95 * u
            else:                                   # free acid: dimer partner 3.0 A away along u
                o = 3.0 * u * k
            R = spin(u, rng.uniform(0, 2 * np.pi)) @ rot_to(ax, u)
            nx = x @ R.T + o
            if ok(sym, X, s, nx):
                sym += s; X += nx.tolist(); break
        else:
            return None
    return Atoms(sym, positions=X)


for sp, (ncs, nbr, ligs) in SPECIES.items():
    d = HERE / "starts" / sp; d.mkdir(parents=True, exist_ok=True); n = 0
    while n < NSTART:
        a = build(ncs, nbr, ligs)
        if a is not None:
            write(d / f"s{n:02d}.xyz", a); n += 1
    print(sp, len(a), a.get_chemical_formula())
