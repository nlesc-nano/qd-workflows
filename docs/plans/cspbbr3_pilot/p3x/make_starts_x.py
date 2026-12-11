"""Molecular starts for the free DOPA species of the Cs-DOPA exchange pilot (DOPA modelled as Et2PO2-, TOPO as Et3PO):
PbX2 with 0-2 L, PbBrX with 0-1 L, CsX, Cs2X2. Same scheme as ../m1/make_starts.py: Br on random directions around Pb
at 2.75 A (>= 75 deg apart); each X bound by one O to the metal (Pb-O 2.40, Cs-O 2.95 A) with O->P pointing out and a
random spin; each L by O to Pb at 2.55 A; for Cs2X2 the second Cs sits 4.2-4.8 A from the first and both X bind
the first Cs. Rejection on contacts < 2.4 A. The geometries of Et2PO2- (from a builder exchange, ex/) and Et3PO
(the m1 template) are kept rigid. python make_starts_x.py -> starts/<species>/sNN.xyz"""
from pathlib import Path

import numpy as np
from ase import Atoms
from ase.io import read, write

HERE = Path(__file__).resolve().parent
N_START, SEED = 12, 2027
rng = np.random.default_rng(SEED)


def frag(atoms, anchor, partner):
    s = atoms.get_chemical_symbols(); x = atoms.positions - atoms.positions[anchor]
    ax = x[partner] / np.linalg.norm(x[partner])
    return s, x, ax


# Et2PO2-: the 17 ligand atoms of one builder exchange; anchor = the O nearest the core, axis O -> P
ex = read(next((HERE / "ex").glob("be937684e6195d8b_b*.xyz")))
s = np.array(ex.get_chemical_symbols()); lig = np.flatnonzero(np.isin(s, ["C", "H", "O", "P"]))
L = ex[lig]; ls = np.array(L.get_chemical_symbols())
pb = ex.positions[s == "Pb"]
iO = [i for i in np.flatnonzero(ls == "O")]
anc = min(iO, key=lambda i: np.linalg.norm(pb - L.positions[i], axis=1).min())
X_S, X_P, X_AX = frag(L, anc, int(np.flatnonzero(ls == "P")[0]))
# Et3PO: m1 template
tpl = read(HERE.parent / "pilot2/in/L_m1_km1.xyz")
T = tpl[3:]; ts = T.get_chemical_symbols()
L_S, L_P, L_AX = frag(T, ts.index("O"), ts.index("P"))


def rot_to(a, b):
    a, b = a / np.linalg.norm(a), b / np.linalg.norm(b)
    v, c = np.cross(a, b), float(np.dot(a, b))
    if np.linalg.norm(v) < 1e-9:
        return np.eye(3) if c > 0 else -np.eye(3)
    vx = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    return np.eye(3) + vx + vx @ vx * (1 / (1 + c))


def spin(u, th):
    K = np.array([[0, -u[2], u[1]], [u[2], 0, -u[0]], [-u[1], u[0], 0]])
    return np.eye(3) + np.sin(th) * K + (1 - np.cos(th)) * K @ K


def unit():
    v = rng.normal(size=3); return v / np.linalg.norm(v)


def one(metal, n_br, n_x, n_l, cs2=False, tries=5000):
    for _ in range(tries):
        syms, pos, dirs = [metal], [np.zeros(3)], []
        if cs2:
            syms.append("Cs"); u = unit(); pos.append(rng.uniform(4.2, 4.8) * u)
        ok = True
        for _b in range(n_br):
            for _t in range(200):
                u = unit()
                if all(np.degrees(np.arccos(np.clip(u @ w, -1, 1))) > 75 for w in dirs):
                    dirs.append(u); syms.append("Br"); pos.append(2.75 * u); break
            else:
                ok = False
        for kind, n in (("X", n_x), ("L", n_l)):
            S, P0, AX = (X_S, X_P, X_AX) if kind == "X" else (L_S, L_P, L_AX)
            dist = (2.95 if metal == "Cs" else 2.40) if kind == "X" else 2.55
            for _n in range(n):
                for _t in range(400):
                    u = unit()
                    if any(np.degrees(np.arccos(np.clip(u @ w, -1, 1))) < 65 for w in dirs):
                        continue
                    R = spin(u, rng.uniform(0, 2 * np.pi)) @ rot_to(AX, u)
                    F = P0 @ R.T + dist * u
                    d = np.linalg.norm(F[:, None] - np.array(pos)[None], axis=2)
                    d[0, 0] = 9.9
                    if d.min() > 2.4:
                        syms += list(S); pos += list(F); dirs.append(u); break
                else:
                    ok = False
        if ok:
            return Atoms(syms, positions=np.array(pos))
    return None


SPECIES = {"PbX2": ("Pb", 0, 2, 0, False), "PbX2_L1": ("Pb", 0, 2, 1, False), "PbX2_L2": ("Pb", 0, 2, 2, False),
           "PbBrX": ("Pb", 1, 1, 0, False), "PbBrX_L1": ("Pb", 1, 1, 1, False),
           "CsX": ("Cs", 0, 1, 0, False), "Cs2X2": ("Cs", 0, 2, 0, True)}
for name, (metal, nbr, nx, nl, cs2) in SPECIES.items():
    d = HERE / "starts" / name; d.mkdir(parents=True, exist_ok=True)
    k = 0
    while k < N_START:
        a = one(metal, nbr, nx, nl, cs2)
        if a is None:
            print(name, "gave up at", k); break
        write(d / f"s{k:02d}.xyz", a); k += 1
    print(name, k, "starts", len(a), "atoms")
