"""The Cs[PbBr3] monomer of the Akkerman mechanism (Ivan, 2026-12-10): a wider search of the ion pair and of what binds
it, to replace the 12-start CsPbBr3_L1/L2 of ../m1 (TOPO on Pb only) and add the species missing from the pool:
  CsPbBr3_L1..L4      Cs[PbBr3] with 1-4 TOPO (Et3PO), on Pb and / or on Cs;
  CsPbBr3_A1, _A2     with the DOPA acid (Et2PO2H) of the Cs-DOPA stock;
  CsPbBr3_L1_A1, CsPbBr3_L2_A1   mixed.
Starts: a PbBr3 pyramid (Pb-Br 2.75 A, Br-Pb-Br 95 deg); Cs in three positions, over the Br3 face, bridging two Br,
or on one Br (Cs-Br 3.45 A); every ligand bound by its P=O oxygen to Pb (2.55 A, on the side away from the Br) or to
Cs (2.95 A), the split between Pb and Cs drawn at random, random direction and spin. Rejection on contacts < 2.0 A
(H-H 1.7 A). NSTART starts per species, a third in each Cs position.
python make_starts.py -> starts/<species>/sNN.xyz"""
from pathlib import Path

import numpy as np
from ase import Atoms
from ase.io import write
from rdkit import Chem
from rdkit.Chem import AllChem

HERE = Path(__file__).resolve().parent
NSTART, SEED = 24, 2029
rng = np.random.default_rng(SEED)
SPECIES = {"CsPbBr3_L1": "L", "CsPbBr3_L2": "LL", "CsPbBr3_L3": "LLL", "CsPbBr3_L4": "LLLL",
           "CsPbBr3_A1": "A", "CsPbBr3_A2": "AA", "CsPbBr3_L1_A1": "LA", "CsPbBr3_L2_A1": "LLA"}


def frag(smi):
    m = Chem.AddHs(Chem.MolFromSmiles(smi)); AllChem.EmbedMolecule(m, randomSeed=7); AllChem.MMFFOptimizeMolecule(m)
    s = [a.GetSymbol() for a in m.GetAtoms()]; x = m.GetConformer().GetPositions()
    anc = next(a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() == "O" and a.GetTotalNumHs() == 0 and a.GetFormalCharge() == 0)
    x = x - x[anc]; P = s.index("P")
    return s, x, x[P] / np.linalg.norm(x[P])


FR = {"L": frag("CCP(=O)(CC)CC"), "A": frag("CCP(=O)(O)CC")}


def rot_to(a, b):
    a, b = a / np.linalg.norm(a), b / np.linalg.norm(b); v, c = np.cross(a, b), float(a @ b)
    if np.linalg.norm(v) < 1e-9:
        e = np.eye(3)[np.argmin(np.abs(a))]
        return np.eye(3) if c > 0 else -np.eye(3) + 2 * np.outer(e, e)
    K = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    return np.eye(3) + K + K @ K * (1 - c) / (np.linalg.norm(v) ** 2)


def spin(ax, ang):
    ax = ax / np.linalg.norm(ax); K = np.array([[0, -ax[2], ax[1]], [ax[2], 0, -ax[0]], [-ax[1], ax[0], 0]])
    return np.eye(3) + np.sin(ang) * K + (1 - np.cos(ang)) * K @ K


def pyramid():
    """Pb at the origin, three Br at 2.75 A with Br-Pb-Br 95 deg, the pyramid's axis along +z (Br side)."""
    ct = np.sqrt((1 + 2 * np.cos(np.radians(95.0))) / 3)           # cos of the Br's angle to the axis
    st = np.sqrt(1 - ct ** 2)
    return np.array([[st * np.cos(p), st * np.sin(p), ct] for p in np.radians([0, 120, 240])]) * 2.75


def cs_site(br, mode):
    """Cs at 3.45 A from the Br it touches: 0 over the Br3 face, 1 bridging two Br, 2 on one Br (away from Pb)."""
    if mode == 0:
        c = br.mean(0); r = np.linalg.norm(br[0] - c); u = c / np.linalg.norm(c)
        return c + u * np.sqrt(3.45 ** 2 - r ** 2)
    if mode == 1:
        i, j = rng.choice(3, 2, replace=False); c = (br[i] + br[j]) / 2; r = np.linalg.norm(br[i] - c)
        u = c / np.linalg.norm(c)
        return c + u * np.sqrt(3.45 ** 2 - r ** 2)
    b = br[rng.integers(3)]
    return b + 3.45 * b / np.linalg.norm(b)


def ok(sym, X, new_s, new_x):
    d = np.linalg.norm(np.asarray(X)[:, None] - new_x[None], axis=2)
    hh = np.array([[a == "H" and b == "H" for b in new_s] for a in sym])
    return (d[hh] > 1.7).all() and (d[~hh] > 2.0).all()


def build(ligs, mode):
    br = pyramid(); cs = cs_site(br, mode)
    sym, X = ["Pb", "Br", "Br", "Br", "Cs"], [[0, 0, 0], *br.tolist(), cs.tolist()]
    for lg in rng.permutation(list(ligs)):
        s, x, ax = FR[lg]
        for _try in range(800):
            u = rng.normal(size=3); u /= np.linalg.norm(u)
            if rng.random() < 0.5:                                   # on Pb, on the side away from the Br
                if u[2] > 0.2:
                    continue
                o = 2.55 * u
            else:                                                    # on Cs, pointing away from Pb
                if u @ (cs / np.linalg.norm(cs)) < -0.2:
                    continue
                o = cs + 2.95 * u
            nx = x @ (spin(u, rng.uniform(0, 2 * np.pi)) @ rot_to(ax, u)).T + o
            if ok(sym, X, s, nx):
                sym += s; X += nx.tolist(); break
        else:
            return None
    return Atoms(sym, positions=X)


if __name__ == "__main__":
    for sp, ligs in SPECIES.items():
        d = HERE / "starts" / sp; d.mkdir(parents=True, exist_ok=True); n = 0
        while n < NSTART:
            a = build(ligs, n % 3)
            if a is not None:
                write(d / f"s{n:02d}.xyz", a); n += 1
        print(sp, len(a), a.get_chemical_formula())
