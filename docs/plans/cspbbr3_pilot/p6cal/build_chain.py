"""Real-chain Cs-DOPA for the chain term of the solvation (DOPA = bis(2,4,4-trimethylpentyl)phosphinate, the
commercial diisooctylphosphinic acid):
  free: NCONF RDKit conformers of the anion (ETKDG + MMFF), Cs placed in the P-O-O frame exactly where it sits in the
        relaxed ethyl CsX (../p3x/out/CsX_best.xyz) -> chain/free_cNN.xyz;
  bound: the builder's exchange of the same Br as the ethyl single site (2f5bf1ffc91c912e_X1s, Br 27) on the
        as-built 62-atom dot, with seeds 7-10 (ligand conformers) -> chain/bound_sNN.xyz, core in ref order + ligand.
python build_chain.py -> chain/*.xyz, chain.json (core_idx for the shared rattle)"""
import json
from pathlib import Path

import numpy as np
from ase import Atoms
from ase.io import read, write
from rdkit import Chem
from rdkit.Chem import AllChem
from scipy.spatial import cKDTree

from build_lig import DOPA, builder

HERE = Path(__file__).resolve().parent
SMI = "CC(CC(C)(C)C)CP(=O)(O)CC(C)CC(C)(C)C"
NCONF, KEY, SITE = 8, "2f5bf1ffc91c912e", 27
(HERE / "chain").mkdir(exist_ok=True); rows = []


def frame(P, O1, O2):
    """Orthonormal frame at P: e1 along the O-O bisector, e2 along O1-O2."""
    b = (O1 + O2) / 2 - P; e1 = b / np.linalg.norm(b)
    e2 = O2 - O1; e2 -= e2 @ e1 * e1; e2 /= np.linalg.norm(e2)
    return np.array([e1, e2, np.cross(e1, e2)])


# Cs in the P-O-O frame of the relaxed ethyl CsX
ref = read(HERE.parent / "p3x" / "out" / "CsX_best.xyz"); s = np.array(ref.get_chemical_symbols()); x = ref.positions
iP = int(np.flatnonzero(s == "P")[0]); iO = np.flatnonzero(s == "O"); iCs = int(np.flatnonzero(s == "Cs")[0])
M = frame(x[iP], x[iO[0]], x[iO[1]]); cs_loc = M @ (x[iCs] - x[iP])

mol = Chem.AddHs(Chem.MolFromSmiles(SMI.replace("(O)", "([O-])")))
cids = AllChem.EmbedMultipleConfs(mol, numConfs=NCONF * 4, randomSeed=2026)
AllChem.MMFFOptimizeMoleculeConfs(mol, maxIters=2000)
sym = [a.GetSymbol() for a in mol.GetAtoms()]
P = sym.index("P"); Os = [i for i, e in enumerate(sym) if e == "O"]
# keep NCONF conformers spread in radius of gyration (folded to extended)
conf = [mol.GetConformer(c).GetPositions() for c in cids]
rg = np.array([np.sqrt(((c - c.mean(0)) ** 2).sum(1).mean()) for c in conf])
pick = np.argsort(rg)[np.linspace(0, len(rg) - 1, NCONF).astype(int)]
for j, k in enumerate(pick):
    X = conf[k]; Mk = frame(X[P], X[Os[0]], X[Os[1]])
    a = Atoms(["Cs"] + sym, positions=np.vstack([X[P] + Mk.T @ cs_loc, X]))
    d = np.linalg.norm(a.positions[1:] - a.positions[0], axis=1)
    name = f"free_c{j:02d}"; write(HERE / "chain" / f"{name}.xyz", a)
    rows.append({"name": name, "kind": "free", "natoms": len(a), "rg": float(rg[k]), "cs_min_d": float(d.min())})
    print(name, len(a), "Rg %.2f" % rg[k], "Cs nearest %.2f" % d.min())

# bound: one real-chain DOPA on the ethyl X1s site
a = read(HERE / "ref" / f"{KEY}.xyz"); el = np.array(a.get_chemical_symbols()); x = a.positions; N = len(a)
yaml = DOPA.replace('"CCP(=O)(O)CC"', f'"{SMI}"')
for seed in (7, 8, 9, 10):
    e2 = el.copy(); e2[SITE] = "I"
    inp = HERE / "work" / f"chain_s{seed}_in.xyz"; write(inp, Atoms(list(e2), positions=x))
    o = HERE / "work" / f"chain_s{seed}.xyz"
    log = builder(yaml.replace("seed: 7", f"seed: {seed}"), inp, o)
    if "Exchanged 1 native" not in log:
        print("seed", seed, "no exchange"); continue
    b = read(o); bs = np.array(b.get_chemical_symbols())
    core = np.flatnonzero(np.isin(bs, ["Cs", "Pb", "Br"])); lig = np.flatnonzero(~np.isin(bs, ["Cs", "Pb", "Br"]))
    keep = np.delete(np.arange(N), SITE)
    dd, jj = cKDTree(b.positions[core]).query(x[keep]); assert dd.max() < 1e-3
    c = Atoms(list(el[keep]) + list(bs[lig]), positions=np.vstack([b.positions[core][jj], b.positions[lig]]))
    dmin = float(cKDTree(c.positions[:N - 1]).query(c.positions[N - 1:])[0].min())
    name = f"bound_s{seed:02d}"; write(HERE / "chain" / f"{name}.xyz", c)
    rows.append({"name": name, "kind": "bound", "key": KEY, "natoms": len(c), "core_idx": keep.tolist() + [-1] * len(lig),
                 "dmin_core": dmin})
    print(name, len(c), b[lig].get_chemical_formula(), "closest ligand-core %.2f" % dmin)
json.dump(rows, open(HERE / "chain.json", "w"))
