"""Cs4PbBr6 and Cs3PbBr5 from the geometries one expects: a PbBr6 octahedron with 4 Cs on alternate faces (Td),
and a square-pyramidal PbBr5 with 3 Cs on faces, plus the as-built lattice cuts (Cs on the cube corners at 5.15 A).
Each start as is and rattled 0.03 A (2 seeds); relax only (FIRE 0.1, LBFGS 0.01), no MD. Then finite-difference
frequencies of the lowest result that keeps CN 6 (Cs4PbBr6) or CN 5 (Cs3PbBr5): an imaginary mode = saddle point.
python oct_test.py MODEL -> oct/<name>.xyz, oct/results.json"""
import json, sys, warnings
from pathlib import Path

import numpy as np
from ase import Atoms
from ase.io import read, write
from ase.optimize import FIRE, LBFGS
from ase.vibrations import Vibrations

warnings.filterwarnings("ignore")
HERE = Path(__file__).resolve().parent
OUT = HERE / "oct"; OUT.mkdir(exist_ok=True)
model = sys.argv[1]
if model.endswith(".json"):
    from symmetrix.experimental import MACEFoundation
    mace = MACEFoundation(model, device="cuda", dtype="float64")
else:
    from mace.calculators import MACECalculator
    mace = MACECalculator(model_paths=model, head="omat_pbe", default_dtype="float64", device="cuda")
from ase.calculators.mixing import SumCalculator
from torch_dftd.torch_dftd3_calculator import TorchDFTD3Calculator
calc = SumCalculator([mace, TorchDFTD3Calculator(device="cuda", xc="pbe", damping="bj")])

OCT = np.array([[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]], float)
TET = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / np.sqrt(3)


def mol(br_dirs, cs_dirs, d_br, d_cs):
    return Atoms(["Pb"] + ["Br"] * len(br_dirs) + ["Cs"] * len(cs_dirs),
                 positions=np.vstack([np.zeros(3), d_br * br_dirs, d_cs * cs_dirs]))


starts = {}
for d in (4.0, 4.3, 4.6):
    starts[f"Cs4PbBr6_oct_Td_{d}"] = mol(OCT, TET, 3.05, d)
    # Cs3PbBr5: octahedron without the -z Br; drop a Cs below (z < 0) or above (z > 0) the open site's plane
    starts[f"Cs3PbBr5_sqpyr_dropLow_{d}"] = mol(OCT[:5], TET[[0, 1, 3]], 3.0, d)
    starts[f"Cs3PbBr5_sqpyr_dropHigh_{d}"] = mol(OCT[:5], TET[[1, 2, 3]], 3.0, d)
for name, src in (("Cs4PbBr6_latticecut", "cut_m1_k3"), ("Cs3PbBr5_latticecut", "row1_m1_k2")):
    starts[name] = read(HERE.parent / f"pilot2/in/{src}.xyz")
for name in list(starts):
    for seed in (1, 2):
        a = starts[name].copy()
        a.positions += np.random.default_rng(seed).normal(scale=0.03, size=a.positions.shape)
        starts[f"{name}_r{seed}"] = a


def relax(a):
    a.calc = calc
    FIRE(a, logfile=None).run(fmax=0.1, steps=1500)
    opt = LBFGS(a, logfile=None, maxstep=0.1)
    opt.run(fmax=0.005, steps=4000)
    return float(a.get_potential_energy()), float(np.abs(a.get_forces()).max())


def dists(a, el):
    s = a.get_chemical_symbols(); pb = s.index("Pb")
    return sorted(round(float(a.get_distance(pb, i)), 2) for i, x in enumerate(s) if x == el)


rows = []
for name, a in starts.items():
    E, fm = relax(a)
    br = dists(a, "Br")
    cn = sum(x < 3.5 for x in br)
    rows.append({"name": name, "E": round(E, 4), "fmax": fm, "CN": cn, "PbBr": br, "PbCs": dists(a, "Cs")})
    write(OUT / f"{name}.xyz", a)
    print(f"{name:34s} E {E:10.4f}  CN {cn}  Pb-Br {br}  Pb-Cs {rows[-1]['PbCs']}", flush=True)

for sp, cn_full in (("Cs4PbBr6", 6), ("Cs3PbBr5", 5)):
    cand = sorted((r for r in rows if r["name"].startswith(sp) and r["CN"] == cn_full), key=lambda r: r["E"])
    if not cand:
        print(sp, f"no relaxed structure keeps CN {cn_full}", flush=True); continue
    r = cand[0]
    a = read(OUT / f"{r['name']}.xyz"); a.calc = calc
    vib = Vibrations(a, name=str(OUT / f"vib_{sp}"), delta=0.01, nfree=2)
    vib.clean(); vib.run()
    f = vib.get_frequencies()
    r["freq_cm1_lowest"] = [complex(x).real if abs(complex(x).imag) < 1e-9 else -abs(complex(x).imag) for x in f[:9]]
    vib.clean()
    print(sp, "lowest CN", cn_full, r["name"], "E", r["E"], "lowest modes (cm-1, negative = imaginary):",
          np.round(r["freq_cm1_lowest"], 1).tolist(), flush=True)

json.dump(rows, open(OUT / "results.json", "w"), indent=1)
