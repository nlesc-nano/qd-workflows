"""Reference energies for the grand potential of the CsPbBr3 map, with the map's calculator
(MACE-MH-1 omat_pbe float64 via symmetrix + D3(BJ)):
- free CsBr, (CsBr)2 and PbBr2: relax to 1e-4 eV/A, finite-difference Hessian (0.01 A), harmonic frequencies;
- bulk CsPbBr3: cubic 1x1x1 cell and a rattled 2x2x2 cell (room for octahedral tilts), positions and cell relaxed.
python free_ref.py MODEL -> free_ref.json"""
import json
import sys
from pathlib import Path

import numpy as np
from ase import Atoms
from ase.build import make_supercell
from ase.calculators.mixing import SumCalculator
from ase.filters import FrechetCellFilter
from ase.io import read, write
from ase.optimize import BFGS, FIRE, LBFGS
from ase.vibrations import Vibrations
from torch_dftd.torch_dftd3_calculator import TorchDFTD3Calculator
from symmetrix.experimental import MACEFoundation

HERE = Path(__file__).resolve().parent
calc = SumCalculator([MACEFoundation(sys.argv[1], device="cuda", dtype="float64"),
                      TorchDFTD3Calculator(device="cuda", damping="bj", xc="pbe")])
out = {}
mols = {"CsBr": Atoms("CsBr", positions=[[0, 0, 0], [3.1, 0, 0]]),
        "Cs2Br2": Atoms("CsBrCsBr", positions=[[0, 0, 0], [2.4, 2.4, 0], [4.8, 0, 0], [2.4, -2.4, 0]]),
        "PbBr2": read(HERE / "PbBr2_best.xyz")}
for name, a in mols.items():
    a = a.copy(); a.calc = calc
    BFGS(a, logfile=None).run(fmax=1e-4, steps=2000)
    E = float(a.get_potential_energy())
    vib = Vibrations(a, name=str(HERE / f"vib_{name}"), delta=0.01, nfree=2)
    vib.clean(); vib.run(); en = vib.get_energies(); vib.clean()
    write(HERE / f"{name}_opt.xyz", a)
    lin = len(a) == 2
    nzero = 5 if lin else 6
    freq = sorted(np.real(en).tolist(), key=abs)  # eV; the nzero smallest are translations/rotations
    out[name] = {"E": E, "fmax": float(np.abs(a.get_forces()).max()), "vib_eV": freq[nzero:], "trrot_eV": freq[:nzero],
                 "imag": [float(np.imag(x)) for x in en if abs(np.imag(x)) > 1e-6], "geometry": "linear" if lin else "nonlinear",
                 "symbols": a.get_chemical_symbols(), "positions": a.positions.tolist(),
                 "d": [float(a.get_distance(i, j)) for i in range(len(a)) for j in range(i + 1, len(a))]}
    print(name, out[name]["E"], [round(x * 8065.54, 1) for x in out[name]["vib_eV"]], flush=True)
# bulk
a0 = 5.87
cub = Atoms("CsPbBr3", scaled_positions=[[0, 0, 0], [.5, .5, .5], [.5, .5, 0], [.5, 0, .5], [0, .5, .5]], cell=[a0] * 3, pbc=True)
for name, b in (("bulk_cubic", cub.copy()), ("bulk_2x2x2", make_supercell(cub, 2 * np.eye(3)))):
    if name == "bulk_2x2x2":
        b.positions += np.random.default_rng(0).normal(scale=0.15, size=b.positions.shape)
    b.calc = calc
    f = FrechetCellFilter(b)
    FIRE(f, logfile=None).run(fmax=0.05, steps=3000)
    LBFGS(f, logfile=None).run(fmax=0.002, steps=5000)
    n = len(b) // 5
    out[name] = {"E": float(b.get_potential_energy()), "n_fu": n, "E_per_fu": float(b.get_potential_energy()) / n,
                 "cell": b.cell.cellpar().tolist(), "fmax": float(np.abs(b.get_forces()).max())}
    write(HERE / f"{name}_opt.xyz", b)
    print(name, out[name], flush=True)
json.dump(out, open(HERE / "free_ref.json", "w"), indent=1)
