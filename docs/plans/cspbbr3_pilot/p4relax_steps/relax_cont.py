"""Continue a relaxation that stopped at the step cap: LBFGS from out/xyz/<key>.xyz (no new rattle) to 0.01 eV/A.
Writes the structure back and a line in out/rows_cont.jsonl (the row of the first part stays in its file).
CONT_OPT=fire uses FIRE instead, for states where LBFGS does not settle.
python relax_cont.py MODEL key [key ...]"""
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
from ase.calculators.mixing import SumCalculator
from ase.io import read, write
from ase.optimize import FIRE, LBFGS
from torch_dftd.torch_dftd3_calculator import TorchDFTD3Calculator
from symmetrix.experimental import MACEFoundation

HERE = Path(__file__).resolve().parent
calc = SumCalculator([MACEFoundation(sys.argv[1], device="cuda", dtype="float64"),
                      TorchDFTD3Calculator(device="cuda", damping="bj", xc="pbe")])
for key in sys.argv[2:]:
    t0 = time.time()
    a = read(HERE / "out" / "xyz" / f"{key}.xyz")
    a.calc = calc
    E0 = float(a.get_potential_energy())
    fire = os.environ.get("CONT_OPT") == "fire"
    opt = FIRE(a, logfile=None) if fire else LBFGS(a, logfile=None, maxstep=0.1)
    opt.run(fmax=0.01, steps=12000)
    E = float(a.get_potential_energy()); fm = float(np.abs(a.get_forces()).max())
    write(HERE / "out" / "xyz" / f"{key}.xyz", a)
    row = {"key": key, "continued": True, "natoms": len(a), "E_before": E0, "E": E, "fmax": fm, "opt": "FIRE" if fire else "LBFGS", "steps": int(opt.nsteps),
           "converged": bool(fm <= 0.0101), "sec": round(time.time() - t0, 1)}
    with open(HERE / "out" / "rows_cont.jsonl", "a") as fh:
        fh.write(json.dumps(row) + "\n")
    print(row, flush=True)
