"""Map relaxations of the rebuilt CsPbBr3 map on Hyperion (p4relax/relax_map.py with MACE's own calculator in place of
symmetrix, same model and protocol): added halide (Cl placeholder of the builder) -> Br, rattle 0.05 A (seed 0),
MACE-MH-1 omat_pbe head float64 (mace MACECalculator) + D3(BJ), FIRE to 0.1 then LBFGS to 0.01 eV/A (4,000 steps; if it is not there, FIRE again to 0.01). Reads xyz_in/<key>.xyz, writes out/xyz/<key>.xyz and a line in
out/rows_<tag>.jsonl; keys already in any rows file are skipped (restartable).
python relax_map.py MODEL tasks.txt TAG"""
import glob
import json
import sys
import time
from pathlib import Path

import numpy as np
import torch
from ase.calculators.mixing import SumCalculator
from ase.io import read, write
from ase.optimize import FIRE, LBFGS
from torch_dftd.torch_dftd3_calculator import TorchDFTD3Calculator
from mace.calculators import MACECalculator

import os
HERE = Path(os.environ.get("RELAX_DIR", Path(__file__).resolve().parent))
SEED, RATTLE = 0, 0.05
calc = SumCalculator([MACECalculator(model_paths=sys.argv[1], device="cuda", default_dtype="float64", head="omat_pbe"),
                      TorchDFTD3Calculator(device="cuda", damping="bj", xc="pbe")])
keys = Path(sys.argv[2]).read_text().split()
out = HERE / "out"; (out / "xyz").mkdir(parents=True, exist_ok=True)
res = out / f"rows_{sys.argv[3]}.jsonl"
done = {json.loads(l)["key"] for f in glob.glob(str(out / "rows_*.jsonl")) for l in open(f) if json.loads(l).get("status") == "ok"}
for key in keys:
    if key in done:
        continue
    t0 = time.time()
    row = {"key": key, "seed": SEED}
    try:
        a = read(HERE / "xyz_in" / f"{key}.xyz")
        sym = ["Br" if s == "Cl" else s for s in a.get_chemical_symbols()]
        row.update(natoms=len(a), added_Br=len(a) - sum(1 for s, t in zip(sym, a.get_chemical_symbols()) if s == t),
                   **{e: sym.count(e) for e in ("Cs", "Pb", "Br")})
        a.set_chemical_symbols(sym)
        a.positions += np.random.default_rng(SEED).normal(scale=RATTLE, size=a.positions.shape)
        a.calc = calc
        row["E_start"] = float(a.get_potential_energy())
        f1 = FIRE(a, logfile=None); f1.run(fmax=0.1, steps=2000)
        opt = LBFGS(a, logfile=None, maxstep=0.1)
        opt.run(fmax=0.01, steps=4000)
        if np.abs(a.get_forces()).max() > 0.0101:        # LBFGS can stall at the cap where FIRE settles in a few hundred steps
            f2 = FIRE(a, logfile=None); f2.run(fmax=0.01, steps=12000); row["fire2_steps"] = int(f2.nsteps)
        E = float(a.get_potential_energy()); fm = float(np.abs(a.get_forces()).max())
        write(out / "xyz" / f"{key}.xyz", a)
        row.update(status="ok", E=E, fmax=fm, fire_steps=int(f1.nsteps), lbfgs_steps=int(opt.nsteps), converged=bool(fm <= 0.0101))
    except Exception as exc:
        row["status"] = f"{type(exc).__name__}: {exc}"[:300]
        torch.cuda.empty_cache()
    row["sec"] = round(time.time() - t0, 1)
    with open(res, "a") as fh:
        fh.write(json.dumps(row) + "\n")
    print(key, row.get("natoms"), row["status"][:60], "E %.4f" % row.get("E", float("nan")), "fmax %.3f" % row.get("fmax", float("nan")),
          row.get("fire_steps"), row.get("lbfgs_steps"), row["sec"], "s", flush=True)
