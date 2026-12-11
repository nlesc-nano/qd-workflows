"""Cs-DOPA exchange pilot: relax reference and exchanged dots with the map protocol (rattle 0.05 A, MACE-MH-1 omat_pbe
float64 via symmetrix + D3(BJ), FIRE to 0.1 then LBFGS to 0.01 eV/A). A task is NAME:SEED with NAME a file of ref/
or ex/ (ref first). Writes out/<NAME>_s<SEED>.xyz and a line in out/dots.jsonl; tasks already there are skipped.
python relax_dots.py MODEL NAME:SEED ..."""
import json
import sys
import time
from pathlib import Path

import numpy as np
from ase.calculators.mixing import SumCalculator
from ase.io import read, write
from ase.optimize import FIRE, LBFGS
from torch_dftd.torch_dftd3_calculator import TorchDFTD3Calculator

HERE = Path(__file__).resolve().parent
from symmetrix.experimental import MACEFoundation
calc = SumCalculator([MACEFoundation(sys.argv[1], device="cuda", dtype="float64"),
                      TorchDFTD3Calculator(device="cuda", damping="bj", xc="pbe")])
out = HERE / "out"; out.mkdir(exist_ok=True)
res = out / "dots.jsonl"
done = {json.loads(l)["task"] for l in res.read_text().splitlines()} if res.exists() else set()
for task in sys.argv[2:]:
    if task in done:
        continue
    name, seed = task.split(":")
    f = HERE / "ref" / f"{name}.xyz"
    kind = "ref"
    if not f.exists():
        f, kind = HERE / "ex" / f"{name}.xyz", "ex"
    a = read(f)
    a.positions += np.random.default_rng(int(seed)).normal(scale=0.05, size=a.positions.shape)
    a.calc = calc
    t0 = time.time()
    FIRE(a, logfile=None).run(fmax=0.1, steps=2000)
    opt = LBFGS(a, logfile=None, maxstep=0.1)
    opt.run(fmax=0.01, steps=4000)
    E = float(a.get_potential_energy()); fm = float(np.abs(a.get_forces()).max())
    write(out / f"{name}_s{seed}.xyz", a)
    row = {"task": task, "name": name, "kind": kind, "seed": int(seed), "natoms": len(a), "E": E,
           "lbfgs_steps": int(opt.nsteps), "fmax": fm, "sec": round(time.time() - t0, 1)}
    with open(res, "a") as fh:
        fh.write(json.dumps(row) + "\n")
    print(task, kind, len(a), "E %.4f" % E, "fmax %.3f" % fm, row["sec"], "s", flush=True)
