"""Pilot: do small CsPbBr3 builder dots keep the perovskite lattice? For every in/*.xyz (builder output; its Cl
placeholders are bromide and become Br): relax (MACE-MH-1 omat_pbe float64 + D3(BJ), FIRE then LBFGS to 0.01 eV/A),
then 5 ps Langevin MD at 300 K from the relaxed structure, then quench the last frame the same way.
Writes out/<name>_relax.xyz, _md.xyz (a frame every 250 fs), _quench.xyz and results.jsonl.
python relax_md.py MODEL [names...]"""
import json
import sys
import time
from pathlib import Path

import numpy as np
from ase import units
from ase.calculators.mixing import SumCalculator
from ase.io import read, write
from ase.md.langevin import Langevin
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution, Stationary, ZeroRotation
from ase.optimize import FIRE, LBFGS

from torch_dftd.torch_dftd3_calculator import TorchDFTD3Calculator

FMAX, T, PS = 0.01, 300.0, 5.0
HERE = Path(__file__).resolve().parent
model = sys.argv[1]
names = sys.argv[2:] or sorted(p.stem for p in (HERE / "in").glob("*.xyz"))
if model.endswith(".json"):  # symmetrix extraction of MACE-MH-1 omat_pbe (same numbers, ~50x faster)
    from symmetrix.experimental import MACEFoundation
    mace = MACEFoundation(model, device="cuda", dtype="float64")
else:
    from mace.calculators import MACECalculator
    mace = MACECalculator(model_paths=model, head="omat_pbe", default_dtype="float64", device="cuda")
d3 = TorchDFTD3Calculator(device="cuda", damping="bj", xc="pbe")
calc = SumCalculator([mace, d3])
out = HERE / "out"
out.mkdir(exist_ok=True)
done = set()
res_f = out / "results.jsonl"
if res_f.exists():
    done = {json.loads(l)["name"] for l in res_f.read_text().splitlines()}


def relax(a, tag):
    a.calc = calc
    n1 = FIRE(a, logfile=None).run(fmax=0.1, steps=1500) or 0
    opt = LBFGS(a, logfile=None, maxstep=0.1)
    opt.run(fmax=FMAX, steps=4000)
    f = float(np.abs(a.get_forces()).max())
    return {f"{tag}_E": float(a.get_potential_energy()), f"{tag}_steps": int(opt.nsteps), f"{tag}_fmax": f}


for name in names:
    if name in done:
        continue
    t0 = time.time()
    a = read(HERE / "in" / f"{name}.xyz")
    a.set_chemical_symbols(["Br" if s == "Cl" else s for s in a.get_chemical_symbols()])
    a.center(vacuum=0.0)
    row = {"name": name, "natoms": len(a)}
    row.update(relax(a, "relax"))
    write(out / f"{name}_relax.xyz", a)
    organic = any(s in ("C", "H", "O", "P") for s in a.get_chemical_symbols())
    dt = 1.0 if organic else 2.0
    nsteps = int(PS * 1000 / dt)
    md = a.copy()
    md.calc = calc
    MaxwellBoltzmannDistribution(md, temperature_K=T, rng=np.random.default_rng(7))
    Stationary(md)
    ZeroRotation(md)
    dyn = Langevin(md, dt * units.fs, temperature_K=T, friction=0.01 / units.fs, rng=np.random.default_rng(11))
    frames = []
    dyn.attach(lambda: frames.append(md.copy()), interval=int(250 / dt))
    dyn.run(nsteps)
    write(out / f"{name}_md.xyz", frames)
    row["md_ps"], row["md_dt_fs"] = PS, dt
    q = md.copy()
    row.update(relax(q, "quench"))
    write(out / f"{name}_quench.xyz", q)
    row["sec"] = round(time.time() - t0, 1)
    with open(res_f, "a") as fh:
        fh.write(json.dumps(row) + "\n")
    print(json.dumps(row), flush=True)
