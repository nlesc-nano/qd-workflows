"""(Copy of ../m1/run_m1.py for the free DOPA species; geo() uses Cs when there is no Pb.)
Relax every start of every m = 1 species (MACE-MH-1 omat_pbe + D3(BJ), FIRE to 0.1 then LBFGS to 0.01 eV/A),
then 3 ps of 300 K Langevin MD + quench from the two lowest; the species keeps its lowest structure overall.
python run_m1.py MODEL [species ...] -> out/<species>_best.xyz, out/<species>_all.xyz, out/results.jsonl"""
import json, sys, time
from pathlib import Path

import numpy as np
from ase import units
from ase.calculators.mixing import SumCalculator
from ase.io import read, write
from ase.md.langevin import Langevin
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution, Stationary, ZeroRotation
from ase.optimize import FIRE, LBFGS
from torch_dftd.torch_dftd3_calculator import TorchDFTD3Calculator

HERE = Path(__file__).resolve().parent
if sys.argv[1].endswith(".json"):  # symmetrix extraction of MACE-MH-1 omat_pbe (same numbers, ~50x faster)
    from symmetrix.experimental import MACEFoundation
    mace = MACEFoundation(sys.argv[1], device="cuda", dtype="float64")
else:
    from mace.calculators import MACECalculator
    mace = MACECalculator(model_paths=sys.argv[1], head="omat_pbe", default_dtype="float64", device="cuda")
calc = SumCalculator([mace, TorchDFTD3Calculator(device="cuda", damping="bj", xc="pbe")])
species = sys.argv[2:] or sorted(p.name for p in (HERE / "starts").iterdir())
out = HERE / "out"; out.mkdir(exist_ok=True)


def relax(a):
    a.calc = calc
    FIRE(a, logfile=None).run(fmax=0.1, steps=1500)
    opt = LBFGS(a, logfile=None, maxstep=0.1)
    opt.run(fmax=0.01, steps=3000)
    return float(a.get_potential_energy()), int(opt.nsteps), float(np.abs(a.get_forces()).max())


def geo(a):
    s = np.array(a.get_chemical_symbols()); X = a.positions
    pb = X[s == ("Pb" if "Pb" in s else "Cs")][0]; br = X[s == "Br"] - pb
    d = np.linalg.norm(br, axis=1)
    ang = [float(np.degrees(np.arccos(np.clip(np.dot(br[i], br[j]) / d[i] / d[j], -1, 1))))
           for i in range(len(br)) for j in range(i + 1, len(br)) if d[i] < 3.6 and d[j] < 3.6]
    o = X[s == "O"] - pb
    return {"PbBr": sorted(np.round(d, 2).tolist()), "BrPbBr": sorted(np.round(ang, 1).tolist()),
            "PbO": sorted(np.round(np.linalg.norm(o, axis=1), 2).tolist())}


for sp in species:
    t0 = time.time()
    runs = []
    for f in sorted((HERE / "starts" / sp).glob("s*.xyz")):
        a = read(f)
        E, n, fm = relax(a)
        a.info = {"start": f.stem, "stage": "relax", "E": E}
        runs.append({"start": f.stem, "stage": "relax", "E": E, "steps": n, "fmax": fm, "atoms": a})
    organic = any(s in ("C", "H", "O", "P") for s in runs[0]["atoms"].get_chemical_symbols())
    dt = 1.0 if organic else 2.0
    for r in sorted(runs, key=lambda r: r["E"])[:2]:
        md = r["atoms"].copy(); md.calc = calc
        MaxwellBoltzmannDistribution(md, temperature_K=300, rng=np.random.default_rng(7))
        Stationary(md); ZeroRotation(md)
        Langevin(md, dt * units.fs, temperature_K=300, friction=0.01 / units.fs,
                 rng=np.random.default_rng(11)).run(int(3000 / dt))
        q = md.copy()
        E, n, fm = relax(q)
        q.info = {"start": r["start"], "stage": "md_quench", "E": E}
        runs.append({"start": r["start"], "stage": "md_quench", "E": E, "steps": n, "fmax": fm, "atoms": q})
    runs.sort(key=lambda r: r["E"])
    best = runs[0]
    write(out / f"{sp}_best.xyz", best["atoms"])
    write(out / f"{sp}_all.xyz", [r["atoms"] for r in runs])
    row = {"species": sp, "natoms": len(best["atoms"]), "E": best["E"], "start": best["start"], "stage": best["stage"],
           "fmax": best["fmax"], **geo(best["atoms"]),
           "all": [{k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items() if k != "atoms"} for r in runs],
           "sec": round(time.time() - t0, 1)}
    with open(out / "results.jsonl", "a") as fh:
        fh.write(json.dumps(row) + "\n")
    print(sp, "E", round(best["E"], 4), best["start"], best["stage"], "Br-Pb-Br", row["BrPbBr"], "Pb-O", row["PbO"],
          f"{row['sec']} s", flush=True)
