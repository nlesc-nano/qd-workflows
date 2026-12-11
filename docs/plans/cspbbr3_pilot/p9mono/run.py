"""Cs[PbBr3] monomer species (make_starts.py): the search of ../p3x/run_free.py and ../p7cs/run.py (every start relaxed with the map protocol,
3 ps of 300 K Langevin MD + quench from the two lowest; the lowest overall kept), then the free-species treatment of
../p6cal/precursors.py on that minimum (BFGS to 1e-4 eV/A, 0.01 A central-difference Hessian). MACE-MH-1 omat_pbe
float64 (symmetrix) + D3(BJ), via ../p6cal/hess.py.
python run.py MODEL [species ...] -> out/<species>_best.xyz (tight), out/<species>_all.xyz, out/results.jsonl"""
import json, sys, time
from pathlib import Path

import numpy as np
from ase import units
from ase.io import read, write
from ase.md.langevin import Langevin
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution, Stationary, ZeroRotation

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "p6cal"))
from hess import calculator, frequencies, hessian, relax_map, tighten  # noqa: E402

calc = calculator(sys.argv[1])
species = sys.argv[2:] or sorted(p.name for p in (HERE / "starts").iterdir())
out = HERE / "out"; out.mkdir(exist_ok=True)
done = {json.loads(l)["species"] for l in open(out / "results.jsonl")} if (out / "results.jsonl").exists() else set()


def relax(a):
    a.calc = calc
    r = relax_map(a)
    return float(a.get_potential_energy()), r


for sp in species:
    if sp in done:
        continue
    t0 = time.time(); runs = []
    for f in sorted((HERE / "starts" / sp).glob("s*.xyz")):
        a = read(f)
        try:
            E, r = relax(a)
        except Exception as exc:                                   # noqa: BLE001 (MACE r_min on a bad start)
            print(sp, f.stem, "failed", str(exc)[:80], flush=True); continue
        a.info = {"start": f.stem, "stage": "relax", "E": E}
        runs.append({"start": f.stem, "stage": "relax", "E": E, "atoms": a})
    for r in sorted(runs, key=lambda r: r["E"])[:2]:
        md = r["atoms"].copy(); md.calc = calc
        MaxwellBoltzmannDistribution(md, temperature_K=300, rng=np.random.default_rng(7)); Stationary(md); ZeroRotation(md)
        Langevin(md, 1.0 * units.fs, temperature_K=300, friction=0.01 / units.fs, rng=np.random.default_rng(11)).run(3000)
        q = md.copy(); E, _ = relax(q)
        q.info = {"start": r["start"], "stage": "md_quench", "E": E}
        runs.append({"start": r["start"], "stage": "md_quench", "E": E, "atoms": q})
    runs.sort(key=lambda r: r["E"]); best = runs[0]["atoms"].copy(); best.calc = calc
    write(out / f"{sp}_all.xyz", [r["atoms"] for r in runs])
    n, fm = tighten(best, fmax=1e-4, steps=5000, small=True)
    nu = frequencies(best, hessian(best))
    write(out / f"{sp}_best.xyz", best)
    row = {"species": sp, "natoms": len(best), "formula": best.get_chemical_formula(), "E_search": runs[0]["E"],
           "E": float(best.get_potential_energy()), "start": runs[0]["start"], "stage": runs[0]["stage"], "tight_steps": n,
           "fmax": fm, "nu_cm": nu, "n_imag": sum(1 for v in nu[6:] if v < 0),
           "spread": [round(r["E"] - runs[0]["E"], 3) for r in runs], "sec": round(time.time() - t0, 1)}
    with open(out / "results.jsonl", "a") as fh:
        fh.write(json.dumps(row) + "\n")
    print(sp, len(best), "E %.4f" % row["E"], row["start"], row["stage"], "imag", row["n_imag"], f"{row['sec']} s", flush=True)
