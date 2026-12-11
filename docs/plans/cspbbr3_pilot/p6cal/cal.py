"""Calibration set of the CsPbBr3 map (calset.json, 25 relaxed states): for each state
  1. tight relaxation from the map structure (LBFGS, then FIRE, to 1e-3 eV/A) and a 0.01 A central-difference Hessian
     -> harmonic frequencies for F_vib;
  2. anneal: Langevin MD at T_ANNEAL (20 ps, 2 fs, every atom free) from the map structure, then the map's
     relaxation protocol -> E_anneal - E_map for the anneal correction.
python cal.py MODEL KEY... -> out/cal.jsonl, out/tight/<key>.xyz, out/anneal/<key>.xyz"""
import json, sys, time
from pathlib import Path

import numpy as np
from ase import units
from ase.io import read, write
from ase.md.langevin import Langevin
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution, Stationary, ZeroRotation

from hess import calculator, frequencies, hessian, relax_map, tighten

T_ANNEAL, PS, DT = 400.0, 20.0, 2.0
HERE = Path(__file__).resolve().parent
calc = calculator(sys.argv[1])
for d in ("tight", "anneal"):
    (HERE / "out" / d).mkdir(parents=True, exist_ok=True)
done = set()
if (HERE / "out" / "cal.jsonl").exists():
    done = {json.loads(l)["key"] for l in open(HERE / "out" / "cal.jsonl")}


def kabsch_rms(x, y):
    x = x - x.mean(0); y = y - y.mean(0)
    u, s, vt = np.linalg.svd(x.T @ y)
    d = np.sign(np.linalg.det(u @ vt))
    r = u @ np.diag([1, 1, d]) @ vt
    return float(np.sqrt(((x @ r - y) ** 2).sum(1).mean()))


for key in sys.argv[2:]:
    if key in done:
        continue
    row = {"key": key}
    a0 = read(HERE / "xyz" / f"{key}.xyz")
    # 1. Hessian
    t = time.time(); a = a0.copy(); a.calc = calc
    row["E_map"] = float(a.get_potential_energy())
    n, fmax = tighten(a, fmax=1e-3, steps=6000)
    H = hessian(a); nu = frequencies(a, H); del H
    write(HERE / "out" / "tight" / f"{key}.xyz", a)
    row.update({"natoms": len(a), "E_tight": float(a.get_potential_energy()), "tight_steps": n, "tight_fmax": fmax,
                "nu_cm": nu, "n_imag": sum(1 for v in nu[6:] if v < 0), "rms_tight": kabsch_rms(a0.positions, a.positions),
                "sec_hess": round(time.time() - t, 1)})
    # 2. anneal
    t = time.time(); b = a0.copy(); b.calc = calc
    MaxwellBoltzmannDistribution(b, temperature_K=T_ANNEAL, rng=np.random.default_rng(0))
    Stationary(b); ZeroRotation(b)
    md = Langevin(b, DT * units.fs, temperature_K=T_ANNEAL, friction=0.01 / units.fs, rng=np.random.default_rng(1))
    Tk = []
    md.attach(lambda: Tk.append(float(b.get_temperature())), interval=250)
    md.run(int(PS * 1000 / DT))
    b.set_velocities(np.zeros_like(b.positions))
    rx = relax_map(b)
    write(HERE / "out" / "anneal" / f"{key}.xyz", b)
    row.update({"T_anneal": T_ANNEAL, "ps": PS, "T_mean": float(np.mean(Tk[len(Tk) // 2:])),
                "E_anneal": float(b.get_potential_energy()), "anneal_relax": rx,
                "rms_anneal": kabsch_rms(a0.positions, b.positions), "sec_anneal": round(time.time() - t, 1)})
    with open(HERE / "out" / "cal.jsonl", "a") as fh:
        fh.write(json.dumps(row) + "\n")
    print(key, len(a0), "tight dE", round(row["E_tight"] - row["E_map"], 4), "imag", row["n_imag"],
          "low", [round(v, 1) for v in nu[6:10]], "anneal dE", round(row["E_anneal"] - row["E_map"], 3),
          "rms", round(row["rms_anneal"], 2), f"{row['sec_hess']}+{row['sec_anneal']} s", flush=True)
