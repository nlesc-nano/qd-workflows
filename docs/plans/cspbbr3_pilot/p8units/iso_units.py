"""Isomer search of the smallest clusters (Ivan, 2026-12-09): in every composition bin (N_Cs, N_Pb) with N_Pb <= PB_ISO,
the two lowest relaxed states (map states and unit intermediates alike) get 3 ps of 300 K Langevin MD and a quench with
the map protocol, as the free-species search (../p3x/run_free.py). A quenched structure lower than every relaxed state
of its bin by more than 0.01 eV is kept as a new state <key>_q (same composition; joined to its start by an iso step).
python iso_units.py MODEL bins.json TAG -> out/xyz/<key>_q.xyz, out/iso_<TAG>.jsonl"""
import json
import sys
import time
from pathlib import Path

import numpy as np
from ase import units
from ase.io import read, write
from ase.md.langevin import Langevin
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution, Stationary, ZeroRotation

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "p6cal"))
from hess import calculator, relax_map  # noqa: E402

calc = calculator(sys.argv[1])
jobs = json.load(open(sys.argv[2]))                   # [{bin, E_min, starts: [[key, path], ...]}]
res = HERE / "out" / f"iso_{sys.argv[3]}.jsonl"
done = {json.loads(l)["start"] for l in open(res)} if res.exists() else set()
for j in jobs:
    for key, path in j["starts"]:
        if key in done:
            continue
        t0 = time.time(); a = read(HERE.parent / path); a.calc = calc
        MaxwellBoltzmannDistribution(a, temperature_K=300, rng=np.random.default_rng(7)); Stationary(a); ZeroRotation(a)
        Langevin(a, 2.0 * units.fs, temperature_K=300, friction=0.01 / units.fs, rng=np.random.default_rng(11)).run(1500)
        q = a.copy(); q.calc = calc; relax_map(q)
        E = float(q.get_potential_energy()); fm = float(np.abs(q.get_forces()).max())
        keep = E < j["E_min"] - 0.01
        if keep:
            write(HERE / "out" / "xyz" / f"{key}_q.xyz", q)
        row = {"start": key, "bin": j["bin"], "E_min": j["E_min"], "E_q": E, "dE": E - j["E_min"], "fmax": fm, "kept": keep,
               "sec": round(time.time() - t0, 1)}
        with open(res, "a") as fh:
            fh.write(json.dumps(row) + "\n")
        print(key, j["bin"], "dE %+.3f" % row["dE"], "kept" if keep else "", row["sec"], "s", flush=True)
