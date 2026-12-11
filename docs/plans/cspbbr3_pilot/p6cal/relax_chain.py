"""Real-chain Cs-DOPA (chain.json): free conformers relaxed with the map protocol and then tightened to 1e-3 eV/A
(as the free species); bound states relaxed with the map protocol, the core rattled exactly as the reference's map
relaxation (seed 0, 0.05 A, by core_idx), the ligand with seed 1 (as relax_lig.py).
python relax_chain.py MODEL -> out/chain/<name>.xyz, out/chain.jsonl"""
import json, sys, time
from pathlib import Path

import numpy as np
from ase.io import read, write

from hess import calculator, relax_map, tighten

HERE = Path(__file__).resolve().parent
calc = calculator(sys.argv[1]); RATTLE = 0.05
(HERE / "out" / "chain").mkdir(parents=True, exist_ok=True)
for m in json.load(open(HERE / "chain.json")):
    t0 = time.time(); row = {"name": m["name"], "kind": m["kind"]}
    try:
        a = read(HERE / "chain" / f"{m['name']}.xyz")
        if m["kind"] == "bound":
            ci = np.array(m["core_idx"]); nref = len(read(HERE / "ref" / f"{m['key']}.xyz"))
            r0 = np.random.default_rng(0).normal(scale=RATTLE, size=(nref, 3))
            rl = np.random.default_rng(1).normal(scale=RATTLE, size=(len(a), 3))
            a.positions += np.where((ci >= 0)[:, None], r0[np.maximum(ci, 0)], rl)
        a.calc = calc
        row["relax"] = relax_map(a); row["E"] = float(a.get_potential_energy())
        if m["kind"] == "free":
            n, fm = tighten(a, fmax=1e-3, steps=6000)
            row.update(E_tight=float(a.get_potential_energy()), tight_steps=n, tight_fmax=fm)
        write(HERE / "out" / "chain" / f"{m['name']}.xyz", a); row["status"] = "ok"
    except Exception as exc:
        row["status"] = f"{type(exc).__name__}: {exc}"[:300]
    row["sec"] = round(time.time() - t0, 1)
    with open(HERE / "out" / "chain.jsonl", "a") as fh:
        fh.write(json.dumps(row) + "\n")
    print(row, flush=True)
