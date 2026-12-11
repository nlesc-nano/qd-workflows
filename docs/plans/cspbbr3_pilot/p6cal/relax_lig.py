"""Ligand states of the calibration set (lig.json): one relaxation each with the map protocol, the core atoms rattled
exactly as in the reference's map relaxation (seed 0, 0.05 A, by core_idx) and the ligand atoms with seed 1; then a
tight relaxation (1e-3 eV/A) and a PHVA Hessian of the ligand plus every core atom within R_PHVA of it.
python relax_lig.py MODEL tasks.txt TAG [SET] -> out/SET/<name>.xyz (map), out/SET_tight/<name>.xyz, out/SET_<TAG>.jsonl
SET defaults to lig (lig.json, lig/); for SET = cov (coverage series) only the map relaxation runs (no tight, no PHVA)."""
import glob, json, sys, time
from pathlib import Path

import numpy as np
import torch
from ase.io import read, write
from scipy.spatial import cKDTree

from hess import calculator, frequencies, partial_hessian, relax_map, tighten

R_PHVA, RATTLE = 6.0, 0.05
HERE = Path(__file__).resolve().parent
calc = calculator(sys.argv[1])
SET = sys.argv[4] if len(sys.argv) > 4 else "lig"
FULL = SET == "lig"
meta = {r["name"]: r for r in json.load(open(HERE / f"{SET}.json"))}
names = Path(sys.argv[2]).read_text().split()
for d in (SET, f"{SET}_tight"):
    (HERE / "out" / d).mkdir(parents=True, exist_ok=True)
res = HERE / "out" / f"{SET}_{sys.argv[3]}.jsonl"
done = {json.loads(l)["name"] for f in glob.glob(str(HERE / "out" / f"{SET}_*.jsonl")) for l in open(f)
        if json.loads(l).get("status") == "ok"}
for name in names:
    if name in done:
        continue
    m = meta[name]; t0 = time.time(); row = {"name": name, "key": m["key"], "kind": m["kind"]}
    try:
        a = read(HERE / SET / f"{name}.xyz")
        ci = np.array(m["core_idx"]); nref = len(read(HERE / "ref" / f"{m['key']}.xyz"))
        r0 = np.random.default_rng(0).normal(scale=RATTLE, size=(nref, 3))
        rl = np.random.default_rng(1).normal(scale=RATTLE, size=(len(a), 3))
        a.positions += np.where((ci >= 0)[:, None], r0[np.maximum(ci, 0)], rl)
        a.calc = calc
        row["E_start"] = float(a.get_potential_energy())
        row["relax"] = relax_map(a)
        row["E"] = float(a.get_potential_energy())
        write(HERE / "out" / SET / f"{name}.xyz", a)
        if not FULL:
            raise StopIteration
        n, fm = tighten(a, fmax=1e-3, steps=6000)
        row.update(E_tight=float(a.get_potential_energy()), tight_steps=n, tight_fmax=fm)
        lig = np.flatnonzero(ci < 0)
        near = cKDTree(a.positions[ci >= 0]).query_ball_point(a.positions[lig], R_PHVA)
        core_near = sorted({int(np.flatnonzero(ci >= 0)[j]) for l in near for j in l})
        idx = np.array(core_near + lig.tolist())
        nu = frequencies(a, partial_hessian(a, idx), idx)
        write(HERE / "out" / f"{SET}_tight" / f"{name}.xyz", a)
        row.update(status="ok", phva_core_ref=[int(ci[i]) for i in core_near], n_phva=len(idx), nu_cm=nu,
                   n_imag=sum(1 for v in nu if v < -20))
    except StopIteration:
        row["status"] = "ok"
    except Exception as exc:
        row["status"] = f"{type(exc).__name__}: {exc}"[:300]
        torch.cuda.empty_cache()
    row["sec"] = round(time.time() - t0, 1)
    with open(res, "a") as fh:
        fh.write(json.dumps(row) + "\n")
    print(name, row.get("relax", {}).get("steps"), row["status"][:50], "E %.4f" % row.get("E", float("nan")), row.get("relax"), "phva", row.get("n_phva"),
          "imag", row.get("n_imag"), row["sec"], "s", flush=True)
