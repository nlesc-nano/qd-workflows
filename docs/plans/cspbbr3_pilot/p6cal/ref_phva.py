"""Reference side of the ligand PHVA: for each relaxed ligand state (out/lig_*.jsonl), the same core atoms in the
tightly relaxed reference (out/tight/<key>.xyz from cal.py), plus for a Cs-DOPA exchange the Br it replaced.
python ref_phva.py MODEL -> out/ref_phva.jsonl"""
import glob, json, sys, time
from pathlib import Path

import numpy as np
from ase.io import read

from hess import calculator, frequencies, partial_hessian

HERE = Path(__file__).resolve().parent
calc = calculator(sys.argv[1])
meta = {r["name"]: r for r in json.load(open(HERE / "lig.json"))}
rows = [json.loads(l) for f in sorted(glob.glob(str(HERE / "out" / "lig_[0-9].jsonl"))) for l in open(f)]
out = HERE / "out" / "ref_phva.jsonl"
done = {json.loads(l)["name"] for l in open(out)} if out.exists() else set()
refs = {}
for r in rows:
    if r.get("status") != "ok" or r["name"] in done:
        continue
    t = time.time(); key = r["key"]
    if key not in refs:
        refs[key] = read(HERE / "out" / "tight" / f"{key}.xyz"); refs[key].calc = calc
    a = refs[key]
    idx = list(r["phva_core_ref"]) + ([meta[r["name"]]["site"]] if r["kind"] == "DOPA" else [])
    idx = np.array(sorted(set(idx)))
    nu = frequencies(a, partial_hessian(a, idx), idx)
    with open(out, "a") as fh:
        fh.write(json.dumps({"name": r["name"], "key": key, "n_phva": len(idx), "nu_cm": nu,
                             "n_imag": sum(1 for v in nu if v < -20), "sec": round(time.time() - t, 1)}) + "\n")
    print(r["name"], len(idx), round(time.time() - t, 1), "s", flush=True)
