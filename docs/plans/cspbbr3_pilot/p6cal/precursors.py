"""Free precursors of the CsPbBr3 map: tight relaxation (BFGS to 1e-4 eV/A) from the MACE minimum found earlier
(m1/out, p3x/out; Et3PO from the TOPO template) and harmonic frequencies from a 0.01 A central-difference Hessian.
python precursors.py MODEL prec/*.xyz -> out/prec.jsonl, out/prec/<species>.xyz"""
import json, sys, time
from pathlib import Path

from ase.io import read, write

from hess import calculator, frequencies, hessian, tighten

HERE = Path(__file__).resolve().parent
calc = calculator(sys.argv[1])
(HERE / "out" / "prec").mkdir(parents=True, exist_ok=True)
done = set()
if (HERE / "out" / "prec.jsonl").exists():
    done = {json.loads(l)["species"] for l in open(HERE / "out" / "prec.jsonl")}
for f in sys.argv[2:]:
    name = Path(f).stem.replace("_best", "")
    if name in done:
        continue
    t = time.time()
    a = read(f); a.calc = calc
    E0 = float(a.get_potential_energy())
    n, fmax = tighten(a, fmax=1e-4, steps=5000, small=True)
    H = hessian(a)
    nu = frequencies(a, H)
    write(HERE / "out" / "prec" / f"{name}.xyz", a)
    row = {"species": name, "natoms": len(a), "formula": a.get_chemical_formula(), "E_start": E0,
           "E": float(a.get_potential_energy()), "steps": n, "fmax": fmax, "nu_cm": nu,
           "n_imag": sum(1 for v in nu[6:] if v < 0), "sec": round(time.time() - t, 1)}
    with open(HERE / "out" / "prec.jsonl", "a") as fh:
        fh.write(json.dumps(row) + "\n")
    print(name, len(a), round(row["E"], 5), "dE", round(row["E"] - E0, 4), "steps", n, "fmax", f"{fmax:.1e}",
          "low", [round(v, 1) for v in nu[6:12]], f"{row['sec']} s", flush=True)
