"""Cs-DOPA exchange pilot: single-site exchange energies per builder role.
  de_i  = E(dot with Br_i -> Et2PO2-) - E(reference dot)                       (seed 0 both, rattle 0.05 A)
  noise = spread of the reference over rattle seeds 0-2
  e_X   = 1/2 [E(PbX2.nL) - E(PbBr2.nL)] for n = 0-2 (vacuum electronic energies, lowest structure of each)
  de_i - e_X is the swap energy against the free salts at equal L count; activities, F_vib and solvation are not in it.
Uses out/dots.jsonl, out/results.jsonl (free DOPA species) and ../m1/out/results.jsonl (PbBr2.nL).
python analyse.py -> analysis.json, printed table"""
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
prep = json.load(open(HERE / "prep.json"))
dots = [json.loads(l) for l in open(HERE / "out/dots.jsonl")]
E = {(d["name"], d["seed"]): d for d in dots}
free = {}
for f in (HERE / "out/results.jsonl", HERE.parent / "m1/out/results.jsonl"):
    for l in open(f):
        r = json.loads(l); free[r["species"]] = r["E"]
eX = {}
for n, (a, b) in enumerate((("PbX2", "PbBr2"), ("PbX2_L1", "PbBr2_L1"), ("PbX2_L2", "PbBr2_L2"))):
    if a in free and b in free:
        eX[n] = 0.5 * (free[a] - free[b])
print("e_X = 1/2[E(PbX2.nL) - E(PbBr2.nL)] (eV):", {n: round(v, 3) for n, v in eX.items()})
if "CsX" in free:
    print("free CsX", round(free["CsX"], 3), " Cs2X2 dimerisation per CsX",
          round(0.5 * free.get("Cs2X2", np.nan) - free["CsX"], 3))

out, by_role = [], defaultdict(list)
for r in prep:
    k = r["key"]
    refs = [E[(k, s)]["E"] for s in (0, 1, 2) if (k, s) in E]
    if not refs:
        continue
    ref0 = E[(k, 0)]["E"] if (k, 0) in E else min(refs)
    noise = float(np.ptp(refs)) if len(refs) > 1 else np.nan
    term = "CsBr" if r["Cs"] > r["Pb"] else "PbBr2"
    print(f"\n{k} Cs{r['Cs']}Pb{r['Pb']}Br{r['Br']} ({term}-terminated) reference spread over seeds {noise:.3f} eV")
    for g in r["groups"]:
        de = [E[(f"{k}_b{i}", 0)]["E"] - ref0 for i in g["reps"] if (f"{k}_b{i}", 0) in E]
        if not de:
            continue
        role = f"{g['role']} {g['facets']} PbCN{g['pb_cn']}"
        by_role[(term, g["role"], g["facets"])] += de
        print(f"  {role:38s} n_sites {g['n_sites']:3d}  de {np.round(de, 3).tolist()}")
        out.append({"key": k, "term": term, "role": g["role"], "facets": g["facets"], "pb_cn": g["pb_cn"],
                    "n_sites": g["n_sites"], "de": de, "ref_spread": noise})
print("\nper (termination, role, facets): mean, SD, n")
for key, v in sorted(by_role.items()):
    print(f"  {' '.join(key):40s} {np.mean(v):9.3f} {np.std(v):7.3f} {len(v):3d}")
json.dump({"e_X": eX, "rows": out, "free": free}, open(HERE / "analysis.json", "w"), indent=1)
