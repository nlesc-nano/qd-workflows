"""Coverage series fit (laptop): per state, dE(n) = E(n ligands) - E(ref) - n e_free, e_free = E(Et3PO) for TOPO and
E(CsX) - E(CsBr) for Cs-DOPA (gas monomers; vibrational and solvation terms added per ligand later), fitted as
dE(n) = n g + w n^2 / (2N). States whose core moved more than RMS_MAX from the reference (Kabsch, by core_idx) or whose
ligands broke are left out. python fit_cov.py -> cov_fit.json"""
import glob, json
from collections import defaultdict
from pathlib import Path

import numpy as np
from ase.io import read
from ase.neighborlist import NeighborList, natural_cutoffs
from scipy.sparse.csgraph import connected_components

HERE = Path(__file__).resolve().parent
RMS_MAX = 0.5
R = json.load(open(HERE / "cal_results.json")); F = R["free"]
meta = {r["name"]: r for r in json.load(open(HERE / "cov.json"))}
rows = [json.loads(l) for f in sorted(glob.glob(str(HERE / "out" / "cov_[0-9].jsonl"))) for l in open(f)]
Emap = {}
for f in ("p4relax/out/rows_*.jsonl", "p4relax_steps/out/rows_*.jsonl"):
    for p in sorted(glob.glob(str(HERE.parent / f))):
        for l in open(p):
            q = json.loads(l)
            if "E" in q and q.get("status", "ok") == "ok":
                Emap[q["key"]] = q["E"]
efree = {"TOPO": F["Et3PO"]["E"], "DOPA": F["CsX"]["E"] - F["CsBr"]["E"]}
want = {"DOPA": "C4H10O2P", "TOPO": "C6H15OP"}


def kabsch_rms(P, Q):
    pc, qc = P.mean(0), Q.mean(0); u, s, vt = np.linalg.svd((P - pc).T @ (Q - qc)); d = np.sign(np.linalg.det(u @ vt))
    return float(np.sqrt((((P - pc) @ (u @ np.diag([1, 1, d]) @ vt) + qc - Q) ** 2).sum(1).mean()))


def intact(a, kind):
    s = np.array(a.get_chemical_symbols()); org = np.flatnonzero(np.isin(s, ["C", "H", "O", "P"])); b = a[org]
    nl = NeighborList(natural_cutoffs(b, mult=1.15), self_interaction=False, bothways=True); nl.update(b)
    n, lab = connected_components(nl.get_connectivity_matrix(sparse=True))
    return all(b[lab == k].get_chemical_formula() == want[kind] for k in range(n))


refs = {}; pts = defaultdict(list); out = []
for r in rows:
    m = meta[r["name"]]; key = m["key"]
    rec = {"name": r["name"], "key": key, "kind": m["kind"], "n": m["n"], "N": m["N"], "arr": m["arr"], "status": r["status"]}
    if r["status"] == "ok":
        a = read(HERE / "out" / "cov" / f"{r['name']}.xyz")
        if key not in refs:
            refs[key] = read(HERE / "xyz" / f"{key}.xyz").positions
        ci = np.array(m["core_idx"]); core = ci >= 0
        rec.update(dE=r["E"] - Emap[key] - m["n"] * efree[m["kind"]], rms=kabsch_rms(a.positions[core], refs[key][ci[core]]),
                   intact=intact(a, m["kind"]))
        if rec["intact"] and rec["rms"] <= RMS_MAX:
            pts[(m["kind"], key, m["N"])].append(rec)
    out.append(rec)
fits = []
for (kind, key, N), L in sorted(pts.items()):
    n = np.array([p["n"] for p in L], float); y = np.array([p["dE"] for p in L])
    A = np.c_[n, n * n / (2 * N)]
    if len(L) >= 3:
        (g, w), res, *_ = np.linalg.lstsq(A, y, rcond=None)
        sd = float(np.sqrt(np.mean((A @ [g, w] - y) ** 2)))
    else:
        g, w, sd = float(np.mean(y / n)), float("nan"), float("nan")
    fits.append({"kind": kind, "key": key, "N": N, "points": len(L), "n_max": int(n.max()), "g": float(g), "w": float(w), "rmse": sd,
                 "dE_per_lig": {f"{int(p['n'])}{p['arr'][0]}": round(p["dE"] / p["n"], 3) for p in sorted(L, key=lambda p: p["n"])}})
json.dump({"states": out, "fits": fits}, open(HERE / "cov_fit.json", "w"), indent=1)
kept = sum(len(v) for v in pts.values())
print(f"relaxed {sum(r['status']=='ok' for r in out)} of {len(out)}; intact {sum(r.get('intact', False) for r in out)};"
      f" kept (core rms <= {RMS_MAX} A) {kept}")
for f in fits:
    print(f"{f['kind']} {f['key']} N {f['N']:3d} pts {f['points']:2d} n_max {f['n_max']:3d}  g {f['g']:6.3f}  w {f['w']:6.3f}  rmse {f['rmse']:.3f}  per ligand", f["dE_per_lig"])
