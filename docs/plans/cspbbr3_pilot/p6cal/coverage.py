"""Equilibrium shell coverages from the calibration (Langmuir, w = 0 as measured), T = 298.15 K, hexane (ALPB).
Per ligand, relative to free monomers at 1 mol/L:
  dg = e_state + f_vib + w_solv
    e_state: MACE energy per ligand of each state's coverage series (median over intact states with n >= 4;
             cov_fit.json; Cs-DOPA: CsBr -> CsX on CsBr layers; TOPO: on open Pb of PbBr2-terminated states)
    f_vib:   single-site PHVA + free-species translation/rotation/vibration (median, cal_results.json)
    w_solv:  ALPB change per ligand on the dot (slope of the xtb coverage series) + the free species' ALPB terms
and the pool (pool.py, ALPB) gives the exchange potentials against the same 1 M references:
  Cs-DOPA: d_mu = (mu_CsX - mu_CsBr) - (G_CsX - G_CsBr);    TOPO: d_mu = mu_L - G_L
  theta = 1 / (1 + exp((dg - d_mu) / kT))
python coverage.py -> coverage.json and a table over Cs-DOPA, PbBr2 and TOPO concentrations"""
import glob, json
from collections import defaultdict
from pathlib import Path

import numpy as np

from pool import KT, load, solve

HERE = Path(__file__).resolve().parent
R = json.load(open(HERE / "cal_results.json")); F = R["free"]
W = json.load(open(HERE / "W_ALPB.json"))
mv = {x["name"]: x for x in json.load(open("/private/tmp/claude-501/s/708939187131/scratchpad/moves.json"))}

# f_vib per ligand (single sites whose core stayed put)
fvib = {k: float(np.median([r["dG"] - r["dE"] for r in R["lig"] if r["kind"] == k and "dG" in r
                            and mv.get(r["name"], {}).get("rms", 9) < 0.5])) for k in ("DOPA", "TOPO")}

# solvation per ligand on the dot (xtb ALPB coverage series), plus the free species
pts = defaultdict(list)
for f in glob.glob(str(HERE / "out" / "xtb_cov" / "res" / "*.json")):
    if "first_try" in f:
        continue
    d = json.load(open(f)); name = Path(f).stem
    rec = [r for r in d["records"] if r["model"].startswith("GFN2-ALPB") and r.get("converged") and r.get("Gsolv_eV") is not None]
    if not rec:
        continue
    n = int(name.split("_")[1][1:].rstrip("sc"))
    pts["DOPA" if "_X" in name else "TOPO"].append((n, rec[0]["Gsolv_eV"]))
wdot = {k: float(np.polyfit(*np.array(v).T, 1)[0]) for k, v in pts.items()}
wfree = {"DOPA": W["CsBr"] - W["CsX"], "TOPO": -W["Et3PO"]}
wsolv = {k: wdot[k] + wfree[k] for k in wdot}

# energy per ligand per state (coverage series, intact, n >= 4)
st = json.load(open(HERE / "cov_fit.json"))["states"]
estate = defaultdict(list)
for r in st:
    if r.get("intact") and r["n"] >= 4:
        estate[(r["kind"], r["key"])].append(r["dE"] / r["n"])
estate = {k: float(np.median(v)) for k, v in estate.items()}

sp, mu0 = load(str(HERE / "W_ALPB.json"))
G = lambda k: F[k]["G"] + W.get(k, 0.0)
conds = [(cs, pb, L) for cs in (0.001, 0.0025, 0.005, 0.01) for pb in (0.01,) for L in (0.02, 0.1, 0.5)]
res = {"f_vib": fvib, "w_dot": wdot, "w_free": wfree, "w_solv": wsolv, "points": {k: len(v) for k, v in pts.items()},
       "states": {}, "conditions": []}
for (kind, key), e in sorted(estate.items()):
    res["states"][f"{kind}:{key}"] = {"e_state": e, "dg": e + fvib[kind] + wsolv[kind]}
print(f"f_vib per ligand: DOPA {fvib['DOPA']:+.3f}, TOPO {fvib['TOPO']:+.3f} eV")
print(f"ALPB per ligand: on dot DOPA {wdot['DOPA']:+.3f} (points {len(pts['DOPA'])}), TOPO {wdot['TOPO']:+.3f} (points {len(pts['TOPO'])});"
      f" free DOPA {wfree['DOPA']:+.3f}, TOPO {wfree['TOPO']:+.3f}; net DOPA {wsolv['DOPA']:+.3f}, TOPO {wsolv['TOPO']:+.3f}")
for kind in ("DOPA", "TOPO"):
    dg = [v["dg"] for k, v in res["states"].items() if k.startswith(kind)]
    print(f"{kind}: dg per ligand (1 M ref) by state: median {np.median(dg):+.3f}, range [{min(dg):+.3f}, {max(dg):+.3f}], n {len(dg)}")
print("\n c(Cs-DOPA)  c(PbBr2)  c(TOPO) | d_mu_X   theta_DOPA median [range] | d_mu_L   theta_TOPO median [range]")
for cs, pb, L in conds:
    lam, c, err = solve(sp, [cs, pb, cs, L])
    dmx = (lam[3] - lam[2]) - (G("CsX") - G("CsBr")); dml = lam[4] - G("Et3PO")
    th = {}
    for kind, dm in (("DOPA", dmx), ("TOPO", dml)):
        th[kind] = [1 / (1 + np.exp((v["dg"] - dm) / KT)) for k, v in res["states"].items() if k.startswith(kind)]
    res["conditions"].append({"cs": cs, "pb": pb, "L": L, "d_mu_X": dmx, "d_mu_L": dml, "theta": th})
    print(f" {cs*1e3:6.1f} mM  {pb*1e3:5.1f} mM  {L:5.2f} M | {dmx:+.3f}   {np.median(th['DOPA']):.2f} [{min(th['DOPA']):.2f}, {max(th['DOPA']):.2f}]"
          f"      | {dml:+.3f}   {np.median(th['TOPO']):.2f} [{min(th['TOPO']):.2f}, {max(th['TOPO']):.2f}]")
json.dump(res, open(HERE / "coverage.json", "w"), indent=1)
