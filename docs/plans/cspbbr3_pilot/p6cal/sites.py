"""Ligand sites of every map state, on its as-built structure (../p4relax*/xyz_in, added Br marked Cl -> Br):
  N_X: Cs-DOPA sites = Br on one Pb (< 3.5 A) with >= 2 Cs in its own plane (outer CsBr layer), as in build_cov.py;
  N_L: TOPO sites = open Pb, i.e. Pb with fewer than 6 Br within 3.5 A (checked against the builder's TOPO placement
       on the calibration states, cov.json N).
python sites.py -> sites.json {key: [N_X, N_L]}"""
import json
from pathlib import Path

import numpy as np
from ase.io import read
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent; ROOT = HERE.parent


def csbr_layer_sites(el, x):
    tpb = cKDTree(x[el == "Pb"]); pb = x[el == "Pb"]; cs = x[el == "Cs"]; out = []
    for i in np.flatnonzero(el == "Br"):
        nb = tpb.query_ball_point(x[i], 3.5)
        if len(nb) != 1:
            continue
        u = x[i] - pb[nb[0]]; u /= np.linalg.norm(u)
        v = cs - x[i]; d = np.linalg.norm(v, axis=1); near = d < 4.7
        if (np.abs((v[near] @ u) / d[near]) < 0.45).sum() >= 2:
            out.append(int(i))
    return out


def open_pb(el, x):
    if not (el == "Pb").any():
        return 0
    cn = cKDTree(x[el == "Br"]).query_ball_point(x[el == "Pb"], 3.5, return_length=True)
    return int((cn < 6).sum())


if __name__ == "__main__":
    S = json.load(open(ROOT / "p5map" / "page" / "data" / "states.json")); out = {}
    for r in S:
        d = ROOT / ("p4relax" if r["kind"] == "dot" else "p4relax_steps") / "xyz_in" / f"{r['key']}.xyz"
        a = read(d); el = np.array(["Br" if s == "Cl" else s for s in a.get_chemical_symbols()]); x = a.positions
        out[r["key"]] = [len(csbr_layer_sites(el, x)), open_pb(el, x)]
    json.dump(out, open(HERE / "sites.json", "w"))
    cov = json.load(open(HERE / "cov.json")); seen = set()
    for c in cov:
        if (c["kind"], c["key"]) in seen:
            continue
        seen.add((c["kind"], c["key"]))
        print(c["kind"], c["key"], "builder N", c["N"], "counted", out[c["key"]][0 if c["kind"] == "DOPA" else 1])
