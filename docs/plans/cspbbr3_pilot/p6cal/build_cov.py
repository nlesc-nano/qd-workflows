"""Coverage series of the ligand shells on the calibration states (plan page 8a; Ivan 2026-12-09: Cs-DOPA only on
outer CsBr layers, TOPO on PbBr2-terminated surfaces, partial coverages).
  Cs-DOPA, on the CsBr-terminated states: sites = Br on one Pb (< 3.5 A) with >= 2 Cs in its own plane (outer CsBr
      layer), on the as-built structure ref/<key>.xyz. For n of the N sites the builder exchanges each marked Br for
      Et2PO2- (the Cs stays: CsBr -> CsX); the output is reordered to ref order (minus the exchanged Br) + ligands.
  TOPO, on the PbBr2-terminated states: the builder's full placement (work/<key>_topo.xyz, every open Pb it can fill,
      N ligands); n of them are kept.
n = 1, N/8, N/4, N/2, 3N/4, N (rounded, distinct); two arrangements for 1 < n < N: spread (greedy farthest point)
and clustered (the n sites nearest the first spread site). Flagged references that rearranged on single sites are
left out. python build_cov.py -> cov/*.xyz, cov.json (same fields as lig.json, plus n, N, arr)"""
import json
from pathlib import Path

import numpy as np
from ase import Atoms
from ase.io import read, write
from scipy.spatial import cKDTree

from build_lig import DOPA, builder, spread

HERE = Path(__file__).resolve().parent
SKIP = {"8b143c098c2ff57c", "5e6561e8f1e8622b", "0491bf8deac26407", "57a3aeab9a73fab9"}   # rearranging refs; m = 1


def levels(N):
    return sorted({max(1, int(round(f * N))) for f in (0, 1 / 8, 1 / 4, 1 / 2, 3 / 4, 1)})


def arrangements(P, n):
    order = spread(P, len(P))
    if n == 1 or n == len(P):
        return {"spread": order[:n]}
    d = np.linalg.norm(P - P[order[0]], axis=1)
    return {"spread": order[:n], "cluster": list(np.argsort(d)[:n])}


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


(HERE / "cov").mkdir(exist_ok=True)
C = json.load(open(HERE / "calset.json")); rows = []
for s in C:
    key = s["key"]
    if key in SKIP:
        continue
    term = "CsBr" if s["cs"] > s["pb"] else "PbBr2"
    a = read(HERE / "ref" / f"{key}.xyz"); el = np.array(a.get_chemical_symbols()); x = a.positions; Nref = len(a)
    if term == "CsBr":
        sites = csbr_layer_sites(el, x); N = len(sites)
        for n in levels(N):
            for arr, pick in arrangements(x[sites], n).items():
                mark = [sites[j] for j in pick]
                e2 = el.copy(); e2[mark] = "I"
                name = f"{key}_X{n}{arr[0]}"
                inp = HERE / "work" / f"{name}_in.xyz"; write(inp, Atoms(list(e2), positions=x))
                o = HERE / "work" / f"{name}.xyz"
                builder(DOPA.replace("target_count: 1", f"target_count: {n}"), inp, o)
                b = read(o); bs = np.array(b.get_chemical_symbols())
                core = np.flatnonzero(np.isin(bs, ["Cs", "Pb", "Br", "I"])); lig = np.flatnonzero(~np.isin(bs, ["Cs", "Pb", "Br", "I"]))
                t = cKDTree(b.positions[core]); dd, jj = t.query(x)
                kept = np.flatnonzero(dd < 1e-3)                    # ref atoms still present (unexchanged)
                gone = sorted(set(range(Nref)) - set(kept.tolist()))
                assert set(gone) <= set(mark), (name, gone)
                sym = ["Br" if bs[core][jj[i]] == "I" else el[i] for i in kept]
                c = Atoms(sym + list(bs[lig]), positions=np.vstack([x[kept], b.positions[lig]]))
                write(HERE / "cov" / f"{name}.xyz", c)
                rows.append({"name": name, "key": key, "kind": "DOPA", "n": len(gone), "n_target": n, "N": N, "arr": arr,
                             "sites": gone, "natoms": len(c), "core_idx": kept.tolist() + [-1] * len(lig)})
                print(name, "N", N, "target", n, "exchanged", len(gone), len(c), flush=True)
    else:
        b = read(HERE / "work" / f"{key}_topo.xyz"); meta = json.load(open(HERE / "work" / f"{key}_topo_metadata.json"))
        L = meta["ligands"]; N = len(L)
        if N == 0:
            continue
        H = x[[l["host_atom_indices_0based"][0] for l in L]]
        for n in levels(N):
            for arr, pick in arrangements(H, n).items():
                li = [i for j in pick for i in L[j]["atom_indices_0based"]]
                c = a + b[li]; name = f"{key}_L{n}{arr[0]}"
                write(HERE / "cov" / f"{name}.xyz", c)
                rows.append({"name": name, "key": key, "kind": "TOPO", "n": n, "n_target": n, "N": N, "arr": arr,
                             "sites": [L[j]["host_atom_indices_0based"][0] for j in pick], "natoms": len(c),
                             "core_idx": list(range(Nref)) + [-1] * len(li)})
                print(name, "N", N, "n", n, len(c), flush=True)
json.dump(rows, open(HERE / "cov.json", "w"))
print("DOPA", sum(r["kind"] == "DOPA" for r in rows), "TOPO", sum(r["kind"] == "TOPO" for r in rows),
      "atoms", sum(r["natoms"] for r in rows))
