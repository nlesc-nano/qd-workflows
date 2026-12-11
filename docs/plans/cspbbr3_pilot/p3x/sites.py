"""Cs-DOPA exchange pilot: exchange sites of a reference dot (as built, X = Br).
Site = terminal halide, bound to exactly one Pb (Pb-X < 3.5 A); the builder's Cl placeholders count as Br.
Sites are grouped into orbits of the dot's own symmetry (the Oh operations about the Pb centroid that map every
atom, Cs included, onto an atom of the same element). One representative per orbit is exchanged.
python sites.py ref_built/*.xyz -> sites.json"""
import itertools, json, sys
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree


def read_xyz(f):
    L = Path(f).read_text().splitlines(); n = int(L[0])
    el = np.array([l.split()[0] for l in L[2:2 + n]])
    x = np.array([[float(v) for v in l.split()[1:4]] for l in L[2:2 + n]])
    return el, x


def oh_ops():
    for perm in itertools.permutations(range(3)):
        for s in itertools.product((1, -1), repeat=3):
            M = np.zeros((3, 3))
            for i, p in enumerate(perm):
                M[i, p] = s[i]
            yield M


def analyse(f):
    el, x = read_xyz(f)
    el = np.where(el == "Cl", "Br", el)
    c = x[el == "Pb"].mean(0)
    r = x - c
    ops = []
    for M in oh_ops():
        y = r @ M.T
        ok = True
        for e in ("Cs", "Pb", "Br"):
            t = cKDTree(r[el == e])
            d, _ = t.query(y[el == e])
            if d.max() > 0.05:
                ok = False; break
        if ok:
            ops.append(M)
    ix = np.where(el == "Br")[0]
    pb = cKDTree(x[el == "Pb"])
    npb = np.array([len(pb.query_ball_point(x[i], 3.5)) for i in ix])
    cs = cKDTree(x[el == "Cs"]) if (el == "Cs").any() else None
    ncs = np.array([len(cs.query_ball_point(x[i], 4.6)) if cs is not None else 0 for i in ix])
    term = ix[npb == 1]
    tree = cKDTree(r)
    parent = {i: i for i in term}

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]; i = parent[i]
        return i
    for M in ops:
        _, j = tree.query(r[term] @ M.T)
        for a, b in zip(term, j):
            if b in parent:
                parent[find(a)] = find(b)
    orbits = {}
    for i in term:
        orbits.setdefault(find(i), []).append(int(i))
    sites = []
    for rep, mem in sorted(orbits.items(), key=lambda kv: -len(kv[1])):
        i = min(mem)
        sites.append({"site": i, "mult": len(mem), "d_centre": round(float(np.linalg.norm(r[i])), 2),
                      "n_Cs": int(ncs[list(ix).index(i)])})
    return {"file": Path(f).stem, "n_atoms": len(el), "Cs": int((el == "Cs").sum()), "Pb": int((el == "Pb").sum()),
            "Br": int((el == "Br").sum()), "n_ops": len(ops), "Br_by_nPb": {int(k): int((npb == k).sum()) for k in set(npb)},
            "n_terminal": int(len(term)), "orbits": sites}


res = [analyse(f) for f in sys.argv[1:]]
for d in res:
    print(d["file"], "Cs%dPb%dBr%d" % (d["Cs"], d["Pb"], d["Br"]), "ops", d["n_ops"], "Br by nPb", d["Br_by_nPb"],
          "terminal", d["n_terminal"], "orbits", len(d["orbits"]), [o["mult"] for o in d["orbits"]])
json.dump(res, open(Path(__file__).parent / "sites.json", "w"), indent=1)
