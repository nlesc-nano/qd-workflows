"""Sub-unit test, prep: walk the links Pb1 -> Cs8 and Pb27 -> Cs64 unit by unit (same order as paths.py); for each unit
build the closed parent (QD_builder closed mode, explicit Pb set) and put it on the link's lattice frame (doubled units).
-> units.json: per unit link, j, c (shared corners), q (new Pb), atoms of the closed parent and of the closed child."""
import json, tempfile, numpy as np
from pathlib import Path
import builder.scripts.generate_library as GL
import scan_pvk as SP
HG = 5.94863082 / 2
E6 = [(2,0,0),(-2,0,0),(0,2,0),(0,-2,0),(0,0,2),(0,0,-2)]
P11 = Path("/private/tmp/claude-501/s/678187491168/scratchpad/p11")
fw = json.load(open(P11 / "fw.json")); lin = json.load(open(P11 / "lin.json"))["links"]
main = GL.builder_main; R = {}
GL.builder_main = lambda argv: main(list(argv) + ["-r", f"{R['r']:.6f}"])
tmp = Path(tempfile.mkdtemp(prefix="sub_"))
corners = lambda q, S: sum((q[0]+e[0], q[1]+e[1], q[2]+e[2]) in S for e in E6)  # noqa: E731
def lexmin(A): A = np.asarray(A); return A[np.lexsort(A.T[::-1])[0]]
def closed(S, tag):
    P = np.array(sorted(S), float) * HG; R["r"] = float(np.linalg.norm(P - P.mean(0), axis=1).max() + 2 * HG)
    pas = dict(SP.PRESET.get("passivation", {})); pas["closed_octahedra"] = {"b_sites": P.round(6).tolist()}
    rec = dict(SP.PRESET, passivation=pas, facets=[{"hkl": "100", "gamma": 1.0, "scope": "family"}], construction_origin={"center_on_species": "Pb"})
    res = GL._build(SP.CIF, rec, "remove", tmp / tag)
    sym, X = list(res["symbols"]), np.asarray(res["pts"], float)
    g = X / HG; G = np.rint(g - (g - np.rint(g)).mean(0)).astype(int)   # on the a/2 grid
    pb = G[np.array(sym) == "Pb"]; G = G + (lexmin(sorted(S)) - lexmin(pb))
    assert {tuple(p) for p in G[np.array(sym) == "Pb"]} == set(S), tag
    return {"sym": sym, "G": G.tolist()}
units = []
for name, (i, j) in (("A", (0, 1)), ("B", (2, 5))):
    t = next(l[2] for l in lin if l[0] == i and l[1] == j)
    Pi = {(p[0]+t[0], p[1]+t[1], p[2]+t[2]) for p in map(tuple, fw[i]["P"])}; Pj = set(map(tuple, fw[j]["P"]))
    cur = set(Pi); todo = Pj - Pi; last = np.mean(list(Pi), axis=0); k = 0
    parent = closed(cur, f"{name}0")
    while todo:
        q = max(todo, key=lambda q: (corners(q, cur), -np.linalg.norm(np.array(q) - last), q))
        c = corners(q, cur); cur.add(q); todo.discard(q); last = np.array(q); k += 1
        child = closed(cur, f"{name}{k}")
        units.append({"link": name, "j": k, "c": c, "q": list(map(int, q)), "parent": parent, "child": child})
        parent = child
json.dump(units, open("units.json", "w"))
import collections
for name in "AB":
    U = [u for u in units if u["link"] == name]
    print(name, len(U), "units; c:", dict(collections.Counter(u["c"] for u in U)), "; parent atoms", len(U[0]["parent"]["sym"]), "->", len(U[-1]["child"]["sym"]))
