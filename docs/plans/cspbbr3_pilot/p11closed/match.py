"""Which states of the closed network are already relaxed? Every relaxed structure of the old map (dots, step states,
unit intermediates, island states) -> lattice sites; closed? -> canonical Pb-set key (as paths.py). -> match.json"""
import json, glob, itertools, numpy as np, collections, os
from pathlib import Path
ROOT = Path("/Users/ivaninfante/Documents/University/escience/qd-workflows/.claude/worktrees/cspbbr3-pilot/docs/plans/cspbbr3_pilot")
HG = 5.94863082 / 2
E6 = [(2,0,0),(-2,0,0),(0,2,0),(0,-2,0),(0,0,2),(0,0,-2)]
OPS = [np.array([[s[i] if p[i] == j else 0 for j in range(3)] for i in range(3)]) for p in itertools.permutations(range(3)) for s in itertools.product((1,-1), repeat=3)]
def canon(S):
    A = np.array(sorted(S)); best = None
    for M in OPS:
        B = A @ M.T; B = B - B.min(0); B = B[np.lexsort(B.T[::-1])]; t = B.tobytes()
        if best is None or t < best: best = t
    return best
def rd(p):
    L = open(p).read().split("\n"); n = int(L[0]); sp = []; X = np.empty((n, 3))
    for i, l in enumerate(L[2:2 + n]):
        t = l.split(); sp.append("Br" if t[0] == "Cl" else t[0]); X[i] = t[1:4]
    return np.array(sp), X
net = json.load(open("net_600.json")); K = {s["key"]: s for s in net["states"]}
src = {"dot": (ROOT / "p4relax/xyz_in", ROOT / "p4relax/out/xyz"), "step": (ROOT / "p4relax_steps/xyz_in", ROOT / "p4relax_steps/out/xyz"),
       "unit": (ROOT / "p8units/xyz_in", ROOT / "p8units/out/xyz"),
       "island": (Path("/private/tmp/claude-501/s/678187491168/scratchpad/p10d/snel/xyz_in"), Path("/private/tmp/claude-501/s/678187491168/scratchpad/p10d/relx"))}
rows = []; cnt = collections.Counter()
for kind, (din, dout) in src.items():
    for f in sorted(din.glob("*.xyz")):
        sp, X = rd(f); ip = np.nonzero(sp == "Pb")[0]
        if not len(ip): continue
        G = (X - X[ip[0]]) / HG; Gi = np.rint(G).astype(int)
        if not np.allclose(G, Gi, atol=0.06): cnt[(kind, "off-lattice")] += 1; continue
        Pb = {tuple(g) for g, s in zip(Gi, sp) if s == "Pb"}; Br = {tuple(g) for g, s in zip(Gi, sp) if s == "Br"}
        need = {(p[0]+e[0]//2, p[1]+e[1]//2, p[2]+e[2]//2) for p in Pb for e in E6}
        closed = need <= Br and len(Br) == len(need)
        relaxed = (dout / f.name).exists()
        k = canon(Pb).hex() if closed and len(Pb) <= 900 else None
        hit = k in K if k else False
        cnt[(kind, "closed" if closed else "open", "in net" if hit else "-", "relaxed" if relaxed else "not relaxed")] += 1
        rows.append({"kind": kind, "id": f.stem, "m": len(Pb), "closed": bool(closed), "relaxed": relaxed, "net": K[k]["id"] if hit else None})
json.dump(rows, open("match.json", "w"))
for k, v in sorted(cnt.items()): print(k, v)
hit_ids = {r["net"] for r in rows if r["net"] is not None and r["relaxed"]}
S = net["states"]
for cap in (32, 200, 400, 900):
    sub = [s for s in S if s["m"] <= cap]; print(f"net states <= {cap} Pb: {len(sub)}, already relaxed {sum(s['id'] in hit_ids for s in sub)}")
