"""Closed CsPbBr3 map, step 1: Wulff frameworks of the Pb sublattice.
Doubled lattice units (1 = a/2): Pb-centred cuts have Pb on even sites, Cs-centred on odd sites.
Cut: |g_i| <= H1, |g_i|+|g_j| <= H2, |g_x|+|g_y|+|g_z| <= H3; corner rule (each Pb shares >= 3 corners, iterated,
skipped if it would remove every Pb). Closed dressing: Br = all octahedron sites, Cs = Br - 2 Pb.
Unique by Pb set up to Oh and translation. -> fw.json"""
import itertools, json, numpy as np
MMAX = 2000
E6 = np.array([(2,0,0),(-2,0,0),(0,2,0),(0,-2,0),(0,0,2),(0,0,-2)])
OPS = [np.array([[s[i] if p[i] == j else 0 for j in range(3)] for i in range(3)]) for p in itertools.permutations(range(3)) for s in itertools.product((1,-1), repeat=3)]
def corner_rule(S):
    S = set(S)
    while True:
        bad = {p for p in S if sum((p[0]+e[0], p[1]+e[1], p[2]+e[2]) in S for e in E6) < 3}
        if not bad or bad == S: return S
        S -= bad
def canon(S):
    A = np.array(sorted(S)); best = None
    for M in OPS:
        B = A @ M.T; B = B - B.min(0); t = tuple(sorted(map(tuple, B)))
        if best is None or t < best: best = t
    return best
def nbr(S):  # Br sites (Pb + e/2 in doubled units = +-1)
    return {(p[0]+e[0]//2, p[1]+e[1]//2, p[2]+e[2]//2) for p in S for e in E6}
out = {}
for cen, off in (("Pb", 0), ("Cs", 1)):
    R = 24
    g = np.array([v for v in itertools.product(range(-R - off, R + 1 + off), repeat=3) if all((x - off) % 2 == 0 for x in v)])
    a = np.abs(g); s1 = a.max(1); s2 = np.max([a[:,0]+a[:,1], a[:,1]+a[:,2], a[:,0]+a[:,2]], axis=0); s3 = a.sum(1)
    for H1 in range(off, R + 1, 2):
        for H2 in range(0, 2 * H1 + 1):
            for H3 in range(0, 3 * H1 + 1):
                m = (s1 <= H1) & (s2 <= H2) & (s3 <= H3)
                n = int(m.sum())
                if n == 0 or n > MMAX: continue
                S = corner_rule(map(tuple, g[m]))
                if len(S) > MMAX or not S: continue
                key = canon(S) if len(S) <= 400 else (cen, len(S), H1, H2, H3)
                if key in out: continue
                out[key] = dict(cen=cen, H=[int(H1), int(H2), int(H3)], m=len(S), P=sorted(tuple(int(x) for x in p) for p in S))
# exact dedup for large sets by sorted Pb set in a canonical orientation (centred cuts are Oh-symmetric: compare sets directly)
seen = {}; fw = []
for k, v in out.items():
    sk = (v["cen"], tuple(map(tuple, v["P"])))
    if sk in seen: continue
    seen[sk] = 1; fw.append(v)
for v in fw:
    S = set(map(tuple, v["P"])); Br = nbr(S); v["Br"] = len(Br); v["Cs"] = len(Br) - 2 * len(S)
fw.sort(key=lambda v: (v["m"], v["cen"]))
json.dump(fw, open("fw.json", "w"))
import collections
print("frameworks", len(fw), "by centre", collections.Counter(v["cen"] for v in fw))
for lim in (32, 200, 600, 2000): print(f"  m <= {lim}: {sum(v['m'] <= lim for v in fw)}")
print("smallest:", [(v["cen"], v["m"], v["Cs"]) for v in fw[:12]])
