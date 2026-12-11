"""Every Oh-symmetric convex cut of cubic CsPbBr3 (Pm-3m, the builder library CIF: Cs at 0, Pb at 1/2 1/2 1/2,
Br at 1/2 1/2 0) with {100}, {110} and {111} planes, one distance per family, around the two Oh centres (Pb, Cs).
A cut is fixed by the largest projection of its atoms on each family, so walking the lattice-plane positions counts
each cut once. Raw cuts, before the builder's prepass and charge balance (build_cuts.py builds them).
python enum_cuts_pvk.py PBMIN PBMAX out.json"""
import json
import sys

import numpy as np

A = 5.94863082
H = A / 2                                   # grid unit: Cs all even, Pb all odd, Br two odd + one even
PBMIN, PBMAX, OUT = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
RMAX = 2.2 * (PBMAX * A ** 3 * 3 / (4 * np.pi)) ** (1 / 3) + 4.0
n = int(RMAX / H) + 2
ax = np.arange(-n, n + 1)
G = np.array(np.meshgrid(ax, ax, ax, indexing="ij")).reshape(3, -1).T
odd = (G % 2).sum(1)
SPEC = np.full(len(G), "", dtype=object)
SPEC[odd == 0], SPEC[odd == 3], SPEC[odd == 2] = "Cs", "Pb", "Br"
G, SPEC = G[SPEC != ""], SPEC[SPEC != ""]
CENTRES = {"Pb": (1, 1, 1), "Cs": (0, 0, 0)}
rows, seen = [], set()
for cname, o in CENTRES.items():
    X = (G - np.array(o)) * H
    r = np.linalg.norm(X, axis=1)
    keep = r <= RMAX
    X, s, r = X[keep], SPEC[keep], r[keep]
    aX = np.sort(np.abs(X), axis=1)
    p100 = np.round(aX[:, 2], 4)
    p110 = np.round((aX[:, 2] + aX[:, 1]) / 2 ** 0.5, 4)
    p111 = np.round(aX.sum(1) / 3 ** 0.5, 4)
    ispb = s == "Pb"
    nc = 0
    for t1 in np.unique(p100):
        m1 = p100 <= t1
        if ispb[m1].sum() < PBMIN:
            continue
        if ispb[m1].sum() > 40 * PBMAX:
            break
        for t2 in np.unique(p110[m1]):
            m2 = m1 & (p110 <= t2)
            for t3 in np.unique(p111[m2]):
                m3 = m2 & (p111 <= t3)
                npb = int(ispb[m3].sum())
                if npb < PBMIN or npb > PBMAX:
                    continue
                idx = np.flatnonzero(m3)
                key = (cname, tuple(idx))
                if key in seen:
                    continue
                seen.add(key)
                # tight thresholds of this atom set, and which families carve something
                e = [float(p100[idx].max()), float(p110[idx].max()), float(p111[idx].max())]
                full = [p100 <= e[0], p110 <= e[1], p111 <= e[2]]
                carve = []
                for f in range(3):
                    others = np.logical_and.reduce([full[g] for g in range(3) if g != f])
                    carve.append(int(others.sum() != len(idx)))
                rows.append((cname, *e, carve, npb, int((s[idx] == "Cs").sum()), int((s[idx] == "Br").sum()),
                             round(float(r[idx].max()), 3)))
                nc += 1
    print(cname, "cuts", nc, flush=True)
# one row per distinct (centre, atom set): the tight thresholds identify it
uniq = {}
for row in rows:
    uniq.setdefault((row[0], round(row[1], 3), round(row[2], 3), round(row[3], 3)), row)
rows = sorted(uniq.values(), key=lambda t: (t[5], t[0]))
json.dump({"pbmin": PBMIN, "pbmax": PBMAX, "a": A,
           "cols": ["centre", "e100", "e110", "e111", "carve [100, 110, 111]", "nPb", "nCs", "nBr", "rmax_A"],
           "rows": rows}, open(OUT, "w"), indent=0)
print("total", len(rows))
