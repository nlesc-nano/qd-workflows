"""Relaxed states against the as-built ones: uniform contraction, displacement beyond it (inside and outer 6 A),
Pb-Br coordination (3.6 A), whether the state is still one piece (4.5 A), and contacts the lattice does not have
(Br-Br below 2.9 A, Pb-Pb below 3.6 A).
python check_relaxed.py [dir with xyz_in, out]  ->  out/check.json and a summary"""
import glob
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(sys.argv[1] if len(sys.argv) > 1 else ".")


def rd(p):
    L = open(p).read().split("\n"); n = int(L[0])
    sp = []; X = np.empty((n, 3))
    for i, l in enumerate(L[2:2 + n]):
        t = l.split(); sp.append("Br" if t[0] == "Cl" else t[0]); X[i] = t[1:4]
    return np.array(sp), X


def fit(A, B):
    """B moved rigidly onto A (Kabsch)."""
    a, b = A - A.mean(0), B - B.mean(0)
    U, _, Vt = np.linalg.svd(b.T @ a)
    d = np.sign(np.linalg.det(U @ Vt))
    return b @ (U @ np.diag([1, 1, d]) @ Vt) + A.mean(0)


def cn(sp, X):
    P, B = X[sp == "Pb"], X[sp == "Br"]
    return np.concatenate([(np.linalg.norm(P[i:i + 200, None] - B[None], axis=2) < 3.6).sum(1) for i in range(0, len(P), 200)])


def comps(X, rc=4.5):
    """Sizes of the pieces joined by distances below rc, and the largest nearest-neighbour distance."""
    n = len(X); I = []; J = []; nn = np.empty(n)
    for i in range(0, n, 300):
        D = np.linalg.norm(X[i:i + 300, None] - X[None], axis=2)
        D[np.arange(len(D)), np.arange(i, i + len(D))] = 99
        nn[i:i + 300] = D.min(1)
        a, b = np.nonzero(D < rc); I.append(a + i); J.append(b)
    I = np.concatenate(I); J = np.concatenate(J); lab = np.arange(n)
    while True:
        new = lab.copy(); np.minimum.at(new, I, lab[J])
        if (new == lab).all():
            break
        lab = new
    return sorted(np.unique(lab, return_counts=True)[1].tolist(), reverse=True), float(nn.max())


def short(A):
    """Shortest distance within A and the number of pairs below 3.6 A."""
    m, n = 99.0, 0
    for i in range(0, len(A), 300):
        D = np.linalg.norm(A[i:i + 300, None] - A[None], axis=2)
        D[np.arange(len(D)), np.arange(i, i + len(D))] = 99
        m = min(m, float(D.min())); n += int((D < 3.6).sum())
    return m, n // 2


rows = {}
for f in sorted(glob.glob(str(HERE / "out" / "rows_*.jsonl")), key=lambda f: f.endswith("rows_cont.jsonl")):
    for l in open(f):
        r = json.loads(l)
        if r.get("continued"):
            rows[r["key"]].update(E=r["E"], fmax=r["fmax"], converged=r["converged"], continued=True)
        elif r.get("status") == "ok":
            rows[r["key"]] = r
res = []
for k, r in rows.items():
    s0, X0 = rd(HERE / "xyz_in" / f"{k}.xyz"); s1, X1 = rd(HERE / "out" / "xyz" / f"{k}.xyz")
    assert (s0 == s1).all()
    F = fit(X0, X1); a = X0 - X0.mean(0); b = F - X0.mean(0)
    sc = float((a * b).sum() / (a * a).sum())                     # relaxed = sc * as-built, least squares
    d = np.linalg.norm(b - sc * a, axis=1)
    rad = np.linalg.norm(a, axis=1); surf = rad > rad.max() - 6.0
    c0, c1 = cn(s0, X0), cn(s1, X1); cs, nn = comps(X1)
    pbpb, npp = short(X1[s1 == "Pb"]) if (s1 == "Pb").sum() > 1 else (99.0, 0); brbr = short(X1[s1 == "Br"])[0]
    res.append({"key": k, "n": len(s0), "Cs": r["Cs"], "Pb": r["Pb"], "Br": r["Br"], "added_Br": r["added_Br"], "E": r["E"],
                "converged": r["converged"], "fmax": r["fmax"], "continued": bool(r.get("continued")), "scale": sc,
                "rms": float(np.sqrt((d ** 2).mean())), "dmax": float(d.max()),
                "rms_in": float(np.sqrt((d[~surf] ** 2).mean())) if (~surf).any() else None,
                "rms_out": float(np.sqrt((d[surf] ** 2).mean())), "n_gt2": int((d > 2).sum()), "n_gt2_in": int((d[~surf] > 2).sum()),
                "cn_lost": int((c1 < c0).sum()), "cn_gain": int((c1 > c0).sum()), "cn_min0": int(c0.min()), "cn_min1": int(c1.min()),
                "pieces": cs[:4], "n_pieces": len(cs), "nn_max": nn, "pbpb": pbpb, "n_pbpb": npp, "brbr": brbr})
json.dump(res, open(HERE / "out" / "check.json", "w"))
R = res
med = lambda v: float(np.median(v)) if len(v) else float("nan")
print(len(R), "states; not converged", sum(not r["converged"] for r in R), "; continued after the cap", sum(r["continued"] for r in R))
for lo, hi in ((0, 100), (100, 300), (300, 1000), (1000, 2500), (2500, 99999)):
    S = [r for r in R if lo <= r["n"] < hi]
    if S:
        print(f"{lo}-{hi} atoms: {len(S)} states, scale {med([r['scale'] for r in S]):.4f}, rms beyond it {med([r['rms'] for r in S]):.2f} A, "
              f"inside {med([r['rms_in'] for r in S if r['rms_in'] is not None]):.2f}, outer 6 A {med([r['rms_out'] for r in S]):.2f}")
N = sum(r["n"] for r in R); g = sum(r["n_gt2"] for r in R)
print(f"atoms moved > 2 A beyond the contraction: {g} of {N} ({100 * g / N:.1f} %), inside {sum(r['n_gt2_in'] for r in R)}")
print("states in more than one piece (4.5 A):", sum(r["n_pieces"] > 1 for r in R), "; largest nearest-neighbour distance", round(max(r["nn_max"] for r in R), 2))
for r in [r for r in R if r["n_pieces"] > 1][:10]:
    print("  ", r["key"], r["n"], f"Cs{r['Cs']}Pb{r['Pb']}Br{r['Br']}", r["pieces"], round(r["nn_max"], 2))
bb = {r["key"] for r in R if r["brbr"] < 2.9}; pp = {r["key"] for r in R if r["n_pbpb"]}
print(f"states with Br-Br below 2.9 A: {len(bb)} (shortest {min(r['brbr'] for r in R):.2f}); with Pb-Pb below 3.6 A: {len(pp)} "
      f"(shortest {min(r['pbpb'] for r in R):.2f}); either: {len(bb | pp)}; built with a 3-Br Pb: {sum(r['cn_min0'] <= 3 for r in R if r['key'] in bb | pp)}")
print("lowest Pb coordination before / after:", min(r["cn_min0"] for r in R), min(r["cn_min1"] for r in R),
      "; states with a Pb below 4 Br after:", sum(r["cn_min1"] < 4 for r in R))
