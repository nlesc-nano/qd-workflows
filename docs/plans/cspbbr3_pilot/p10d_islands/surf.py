"""How much does the surface rearrange in the relaxed route states? Relaxed vs as-built, after a Kabsch fit on the
parent core (layers below the top Pb plane). Face normal = +x of the parent (island.py, d = '+x').
Per state: new atoms off site (> 1 A), parent top-layer atoms (top Pb plane + CsBr plane) off site, Pb-Br bonds of the
as-built surface (z >= top Pb plane) broken in the relaxed state (> 3.6 A). -> surf.json"""
import glob, json, numpy as np
from lat import HG, orient, facet
from families import KEYS
st = json.load(open("snel/states.json"))
def rd(p):
    L = open(p).read().split("\n"); n = int(L[0]); sp = []; X = np.empty((n, 3))
    for i, l in enumerate(L[2:2 + n]):
        t = l.split(); sp.append("Br" if t[0] == "Cl" else t[0]); X[i] = t[1:4]
    return np.array(sp), X
def kabsch(P, Q):
    Pc, Qc = P - P.mean(0), Q - Q.mean(0); U, S, Vt = np.linalg.svd(Pc.T @ Qc); d = np.sign(np.linalg.det(U @ Vt))
    R = U @ np.diag([1, 1, d]) @ Vt; return lambda X: (X - P.mean(0)) @ R + Q.mean(0)
out = {}
for key in KEYS:
    pid = f"{key}_parent"; sp0, X0 = rd(f"snel/xyz_in/{pid}.xyz"); n0 = len(sp0)
    ip = np.nonzero(sp0 == "Pb")[0][0]; G0 = np.rint((X0 - X0[ip]) / HG).astype(int)
    zt = facet(sp0, G0, "+x")["zt"]
    for s, v in st.items():
        if v["key"] != key or not glob.os.path.exists(f"relx/{s}.xyz"): continue
        sp, Xa = rd(f"snel/xyz_in/{s}.xyz"); spr, Xr = rd(f"relx/{s}.xyz"); assert (sp == spr).all()
        G = np.rint((Xa - X0[ip]) / HG).astype(int); z = orient(G, "+x")[:, 2]
        core = z <= zt - 2; f = kabsch(Xr[core], Xa[core]); Y = f(Xr); U = Y - Xa
        # local displacement: own shift minus the mean shift of the parent atoms (excluding the top two planes) within 7 A
        ref = np.nonzero(core)[0]; d = np.empty(len(sp))
        for i in range(len(sp)):
            r = np.linalg.norm(Xa[ref] - Xa[i], axis=1); m = r < 7.5
            if m.sum() < 3: m = r < np.sort(r)[5] + 1e-6
            d[i] = np.linalg.norm(U[i] - U[ref[m]].mean(0))
        new = np.arange(len(sp)) >= n0; top = (~new) & (z >= zt)
        surf = np.nonzero(z >= zt)[0]
        pb = surf[sp[surf] == "Pb"]; br = surf[sp[surf] == "Br"]
        D0 = np.linalg.norm(Xa[pb][:, None] - Xa[br][None], axis=2); I, J = np.nonzero(np.abs(D0 - HG) < 0.05)
        Dr = np.linalg.norm(Y[pb[I]] - Y[br[J]], axis=1)
        out[s] = {"n": v["n"], "P": len(v["P"]), "C": len(v["C"]), "new_off": int((d[new] > 1.0).sum()), "n_new": int(new.sum()),
                  "top_off": int((d[top] > 1.0).sum()), "n_top": int(top.sum()), "bonds": int(len(I)), "broken": int((Dr > 3.6).sum()),
                  "d_new_rms": float(np.sqrt((d[new] ** 2).mean())) if new.any() else 0.0, "d_core_rms": float(np.sqrt((d[core] ** 2).mean())), "off_by_el": {e: int(((d > 1.0) & new & (sp == e)).sum()) for e in ("Pb", "Cs", "Br")}, "new_by_el": {e: int((new & (sp == e)).sum()) for e in ("Pb", "Cs", "Br")},
                  "d_top_rms": float(np.sqrt((d[top] ** 2).mean()))}
json.dump(out, open("surf.json", "w"))
import collections
for n in sorted({o["n"] for o in out.values()}):
    O = [o for o in out.values() if o["n"] == n and o["n_new"]]
    print(n, len(O), "states; off-site new atoms: median %.0f%%, broken surface Pb-Br bonds median %.1f%%, core rms %.2f A" % (
        100 * np.median([o["new_off"] / o["n_new"] for o in O]), 100 * np.median([o["broken"] / o["bonds"] for o in O]), np.median([o["d_core_rms"] for o in O])))
