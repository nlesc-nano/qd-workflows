"""Viewer data (view2/data/n{n}.json): every state on the free and plane routes of one cube, as built and relaxed,
top four layers of the parent + the new atoms, face normal = +z, face centre at the origin, relaxed structure fitted
(Kabsch) on the parent core onto the as-built one. Coordinates int16 in 0.01 A, gzip + base64.
Per route step: [state, dCs, dPb, Omega model, Omega relaxed, index of the cation added, its element]."""
import base64, glob, gzip, json, os, numpy as np
from lat import HG, ORIENT, facet
from families import KEYS
st = json.load(open("snel/states.json")); W = json.load(open("../p10b/window.json")); RP = json.load(open("relaxed_paths.json"))
SURF = json.load(open("surf.json")); EB = W["E_per_fu"]["CsPbBr3"]; rows = {}
for f in glob.glob("snel/out/rows_*.jsonl"):
    for l in open(f):
        r = json.loads(l); rows[r["key"]] = r
def rd(p):
    L = open(p).read().split("\n"); n = int(L[0]); sp = []; X = np.empty((n, 3))
    for i, l in enumerate(L[2:2 + n]):
        t = l.split(); sp.append("Br" if t[0] == "Cl" else t[0]); X[i] = t[1:4]
    return np.array(sp), X
def kabsch(P, Q):
    Pc, Qc = P - P.mean(0), Q - Q.mean(0); U, S, Vt = np.linalg.svd(Pc.T @ Qc); d = np.sign(np.linalg.det(U @ Vt))
    R = U @ np.diag([1, 1, d]) @ Vt; return lambda X: (X - P.mean(0)) @ R + Q.mean(0)
b64 = lambda a: base64.b64encode(gzip.compress(a.tobytes(), 9)).decode()  # noqa: E731
perm, sg = ORIENT["+x"]; os.makedirs("view2/data", exist_ok=True); index = []
for key, n in KEYS.items():
    if key not in RP: continue
    R = json.load(open(sorted(glob.glob(f"paths/{key}_*.json"))[-1]))
    pid = f"{key}_parent"; sp0, X0 = rd(f"snel/xyz_in/{pid}.xyz"); n0 = len(sp0); ip = np.nonzero(sp0 == "Pb")[0][0]
    fc = facet(sp0, np.rint((X0 - X0[ip]) / HG).astype(int), "+x"); zt = fc["zt"]
    cx, cy = np.mean([p[0] for p in fc["fp"]]) * HG, np.mean([p[1] for p in fc["fp"]]) * HG
    frame = lambda X: (X - X0[ip])[:, perm] * np.array(sg) - np.array([cx, cy, (zt + 1) * HG])  # noqa: E731
    routes = {}; need = set()
    for lim in ("CsBr", "Cs4PbBr6", "PbBr2"):
        mu = W["limits"][lim]["mu_CsBr"]; dmu = RP[key][lim]["dmu"]
        for route in ("free", "plane"):
            ids = {x[2]: s for s, v in st.items() if v["key"] == key for x in v["routes"] if x[0] == lim and x[1] == route}
            path = R[lim][route]["path"]; seq = [pid] + [ids[k] for k in range(1, len(path))]
            if any(s not in rows or not os.path.exists(f"relx/{s}.xyz") for s in seq): routes = None; break
            routes[f"{lim}/{route}"] = {"seq": seq, "path": path, "mu": mu, "dmu": dmu}; need |= set(seq)
        if routes is None: break
    if routes is None:
        print("skip", n, "(not all relaxed)"); continue
    E0 = rows[pid]["E"]; S = {}; asb = {}
    for s in need:
        sp, Xa = rd(f"snel/xyz_in/{s}.xyz"); _, Xr = rd(f"relx/{s}.xyz")
        G = np.rint((Xa - X0[ip]) / HG).astype(int); z = (G[:, perm] * np.array(sg))[:, 2]
        core = z <= zt - 2; Y = kabsch(Xr[core], Xa[core])(Xr)
        keep = np.nonzero(z >= zt - 6)[0]; new = keep >= n0
        A = np.rint(frame(Xa[keep]) * 100).astype(np.int16); Rr = np.rint(frame(Y[keep]) * 100).astype(np.int16)
        code = np.array([{"Cs": 0, "Pb": 1, "Br": 2}[e] for e in sp[keep]], np.uint8) + 3 * new.astype(np.uint8)
        S[s] = {"t": b64(code), "a": b64(A.T.copy()), "r": b64(Rr.T.copy()), "E": rows[s]["E"] - E0,
                "off": [SURF[s]["off_by_el"]["Cs"], SURF[s]["new_by_el"]["Cs"], SURF[s]["off_by_el"]["Pb"], SURF[s]["new_by_el"]["Pb"], SURF[s]["broken"]] if s in SURF else [0, 0, 0, 0, 0]}
        asb[s] = {tuple(np.rint(a / 25).astype(int)): (i, int(c) % 3) for i, (a, c) in enumerate(zip(A, code)) if c >= 3}
    out = {}
    for k, r in routes.items():
        steps = []
        for j, s in enumerate(r["seq"]):
            c, p, om_m = r["path"][j]
            om_r = 0.0 if j == 0 else rows[s]["E"] - E0 - p * (EB - r["mu"] + r["dmu"]) - c * r["mu"]
            add = [-1, -1]
            if j:
                prev = asb.get(r["seq"][j - 1], {})
                for q, (i, el) in asb[s].items():
                    if q not in prev and el != 2: add = [i, el]
            steps.append([s, c, p, round(om_m, 3), round(om_r, 3), *add])
        out[k] = {"steps": steps, "B_model": max(x[3] for x in steps), "B_relax": max(x[4] for x in steps), "dmu_relax": r["dmu"]}
    json.dump({"n": n, "key": key, "routes": out, "states": S}, open(f"view2/data/n{n}.json", "w"), separators=(",", ":"))
    index.append(n); print(n, len(S), "states", round(os.path.getsize(f"view2/data/n{n}.json") / 1e6, 2), "MB")
json.dump(index, open("view2/data/index.json", "w"))
