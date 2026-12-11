"""Refit the class model with the relaxed island-route states (Snellius, snel/out) added to the 4,303 map states.
Island states enter as differences to their own relaxed parent (E_state - E_parent, features M_state - M_parent),
so each cube's relaxation offset cancels. Environments as built (same classes as p10c/desc.py).
Variants: class (Pb + Cs classes, as p10c) and class+br (adds Br classes (n_Pb, n_Cs) as ridge deltas on 0).
Checks: map 5-fold CV per unit; island dE leave-one-cube-out (train on map + other cubes).
python refit.py [variant] -> fit2.json (fit.json layout, usable by lat.tables via FITJSON)"""
import glob, json, sys
from collections import Counter, defaultdict
import numpy as np
from lat import AX, C8, C12, HG
from families import KEYS
P10C = "/private/tmp/claude-501/s/678187491168/scratchpad/p10c"
T = json.load(open("/Users/ivaninfante/Documents/University/escience/qd-workflows/.claude/worktrees/cspbbr3-pilot/docs/plans/cspbbr3_pilot/p10term/term.json"))["states"]
D = {r["key"]: r for r in json.load(open(f"{P10C}/desc.json"))}


def desc_xyz(path):
    L = open(path).read().split("\n"); n = int(L[0]); sp = []; X = np.empty((n, 3))
    for i, l in enumerate(L[2:2 + n]):
        t = l.split(); sp.append("Br" if t[0] == "Cl" else t[0]); X[i] = t[1:4]
    ip = sp.index("Pb"); G = np.rint((X - X[ip]) / HG).astype(int)
    occ = {tuple(g): s for g, s in zip(G, sp)}
    at = lambda g, v, s: occ.get((g[0] + v[0], g[1] + v[1], g[2] + v[2])) == s  # noqa: E731
    nb = {g: sum(at(g, v, "Pb") for v in AX) for g, s in occ.items() if s == "Br"}
    pb, cs, br = Counter(), Counter(), Counter()
    for g, s in occ.items():
        if s == "Pb":
            bb = [(g[0] + v[0], g[1] + v[1], g[2] + v[2]) for v in AX if at(g, v, "Br")]
            pb[f"{len(bb)},{sum(nb[b] == 2 for b in bb)},{sum(at(g, v, 'Cs') for v in C8)}"] += 1
        elif s == "Cs":
            cs[f"{sum(at(g, v, 'Br') for v in C12)},{sum(at(g, v, 'Pb') for v in C8)}"] += 1
        else:
            br[f"{nb[g]},{sum(at(g, v, 'Cs') for v in C12)}"] += 1
    return {"pb": pb, "cs": cs, "br": br}


def load_islands():
    st = json.load(open("snel/states.json")); rows = {}
    for f in glob.glob("snel/out/rows_*.jsonl"):
        for l in open(f):
            r = json.loads(l)
            if r.get("status") == "ok" and r.get("converged"):
                rows[r["key"]] = r
    isl = []
    for key in KEYS:
        pid = f"{key}_parent"
        if pid not in rows:
            continue
        dp = desc_xyz(f"snel/xyz_in/{pid}.xyz")
        for s, v in st.items():
            if v["key"] == key and s != pid and s in rows:
                isl.append({"id": s, "key": key, "n": v["n"], "dE": rows[s]["E"] - rows[pid]["E"], "d": desc_xyz(f"snel/xyz_in/{s}.xyz"),
                            "dp": dp, "dA": len(v["C"]), "dB": len(v["P"]), "dE_model": v["dE_model"]})
    return isl


def build(variant, isl):
    use_br = variant == "class+br"
    dicts = [D[s["key"]] for s in T] + [i["d"] for i in isl] + [i["dp"] for i in isl]
    PB = sorted({k for d in dicts for k in d["pb"]}, key=lambda k: tuple(map(int, k.split(","))))
    CS = sorted({k for d in dicts for k in d["cs"]}, key=lambda k: tuple(map(int, k.split(","))))
    BR = sorted({k for d in dicts for k in d["br"]}, key=lambda k: tuple(map(int, k.split(",")))) if use_br else []
    cols = [("pb", k) for k in PB] + [("cs", k) for k in CS] + [("br", k) for k in BR]; ci = {c: j for j, c in enumerate(cols)}
    def vec(d):
        x = np.zeros(len(cols))
        for t in ("pb", "cs", "br"):
            for k, v in d[t].items():
                if (t, k) in ci:
                    x[ci[(t, k)]] = v
        return x
    PHI = np.zeros((len(cols), 5))
    for j, (t, k) in enumerate(cols):
        if t == "pb":
            nb, ns, nc = map(int, k.split(",")); PHI[j] = [1, 0, ns / 2, nc, 0]
        elif t == "cs":
            nb, npb = map(int, k.split(",")); PHI[j] = [0, 1, 0, 0, nb]
    Xm = np.array([vec(D[s["key"]]) for s in T]); ym = np.array([s["E"] for s in T])
    wm = 1 / np.sqrt(np.array([s["a"] + s["b"] for s in T], float))
    Xi = np.array([vec(i["d"]) - vec(i["dp"]) for i in isl]).reshape(len(isl), len(cols)); yi = np.array([i["dE"] for i in isl])
    wi = 1 / np.sqrt(np.array([i["dA"] + i["dB"] for i in isl], float))
    return cols, PHI, Xm, ym, wm, Xi, yi, wi


def solve(PHI, X, y, w, lam):
    """E = X (PHI c + delta): c free (5 contact coefficients), delta ridge (lam) towards 0."""
    Z = np.hstack([X @ PHI, X]); Zw = Z * w[:, None]; yw = y * w
    P = np.zeros((X.shape[1], Z.shape[1])); P[:, 5:] = np.sqrt(lam) * np.eye(X.shape[1])
    q = np.linalg.lstsq(np.vstack([Zw, P]), np.concatenate([yw, np.zeros(X.shape[1])]), rcond=None)[0]
    return q[:5], q[5:], PHI @ q[:5] + q[5:]


def evaluate(variant, lam, alpha, isl, verbose=True):
    cols, PHI, Xm, ym, wm, Xi, yi, wi = build(variant, isl)
    keys = np.array([i["key"] for i in isl]); nm = len(ym)
    rng = np.random.default_rng(0); fold = rng.integers(0, 5, nm); um = np.zeros(nm)
    for f in range(5):   # map CV, all island rows in training
        tr = fold != f
        _, _, e = solve(PHI, np.vstack([Xm[tr], Xi]), np.concatenate([ym[tr], yi]), np.concatenate([wm[tr], alpha * wi]), lam)
        um[~tr] = (ym[~tr] - Xm[~tr] @ e) / (1 / wm[~tr]) ** 2
    res = {"map_cv_per_unit": float(np.sqrt((um ** 2).mean())), "loco": {}}
    for key in dict.fromkeys(keys):   # island leave-one-cube-out
        te = keys == key
        _, _, e = solve(PHI, np.vstack([Xm, Xi[~te]]), np.concatenate([ym, yi[~te]]), np.concatenate([wm, alpha * wi[~te]]), lam)
        r = yi[te] - Xi[te] @ e
        res["loco"][str(KEYS[key])] = [float(r.mean()), float(r.std()), int(te.sum())]
    if verbose:
        print(variant, "lam", lam, "alpha", alpha, f"map CV {res['map_cv_per_unit']:.4f} eV/unit | LOCO island dE mean/sd:",
              " ".join(f"n{n} {m:+.2f}/{s:.2f}" for n, (m, s, c) in res["loco"].items()))
    return res


if __name__ == "__main__":
    isl = load_islands(); print(len(isl), "island states (converged)")
    old = defaultdict(list)
    for i in isl:
        old[i["n"]].append(i["dE"] - i["dE_model"])
    print("old model:", " ".join(f"n{n} {np.mean(v):+.2f}/{np.std(v):.2f}" for n, v in sorted(old.items())))
    scan = {}
    for variant in ("class", "class+br"):
        for lam in (3, 10, 30):
            for alpha in (0.3, 1.0):
                r = evaluate(variant, lam, alpha, isl)
                loco = np.sqrt(np.mean([m * m + s * s for m, s, c in r["loco"].values()]))
                scan[(variant, lam, alpha)] = (loco, r)
    json.dump({f"{k[0]}|{k[1]}|{k[2]}": v[1] for k, v in scan.items()}, open("refit_scan.json", "w"), indent=1)
    best = min(scan, key=lambda k: scan[k][0]); print("best", best, f"LOCO rms {scan[best][0]:.2f}")
