"""Wulff-dot data for the map page: all 463 relaxed builder dots of the map with the network's free energy G
(E + G_tr+rot + F_vib fit + w_A S), their ligand sites, how far the relaxation moved them from the as-built cut, and both
structures (as built and relaxed, same atom order).

On the rebuilt map (p6new): as-built and relaxed structures from the old map's folders where unchanged, from
p2b/relax/new otherwise.     python p6new/omega_page/build_dots.py
"""
import base64, gzip, json, sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent; P6N = HERE.parent; ROOT = P6N.parent; P6 = ROOT / "p6cal"
import os; os.environ["PVK_NET"] = str(P6N)      # the rebuilt map (QD_builder c304ac6): graph, sites, surface, states
NEW = ROOT / "p2b" / "map_page" / "data"
sys.path.insert(0, str(P6)); argv = sys.argv[1:]; sys.argv = ["x"]
import network_growth_pvk as ng  # noqa: E402

SEL = json.load(open(ROOT / "p2b" / "map_select.json"))
SRC = {k: ROOT / v for k, v in SEL["kept_from"].items()} | {k: ROOT / "p2b" / "relax" / "new" for k in SEL["new"]}
wA, Sa = ng.w_area(); a_, b_, c_ = ng.fvib_fit()
sites = json.load(open(P6N / "sites.json"))
St = [r for r in json.load(open(NEW / "states.json")) if r["kind"] == "dot"]
B = {d["key"]: d for d in json.load(open(ROOT / "p2b" / "res" / "dots.json"))}
_nj = json.load(open(HERE / "data" / "net.json")); net_keys = set(r["key"] for r in _nj["states"][:_nj["n_net"]])
ORD = {"Cs": 0, "Pb": 1, "Br": 2, "Cl": 3}


def read(p):
    L = open(p).read().split("\n"); n = int(L[0]); at = [l.split() for l in L[2:2 + n]]
    return [a[0] for a in at], np.array([[float(x) for x in a[1:4]] for a in at])


def enc(X):
    q = np.round((X - X.mean(0)) * 100).astype(np.int16)
    return base64.b64encode(gzip.compress(q.T.copy().tobytes(), 9)).decode()


def align(P, Q):
    """Best similarity fit of P onto Q (rotation + uniform scale): returns the fitted P."""
    P0, Q0 = P - P.mean(0), Q - Q.mean(0)
    U, s, Vt = np.linalg.svd(P0.T @ Q0); d = np.sign(np.linalg.det(U @ Vt))
    D = np.diag([1, 1, d]); R = U @ D @ Vt; sc = (s * np.diag(D)).sum() / (P0 ** 2).sum()
    return sc * P0 @ R + Q.mean(0), sc


def links(sp, X):
    """Pb-Pb pairs sharing a Br (Pb-Br < 3.6 A): corner (Pb-Pb > 5.2 A) and close (edge/face sharing)."""
    pb = [i for i, s in enumerate(sp) if s == "Pb"]; br = [i for i, s in enumerate(sp) if s in ("Br", "Cl")]
    d = np.linalg.norm(X[pb][:, None] - X[br][None], axis=2) < 3.6
    sh = (d.astype(int) @ d.T.astype(int)); np.fill_diagonal(sh, 0)
    dpp = np.linalg.norm(X[pb][:, None] - X[pb][None], axis=2)
    iu = np.triu_indices(len(pb), 1); s_ = sh[iu] > 0
    cn = d.sum(1)
    return int((s_ & (dpp[iu] > 5.2)).sum()), int((s_ & (dpp[iu] <= 5.2)).sum()), np.bincount(cn, minlength=7).tolist()


recs, chunks, acc, cur = [], {}, 0, 0
for r in sorted(St, key=lambda r: r["n"]):
    k = r["key"]; spb, Xb = read(SRC[k] / "xyz_in" / f"{k}.xyz"); spr, Xr = read(SRC[k] / "out" / "xyz" / f"{k}.xyz")
    assert len(spb) == len(spr)
    o = sorted(range(len(spb)), key=lambda i: ORD[spb[i]])
    spb = [spb[i] for i in o]; Xb = Xb[o]; spr = [spr[i] for i in o]; Xr = Xr[o]
    Xf, sc = align(Xb, Xr); dev = np.linalg.norm(Xf - Xr, axis=1)
    ipb = np.array([s == "Pb" for s in spb]); ics = np.array([s == "Cs" for s in spb])
    cb, eb, cnb = links(spb, Xb); cr, er, cnr = links(spr, Xr)
    cnt = [sum(s == x for s in spb) for x in ("Cs", "Pb", "Br", "Cl")]
    if acc > 80000:
        cur += 1; acc = 0
    acc += len(spb); chunks.setdefault(cur, {})[k] = {"c": cnt, "z": enc(Xr), "zb": enc(Xb)}
    b = B[k]; m = min(r["cs"], r["pb"])
    recs.append({"key": k, "cs": r["cs"], "pb": r["pb"], "br": r["br"], "xa": r["xa"], "n": r["n"], "m": m,
                 "k": r["pb"] - m, "nn": r["cs"] - m, "d": r["d"], "cube": r["cube"], "cen": r["cen"], "main": r["main"],
                 "carve": b["carves"][0], "cut": b["cuts"][0], "pbcn0": b["PbCN"], "pbcn1": cnr,
                 "G": round(float(r["E"] + r["gtr"] + a_ * r["cs"] + b_ * r["pb"] + c_ + wA * Sa[k]), 4),
                 "S": round(float(Sa[k]), 1), "NX": int(sites[k][0]), "NL": int(sites[k][1]),
                 "scale": round(float(sc), 4), "rms": round(float(np.sqrt((dev ** 2).mean())), 3),
                 "rmsPb": round(float(np.sqrt((dev[ipb] ** 2).mean())), 3), "rmsCs": round(float(np.sqrt((dev[ics] ** 2).mean())), 3),
                 "movPb": int((dev[ipb] > 1.0).sum()), "corner0": cb, "close0": eb, "corner1": cr, "close1": er,
                 "brbr": r["brbr"], "pbpb": r["pbpb"], "net": k in net_keys, "ch": cur})
for c, v in chunks.items():
    json.dump(v, open(HERE / "data" / f"d{c:02d}.json", "w"), separators=(",", ":"))
json.dump(recs, open(HERE / "data" / "dots.json", "w"), separators=(",", ":"))
print(len(recs), "dots,", len(chunks), "chunks")
