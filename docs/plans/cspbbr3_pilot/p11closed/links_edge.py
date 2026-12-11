"""Per link: dPb, dOmega at mu* = 0 (CsBr and PbBr2 limits), the supersaturation per CsPbBr3 that makes the end
balanced (dmu_c = dOmega0 / dPb), and the hump left at that supersaturation; for both walks (centre start = stage A,
edge start = branch). Omega(dmu*) = Omega0 - N_Pb dmu*. -> links_A.json"""
import json, glob, itertools, numpy as np
W = json.load(open("../p10b/window.json")); EB = W["E_per_fu"]["CsPbBr3"]; LIM = {k: W["limits"][k]["mu_CsBr"] for k in ("CsBr", "PbBr2")}
fw = json.load(open("fw.json")); lin = json.load(open("lin.json"))["links"]
M = json.load(open("closed_map_A.json")); EA = json.load(open("stageA_energies.json"))["E"]
key2E = {s["key"]: EA[str(s["id"])] for s in M["states"]}; key2comp = {s["key"]: (s["Pb"], s["Cs"]) for s in M["states"]}
netE = json.load(open("net_edge_ids.json"))
for l in itertools.chain(*[open(f) for f in glob.glob("relaxE/rows_*.jsonl")]):
    r = json.loads(l); s = next(x for x in netE["states"] if f"s{x['id']:05d}" == r["id"]); key2E["P" + s["key"]] = r["E"]; key2comp["P" + s["key"]] = (s["m"], s["Cs"])
# keys of A are structure keys; keys of E are Pb-set keys -> map Pb-set keys of A too
pkeyA = {s["key"]: s for s in json.load(open("net_A.json"))["states"]}
bykey = {s["id"]: s for s in M["states"]}
for k, s in pkeyA.items(): key2E["P" + k] = key2E[bykey[s["id"]]["key"]]; key2comp["P" + k] = (s["m"], s["Cs"])
E6 = [(2,0,0),(-2,0,0),(0,2,0),(0,-2,0),(0,0,2),(0,0,-2)]
OPS = [np.array([[sg[i] if p[i] == j else 0 for j in range(3)] for i in range(3)]) for p in itertools.permutations(range(3)) for sg in itertools.product((1,-1), repeat=3)]
def canon(Sx):
    A = np.array(sorted(Sx)); best = None
    for Mx in OPS:
        B = A @ Mx.T; B = B - B.min(0); B = B[np.lexsort(B.T[::-1])]; t = B.tobytes()
        if best is None or t < best: best = t
    return best.hex()
corners = lambda q, Sx: sum((q[0]+e[0], q[1]+e[1], q[2]+e[2]) in Sx for e in E6)  # noqa: E731
def walk(i, j, t, edge):
    Pi = {(p[0]+t[0], p[1]+t[1], p[2]+t[2]) for p in map(tuple, fw[i]["P"])}; Pj = set(map(tuple, fw[j]["P"]))
    cur = set(Pi); todo = Pj - Pi; ctr = np.mean(list(Pi), axis=0); last = None if edge else ctr; ks = [canon(cur)]
    while todo:
        if last is None: q = max(todo, key=lambda q: (corners(q, cur), np.linalg.norm(np.array(q) - ctr), q))
        else: q = max(todo, key=lambda q: (corners(q, cur), -np.linalg.norm(np.array(q) - last), q))
        cur.add(q); todo.discard(q); last = np.array(q); ks.append(canon(cur))
    return ks
def prof(ks, muC, dmu=0.0):
    muP = EB - muC; o = [key2E["P" + k] - key2comp["P" + k][0] * (muP + dmu) - key2comp["P" + k][1] * muC for k in ks]
    return np.array(o) - o[0]
out = []
for i, j, t in lin:
    if fw[i]["m"] > 200: continue
    rec = {"parent": i, "child": j, "pb": [fw[i]["m"], fw[j]["m"]], "cen": [fw[i]["cen"], fw[j]["cen"]]}
    for nm, edge in (("centre", False), ("edge", True)):
        ks = walk(i, j, t, edge); dPb = fw[j]["m"] - fw[i]["m"]; r = {}
        for lim, muC in LIM.items():
            o0 = prof(ks, muC); dmc = o0[-1] / dPb; oc = prof(ks, muC, dmc)
            r[lim] = {"dOmega0": round(float(o0[-1]), 3), "dmu_c": round(float(dmc), 4), "hump_at_dmu_c": round(float(oc.max()), 3),
                      "profile0": o0.round(3).tolist()}
        rec[nm] = r
    out.append(rec)
json.dump(out, open("links_A.json", "w"))
print(f"{'link':22s} {'dPb':>4s} {'dOmega0':>8s} {'dmu_c':>7s} {'hump@c':>7s} | edge: {'hump@c':>7s}  (CsBr limit)")
for r in out:
    a, b = r["centre"]["CsBr"], r["edge"]["CsBr"]
    print(f"{r['cen'][0]}{r['pb'][0]:<4d}-> {r['cen'][1]}{r['pb'][1]:<5d}       {r['pb'][1]-r['pb'][0]:4d} {a['dOmega0']:+8.2f} {a['dmu_c']:+7.3f} {a['hump_at_dmu_c']:7.2f} |       {b['hump_at_dmu_c']:7.2f}")
d = [r["edge"]["CsBr"]["hump_at_dmu_c"] - r["centre"]["CsBr"]["hump_at_dmu_c"] for r in out]
print("edge minus centre hump at dmu_c: mean %+.2f, min %+.2f, max %+.2f, edge lower in %d of %d" % (np.mean(d), min(d), max(d), sum(x < -1e-3 for x in d), len(d)))
