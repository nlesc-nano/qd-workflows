"""Stage A after relaxation: energies of the closed states, grand potential along every link at the four limits of the
relaxed window, and page chunks with the relaxed geometries.
python analyze_A.py RELAXDIR (rows_*.jsonl + xyz/) -> stageA_energies.json, profiles_A.json, page chunks relaxA/chunks/"""
import json, sys, glob, base64, gzip, collections, numpy as np
from pathlib import Path
R = Path(sys.argv[1]); W = json.load(open("/private/tmp/claude-501/s/678187491168/scratchpad/p10b/window.json"))
EB = W["E_per_fu"]["CsPbBr3"]; LIM = {k: v["mu_CsBr"] for k, v in W["limits"].items()}
M = json.load(open("closed_map_A.json")); net = json.load(open("net_A.json"))
rows = {}
for f in glob.glob(str(R / "rows_*.jsonl")):
    for l in open(f): r = json.loads(l); rows[r["id"]] = r
# energies of the 18 reused states come from the old map (E_old)
E = {}; conv = {}
for s in M["states"]:
    nm = f"s{s['id']:05d}"
    if nm in rows: E[s["id"]] = rows[nm]["E"]; conv[s["id"]] = rows[nm]["converged"]
    elif s.get("E_old") is not None: E[s["id"]] = s["E_old"]; conv[s["id"]] = True
print("energies:", len(E), "of", len(M["states"]), "| not converged:", sum(not v for v in conv.values()))
def omega(s, muC):
    muP = EB - muC; return E[s["id"]] - s["Pb"] * muP - s["Cs"] * muC
S = {s["id"]: s for s in M["states"]}
# per link chains: walk the links again (as paths.py)
import itertools
fw = json.load(open("fw.json")); lin = json.load(open("lin.json"))["links"]
E6 = [(2,0,0),(-2,0,0),(0,2,0),(0,-2,0),(0,0,2),(0,0,-2)]
OPS = [np.array([[sg[i] if p[i] == j else 0 for j in range(3)] for i in range(3)]) for p in itertools.permutations(range(3)) for sg in itertools.product((1,-1), repeat=3)]
def canon(Sx):
    A = np.array(sorted(Sx)); best = None
    for Mx in OPS:
        B = A @ Mx.T; B = B - B.min(0); B = B[np.lexsort(B.T[::-1])]; t = B.tobytes()
        if best is None or t < best: best = t
    return best
sid = {bytes.fromhex(s["key"]): s["id"] for s in net["states"]}
corners = lambda q, Sx: sum((q[0]+e[0], q[1]+e[1], q[2]+e[2]) in Sx for e in E6)  # noqa: E731
links = []
for i, j, t in lin:
    if fw[i]["m"] > 200: continue
    Pi = {(p[0]+t[0], p[1]+t[1], p[2]+t[2]) for p in map(tuple, fw[i]["P"])}; Pj = set(map(tuple, fw[j]["P"]))
    cur = set(Pi); todo = Pj - Pi; last = np.mean(list(Pi), axis=0); ch = [sid[canon(cur)]]
    while todo:
        q = max(todo, key=lambda q: (corners(q, cur), -np.linalg.norm(np.array(q) - last), q))
        cur.add(q); todo.discard(q); last = np.array(q); ch.append(sid[canon(cur)])
    links.append(ch)
prof = []
for ch in links:
    if not all(i in E for i in ch): continue
    rec = {"parent": ch[0], "child": ch[-1], "m": [S[i]["Pb"] for i in ch], "Omega": {}}
    for lim, muC in LIM.items():
        om = np.array([omega(S[i], muC) for i in ch]); om -= om[0]
        rec["Omega"][lim] = om.round(4).tolist()
    prof.append(rec)
json.dump({"E": E, "converged": conv}, open("stageA_energies.json", "w")); json.dump(prof, open("profiles_A.json", "w"))
for p in prof:
    o = np.array(p["Omega"]["CsBr"]); print(f"link Pb{p['m'][0]}->{p['m'][-1]}: end {o[-1]:+.2f} eV, hump {o.max():.2f} eV (CsBr limit)")
# page chunks: key -> int16 coords x100 (x block, y block, z block), atoms ordered Cs, Pb, Br, Cl
ORD = ["Cs", "Pb", "Br", "Cl"]; ch = collections.defaultdict(dict); out = Path("relaxA/chunks"); out.mkdir(parents=True, exist_ok=True)
idx = {}
for n, s in enumerate(sorted(M["states"], key=lambda s: s["id"])):
    f = R / "xyz" / f"s{s['id']:05d}.xyz"
    if not f.exists(): continue
    L = f.read_text().split("\n"); k = int(L[0]); at = [l.split() for l in L[2:2 + k]]
    sp = np.array([a[0] for a in at]); X = np.array([[float(v) for v in a[1:4]] for a in at]); X -= X.mean(0)
    o = np.concatenate([np.flatnonzero(sp == e) for e in ORD]); Q = np.rint(X[o] * 100).astype(np.int16)
    c = 100 + n // 300
    ch[c][s["key"]] = {"z": base64.b64encode(gzip.compress(np.ascontiguousarray(Q.T).tobytes(), 9)).decode(), "c": [int((sp == e).sum()) for e in ORD]}
    idx[s["key"]] = c
for c, d in ch.items(): json.dump(d, open(out / f"s{c:02d}.json", "w"))
json.dump(idx, open(out / "index.json", "w")); print("page chunks:", len(idx), "structures in", len(ch), "files")
