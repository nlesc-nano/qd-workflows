"""Family-tree page for the closed-octahedra map (stage A built). Uses the v3 page template, adapted.
Dots = the 185 closed frameworks (built from their Wulff recipes, fwbuild/), edges = lin.json, states = stage-A
intermediates (buildA/), one closed unit per step. Relaxed geometries: the chunk files of the v3 page.
python build_page_closed.py template_closed.html page/"""
import base64, collections, gzip, itertools, json, re, shutil, sys
from pathlib import Path
import numpy as np
ROOT = Path("/Users/ivaninfante/Documents/University/escience/qd-workflows/.claude/worktrees/cspbbr3-pilot/docs/plans/cspbbr3_pilot")
tpl, outdir = sys.argv[1], Path(sys.argv[2])
H = 5.94863082 / 2; CODE = {"Cs": 1, "Pb": 2, "Br": 3, "Cl": 4}; CAP = 200
E6 = [(2,0,0),(-2,0,0),(0,2,0),(0,-2,0),(0,0,2),(0,0,-2)]
OPS = [np.array([[s[i] if p[i] == j else 0 for j in range(3)] for i in range(3)]) for p in itertools.permutations(range(3)) for s in itertools.product((1,-1), repeat=3)]
def canon(S):
    A = np.array(sorted(S)); best = None
    for M in OPS:
        B = A @ M.T; B = B - B.min(0); B = B[np.lexsort(B.T[::-1])]; t = B.tobytes()
        if best is None or t < best: best = t
    return best
def read(f):
    L = Path(f).read_text().split("\n"); at = [l.split() for l in L[2:] if l.strip()]
    return [a[0] for a in at], np.array([[float(v) for v in a[1:4]] for a in at])
def grid(sym, X):
    g = (X - X[sym.index("Pb")]) / H; G = np.rint(g).astype(int); assert np.abs(g - G).max() < 0.05; return G
def bitmap(sym, G, new=None):
    G = G - G.min(0); A = np.zeros(G.max(0) + 1, np.uint8)
    A[G[:, 0], G[:, 1], G[:, 2]] = np.array([CODE[s] for s in sym]) + 4 * (new if new is not None else 0)
    assert np.count_nonzero(A) == len(sym)
    return {"d": list(map(int, A.shape)), "z": base64.b64encode(gzip.compress(A.tobytes(), 9)).decode()}
def lexmin(A): A = np.asarray(A); return A[np.lexsort(A.T[::-1])[0]]

fw = json.load(open("fw.json")); lin = json.load(open("lin.json"))["links"]
fwrows = [json.loads(l) for l in open("fwbuild/rows.jsonl")]
net = json.load(open("net_A.json")); brow = {json.loads(l)["id"]: json.loads(l) for l in open("buildA/rows_0.jsonl")}
relaxed_all = json.loads(re.search(r'"relaxed":(\{[^}]*\})', open(ROOT / "p2b/page_v3/index.html").read()).group(1))
old_dots = [l.strip().replace(".xyz", "") for l in open(ROOT / "p4relax/keys.txt") if l.strip()]
old_states = {s["key"] for s in json.load(open(ROOT / "p4relax_steps/states.json"))}
old_relaxed = set(old_dots) | old_states
structs = {}

# ---- frameworks (dots)
fwA = {s["fw"] for s in net["states"] if s["fw"] is not None}
D = []; key2fw = {}
for i, (f, r) in enumerate(zip(fw, fwrows)):
    sym, X = read(f"fwbuild/xyz/f{i:03d}.xyz"); G = grid(sym, X); structs[r["key"]] = bitmap(sym, G); key2fw[r["key"]] = i
    P = np.array(f["P"]); a = np.abs(P); lv = [a.max(1), np.max([a[:,0]+a[:,1], a[:,1]+a[:,2], a[:,0]+a[:,2]], 0), a.sum(1)]
    Sset = set(map(tuple, P)); outer = np.array([sum((p[0]+e[0], p[1]+e[1], p[2]+e[2]) in Sset for e in E6) < 6 for p in map(tuple, P)])
    on = {fam: (lv[j] == lv[j].max()) & outer for j, fam in enumerate(("100", "110", "111"))}
    off = 0 if f["cen"] == "Pb" else 1; R = int(np.abs(P).max()) + 4
    g = np.array([v for v in itertools.product(range(-R - off, R + 1 + off), repeat=3) if all((x - off) % 2 == 0 for x in v)])
    ga = np.abs(g); L = [ga.max(1), np.max([ga[:,0]+ga[:,1], ga[:,1]+ga[:,2], ga[:,0]+ga[:,2]], 0), ga.sum(1)]
    def cutn(skip):
        skip = {skip} if isinstance(skip, int) else set(skip); m = np.ones(len(g), bool)
        for jj in range(3):
            if jj not in skip: m &= L[jj] <= f["H"][jj]
        S = set(map(tuple, g[m]))
        while True:
            bad = {p for p in S if sum((p[0]+e[0], p[1]+e[1], p[2]+e[2]) in S for e in E6) < 3}
            if not bad or bad == S: break
            S -= bad
        return len(S)
    FAMS = ("100", "110", "111"); cj = {jj for jj in range(3) if cutn(jj) != f["m"]}
    for pair in ((0, 1), (0, 2), (1, 2)):      # planes of two families that only cut together (each alone changes nothing)
        if not (set(pair) & cj) and cutn(pair) != f["m"]: cj |= set(pair)
    carv = ["+".join(FAMS[jj] for jj in sorted(cj))] if cj else ["100"]
    carv = carv[0].split("+")
    tot = sum(int(on[fam].sum()) for fam in carv) or 1
    frac = {fam: (round(int(on[fam].sum()) / tot, 3) if fam in carv else 0.0) for fam in on}
    ext = np.ptp(P, 0); ncube = round(f["m"] ** (1 / 3))
    is_cube = ncube ** 3 == f["m"] and all(e == 2 * (ncube - 1) for e in ext)

    ms = "kept" if r["key"] in old_relaxed else ("new" if i in fwA else "out")
    D.append({"key": r["key"], "pb": r["Pb"], "cs": r["Cs"], "br": r["Br"], "cl": 0, "n": r["n_atoms"], "d": r["d_nm"],
              "cn": r["PbCN"], "cen": [f["cen"]], "carves": ["+".join(carv) or "100"], "cube": bool(is_cube),
              "main": max(frac, key=frac.get), "frac": frac, "rc": [f["cen"], [r["fd"]["100"], r["fd"]["110"], r["fd"]["111"]], 1],
              "ms": ms, "H": f["H"]})
edges = [[i, j, [f"+{fw[j]['m'] - fw[i]['m']} Pb"]] for i, j, t in lin]

# ---- stage-A walk again (as paths.py) to get each link's chain and, for each state, the parent it first grew from
sid_of = {bytes.fromhex(s["key"]): s["id"] for s in net["states"]}
first_parent = {}; STATES = []; sidx = {}; STEPS = []
corners = lambda q, S: sum((q[0]+e[0], q[1]+e[1], q[2]+e[2]) in S for e in E6)  # noqa: E731
for i, j, t in lin:
    if fw[i]["m"] > CAP: continue
    Pi = {(p[0]+t[0], p[1]+t[1], p[2]+t[2]) for p in map(tuple, fw[i]["P"])}; Pj = set(map(tuple, fw[j]["P"]))
    cur = set(Pi); todo = Pj - Pi; last = np.mean(list(Pi), axis=0); chain = []; k = 0
    while todo:
        q = max(todo, key=lambda q: (corners(q, cur), -np.linalg.norm(np.array(q) - last), q))
        cur.add(q); todo.discard(q); last = np.array(q); k += 1
        if not todo: break
        sid = sid_of[canon(cur)]; first_parent.setdefault(sid, (set(cur), Pi))
        key = brow[sid]["key"]
        if key in key2fw: chain.append([-(key2fw[key] + 1), k]); continue
        if sid not in sidx:
            sidx[sid] = len(STATES); b = brow[sid]
            STATES.append({"key": key, "pb": b["Pb"], "cs": b["Cs"], "br": b["Br"], "cl": 0, "n": b["n_atoms"], "cn": {"6": b["Pb"]},
                           "ms": "kept" if key in old_relaxed else "new", "sid": sid})
        chain.append([sidx[sid], k])
    STEPS.append([i, j, "unit", chain, True, k])
# bitmaps of the states, the added octahedra (Pb + their own Br) highlighted against the first parent
nhl = 0
for t in STATES:
    sym, X = read(f"buildA/xyz/s{t['sid']:05d}.xyz"); G = grid(sym, X)
    S, Pi = first_parent[t["sid"]]; Gpb = G[np.array(sym) == "Pb"]
    sh = lexmin(np.array(sorted(S))) - lexmin(Gpb); Gs = G + sh
    new = None
    if {tuple(p) for p in Gpb + sh} == S:
        oldBr = {(p[0]+e[0]//2, p[1]+e[1]//2, p[2]+e[2]//2) for p in Pi for e in E6}
        new = np.array([(s == "Pb" and tuple(g) not in Pi) or (s == "Br" and tuple(g) not in oldBr) for s, g in zip(sym, map(tuple, Gs))])
        nhl += 1
    structs[t["key"]] = bitmap(sym, G, new)
# ---- old map dots that drop out (open dots)
keys_page = set(structs)
closed_old = {r["id"] for r in json.load(open("match.json")) if r["kind"] == "dot" and r["closed"]}
REM = []
for k in old_dots:
    if k in keys_page or k in closed_old: continue
    sym, X = read(ROOT / "p4relax/xyz_in" / f"{k}.xyz"); c = collections.Counter(sym)
    REM.append({"key": k, "kind": "dot", "pb": c["Pb"], "cs": c["Cs"], "br": c["Br"], "cl": c["Cl"], "n": len(sym)})
    structs[k] = bitmap(sym, grid(sym, X))
REM.sort(key=lambda r: (r["pb"], r["n"]))
relaxed = {k: relaxed_all[k] for k in structs if k in relaxed_all}
newrel = json.load(open("relaxA/chunks/index.json")); relaxed.update({k: v for k, v in newrel.items() if k in structs})
LK = {(r["parent"], r["child"]): r for r in json.load(open("links_A.json"))}
for st in STEPS:
    r = LK[(st[0], st[1])]; c = r["centre"]; e = r["edge"]
    st.append({"o": c["CsBr"]["profile0"], "oP": c["PbBr2"]["profile0"], "dmc": c["CsBr"]["dmu_c"], "dmcP": c["PbBr2"]["dmu_c"],
               "hump": c["CsBr"]["hump_at_dmu_c"], "humpE": e["CsBr"]["hump_at_dmu_c"]})
nmapA = len([d for d in D if d["ms"] != "out"])
data = {"dots": D, "edges": edges, "structs": structs, "mmax": CAP, "states": [{k: v for k, v in t.items() if k != "sid"} for t in STATES],
        "steps": STEPS, "removed": REM, "norm": [],
        "map": {"dot_mmax": CAP, "step_mmax": CAP, "old": [len(old_dots), len(old_states)],
                "new": [len(fwA), len(STATES)]},
        "recipe": {"qdb": "37e89b7", "branch": "feat/abx3-closed-octahedra", "mode": "remove", "cif": "examples/library/cifs/CsPbBr3_cubic.cif",
                   "preset": __import__("scan_pvk").PRESET}, "relaxed": relaxed}
data["recipe"]["preset"] = dict(data["recipe"]["preset"]); pas = dict(data["recipe"]["preset"].get("passivation", {})); pas["closed_octahedra"] = True
data["recipe"]["preset"]["passivation"] = pas
(outdir / "data").mkdir(parents=True, exist_ok=True)
for ch in sorted(set(relaxed.values())):
    src = Path("relaxA/chunks") / f"s{ch:02d}.json" if ch >= 100 else ROOT / "p2b/page_v3/data" / f"s{ch:02d}.json"
    shutil.copy(src, outdir / "data" / f"s{ch:02d}.json")
html = open(tpl).read().replace("/*DATA*/", json.dumps(data, separators=(",", ":")))
(outdir / "index.html").write_text(html)
print(f"dots {len(D)} (stage A {sum(d['ms'] != 'out' for d in D)}), edges {len(edges)}, steps {len(STEPS)}, states on page {len(STATES)} "
      f"(highlight {nhl}), dropped old dots {len(REM)}, relaxed {len(relaxed)} in {len(set(relaxed.values()))} chunks; html {len(html)/1e6:.1f} MB")
print("ms:", collections.Counter(d["ms"] for d in D), collections.Counter(t["ms"] for t in STATES))
