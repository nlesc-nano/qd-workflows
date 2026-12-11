"""Relaxed energies of the route states: (1) relaxed Omega along the model routes, each method levelled with its own
bulk and dmu*; (2) lowest-barrier route through the relaxed states only (graph: one PbBr2 or one CsBr per edge)."""
import glob, json, heapq, numpy as np
from families import KEYS
st = json.load(open("snel/states.json")); W = json.load(open("../p10b/window.json"))
EB = W["E_per_fu"]["CsPbBr3"]
LIM = {l: W["limits"][l]["mu_CsBr"] for l in ("CsBr", "Cs4PbBr6", "PbBr2")}
rows = {}
for f in glob.glob("snel/out/rows_*.jsonl"):
    for l in open(f):
        r = json.loads(l); rows[r["key"]] = r
out = {}
for key, n in KEYS.items():
    pid = f"{key}_parent"
    if pid not in rows: continue
    E0 = rows[pid]["E"]; N = n * n
    S = {s: v for s, v in st.items() if v["key"] == key and s in rows and s != pid}
    node = {(frozenset(v["P"]), frozenset(v["C"])): s for s, v in S.items()}
    node[(frozenset(), frozenset())] = pid
    dE = {s: rows[s]["E"] - E0 for s in node.values()}
    R = json.load(open(sorted(glob.glob(f"paths/{key}_*.json"))[-1]))
    res = {}
    for lim, mu in LIM.items():
        full = [s for s in node.values() if s != pid and len(st[s]["P"]) == N]
        # dmu*: lowest full layer level with the parent
        dmu = min((dE[s] - N * (EB - mu) - len(st[s]["C"]) * mu) / N for s in full)
        om = {s: 0.0 if s == pid else dE[s] - len(st[s]["P"]) * (EB - mu + dmu) - len(st[s]["C"]) * mu for s in node.values()}
        # model routes, relaxed
        mr = {}
        for route in ("free", "plane", "capped"):
            ids = {x[2]: s for s, v in S.items() for x in v["routes"] if x[0] == lim and x[1] == route}
            prof = [0.0] + [om.get(ids.get(k)) for k in range(1, len(R[lim][route]["path"]))]
            mr[route] = {"B": max(v for v in prof if v is not None), "Om_end": prof[-1], "missing": sum(v is None for v in prof)}
        # minimax over the relaxed-state graph
        adj = {}
        for (P, C), s in node.items():
            nb = []
            for (P2, C2), s2 in node.items():
                if (len(P2) - len(P) + len(C2) - len(C)) == 1 and P <= P2 and C <= C2: nb.append(s2)
            adj[s] = nb
        best = {pid: 0.0}; prev = {}; h = [(0.0, pid)]
        while h:
            b, s = heapq.heappop(h)
            if b > best.get(s, 1e9): continue
            for s2 in adj[s]:
                b2 = max(b, om[s2])
                if b2 < best.get(s2, 1e9): best[s2] = b2; prev[s2] = s; heapq.heappush(h, (b2, s2))
        end = min(full, key=lambda s: om[s])
        path = [end]
        while path[-1] != pid: path.append(prev[path[-1]])
        path = path[::-1]
        res[lim] = {"dmu": dmu, "model_routes": mr, "graph_B": best[end],
                    "graph_path": [[len(st[s]["C"]) if s != pid else 0, len(st[s]["P"]) if s != pid else 0, om[s]] for s in path],
                    "plane_end_om": min(om[s] for s in full if len(st[s]["C"]) == 0) if any(len(st[s]["C"]) == 0 for s in full) else None}
        print(n, lim, f"dmu* {dmu:.3f} | model routes relaxed: free {mr['free']['B']:.2f} plane {mr['plane']['B']:.2f} capped {mr['capped']['B']:.2f}"
              f" | best through relaxed states {best[end]:.2f} (len {len(path)-1}, Cs/Pb at end {path and len(st[end]['C'])}/{N})")
    out[key] = res
json.dump(out, open("relaxed_paths.json", "w"))
