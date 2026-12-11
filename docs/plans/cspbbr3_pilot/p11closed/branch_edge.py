"""Edge-start branch: same Kossel walk as paths.py, but the first unit of the link starts at the max-corner site
FARTHEST from the parent's centre (a facet edge/vertex, where the island-start test finds 2x2 islands cheapest)
instead of the nearest. Counts the states that are not already in stage A. -> net_edge.json"""
import json, itertools, numpy as np, collections
fw = json.load(open("fw.json")); L = json.load(open("lin.json"))["links"]; net = json.load(open("net_A.json"))
E6 = [(2,0,0),(-2,0,0),(0,2,0),(0,-2,0),(0,0,2),(0,0,-2)]
OPS = [np.array([[s[i] if p[i] == j else 0 for j in range(3)] for i in range(3)]) for p in itertools.permutations(range(3)) for s in itertools.product((1,-1), repeat=3)]
def canon(S):
    A = np.array(sorted(S)); best = None
    for M in OPS:
        B = A @ M.T; B = B - B.min(0); B = B[np.lexsort(B.T[::-1])]; t = B.tobytes()
        if best is None or t < best: best = t
    return best
def nbr(S): return {(p[0]+e[0]//2, p[1]+e[1]//2, p[2]+e[2]//2) for p in S for e in E6}
corners = lambda q, S: sum((q[0]+e[0], q[1]+e[1], q[2]+e[2]) in S for e in E6)  # noqa: E731
known = {bytes.fromhex(s["key"]) for s in net["states"]}
new = {}; steps = []; first_kind = collections.Counter()
for i, j, t in L:
    if fw[i]["m"] > 200: continue
    Pi = {(p[0]+t[0], p[1]+t[1], p[2]+t[2]) for p in map(tuple, fw[i]["P"])}; Pj = set(map(tuple, fw[j]["P"]))
    cur = set(Pi); todo = Pj - Pi; ctr = np.mean(list(Pi), axis=0); last = None; prev = canon(cur)
    while todo:
        if last is None:
            q = max(todo, key=lambda q: (corners(q, cur), np.linalg.norm(np.array(q) - ctr), q))
        else:
            q = max(todo, key=lambda q: (corners(q, cur), -np.linalg.norm(np.array(q) - last), q))
        cur.add(q); todo.discard(q); last = np.array(q); k = canon(cur)
        if k not in known and k not in new:
            Br = len(nbr(cur)); new[k] = {"key": k.hex(), "m": len(cur), "Br": Br, "Cs": Br - 2 * len(cur), "P": sorted([list(map(int, p)) for p in cur])}
        steps.append((prev.hex(), k.hex())); prev = k
S = list(new.values())
json.dump({"states": S, "steps": steps}, open("net_edge.json", "w"))
print(f"edge-start branch: {len(steps)} unit steps, {len(S)} states not in stage A, atoms {sum(s['m'] + s['Br'] + s['Cs'] for s in S):.2e}")
