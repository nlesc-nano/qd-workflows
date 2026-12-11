"""Intermediates: one closed unit (one Pb with its octahedron, Cs by neutrality) per step along each link.
Order (Kossel, kink first, local): add the site of dP sharing the most corners with the current set; ties -> nearest
to the previous added Pb, then lexicographic. Every state keyed by its Pb set up to Oh + translation (canonical form);
states shared by several links are one node. -> states.json (key -> m, Cs, links), steps.json"""
import json, itertools, sys, numpy as np, collections
CAP = int(sys.argv[1]) if len(sys.argv) > 1 else 600
fw = json.load(open("fw.json")); L = json.load(open("lin.json"))["links"]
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
states = {}; steps = []; per_link = []
def node(S, tag):
    k = canon(S)
    if k not in states:
        Br = len(nbr(S)); states[k] = {"id": len(states), "key": k.hex(), "m": len(S), "Br": Br, "Cs": Br - 2 * len(S), "fw": None, "links": 0, "P": sorted([list(map(int, p)) for p in S])}
    states[k]["links"] += 1
    if tag is not None: states[k]["fw"] = tag
    return states[k]["id"]
for i, j, t in L:
    if fw[i]["m"] > CAP: continue
    Pi = {(p[0]+t[0], p[1]+t[1], p[2]+t[2]) for p in map(tuple, fw[i]["P"])}; Pj = set(map(tuple, fw[j]["P"]))
    cur = set(Pi); todo = Pj - Pi; last = np.mean(list(Pi), axis=0)
    prev = node(cur, i); n_new = 0
    while todo:
        q = max(todo, key=lambda q: (corners(q, cur), -np.linalg.norm(np.array(q) - last), q))
        cur.add(q); todo.discard(q); last = np.array(q)
        before = len(states); s = node(cur, j if not todo else None); n_new += len(states) > before
        steps.append((prev, s)); prev = s
    per_link.append((fw[i]["m"], fw[j]["m"] - fw[i]["m"], n_new))
S = list(states.values())
json.dump({"states": [{k: v for k, v in s.items()} for s in S], "steps": steps}, open(f"net_{CAP}.json", "w"))
print(f"parents <= {CAP} Pb: links {len(per_link)}, unit steps {len(steps)}, distinct states {len(S)} "
      f"(frameworks {sum(s['fw'] is not None for s in S)}), largest state {max(s['m'] for s in S)} Pb")
print("  states shared by >1 link:", sum(s["links"] > 1 for s in S), "| states by size:", np.histogram([s["m"] for s in S], bins=[0, 32, 100, 200, 400, 800, 2000])[0].tolist())
print("  atoms (Pb+Br+Cs) total over states: %.2e" % sum(s["m"] + s["Br"] + s["Cs"] for s in S))
