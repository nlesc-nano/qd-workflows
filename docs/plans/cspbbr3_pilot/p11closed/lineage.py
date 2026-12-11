"""Lineage of the closed frameworks: parent F -> child F' if F (translated, Oh-image) is contained in F';
transitive reduction. For each link: added Pb (dP), and the families on which they sit. -> lin.json"""
import json, itertools, numpy as np, collections
fw = json.load(open("fw.json")); N = len(fw)
P = [set(map(tuple, v["P"])) for v in fw]
OPS = [np.array([[s[i] if p[i] == j else 0 for j in range(3)] for i in range(3)]) for p in itertools.permutations(range(3)) for s in itertools.product((1,-1), repeat=3)]
def contains(i, j):  # some translate of P[i] inside P[j]; Oh-symmetric sets so translations only, parity-consistent
    off = (fw[j]["cen"] != fw[i]["cen"])
    rng = range(-3, 4)
    for t in itertools.product(rng, repeat=3):
        if any((x % 2) != off for x in t): continue
        if all((p[0]+t[0], p[1]+t[1], p[2]+t[2]) in P[j] for p in P[i]): return t
    return None
C = {}
for i in range(N):
    for j in range(N):
        if fw[j]["m"] <= fw[i]["m"]: continue
        t = contains(i, j)
        if t is not None: C[(i, j)] = t
succ = collections.defaultdict(set)
for (i, j) in C: succ[i].add(j)
links = []
for (i, j), t in C.items():
    if any(k in succ[i] and j in succ[k] for k in succ[i]): continue  # not minimal
    links.append((i, j, t))
roots = [i for i in range(N) if not any(j == i for _, j, _ in links)]
dP = [fw[j]["m"] - fw[i]["m"] for i, j, _ in links]
json.dump({"links": [[i, j, list(t)] for i, j, t in links]}, open("lin.json", "w"))
print("links", len(links), "roots", [(fw[r]["cen"], fw[r]["m"]) for r in roots], "leaves", sum(1 for i in range(N) if not succ[i]))
print("added Pb per link: median", np.median(dP), "max", max(dP), "| links with parent <= 200 / 600 Pb:", sum(fw[i]["m"] <= 200 for i, _, _ in links), sum(fw[i]["m"] <= 600 for i, _, _ in links))
print("sum of added Pb over links (parent <= 200 / 600):", sum(d for (i, _, _), d in zip(links, dP) if fw[i]["m"] <= 200), sum(d for (i, _, _), d in zip(links, dP) if fw[i]["m"] <= 600))
for i, j, t in sorted(links, key=lambda x: fw[x[0]]["m"])[:14]: print(f"  {fw[i]['cen']}{fw[i]['m']} -> {fw[j]['cen']}{fw[j]['m']}  +{fw[j]['m']-fw[i]['m']} Pb, Cs {fw[i]['Cs']} -> {fw[j]['Cs']}")
