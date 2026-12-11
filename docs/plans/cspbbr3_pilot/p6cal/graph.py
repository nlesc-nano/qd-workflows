"""Growth network of the relaxed CsPbBr3 map: nodes = relaxed states (p5map states.json: Wulff dots and layer-step
states), edges = consecutive positions of the layer-step lineage paths (tree/steps_page.json) whose states are all
relaxed. Each edge a -> b carries its change (dCs, dPb) (Br follows: dBr = dCs + 2 dPb):
  iso   (0, 0)            same composition, a structural move (mostly near the child dot);
  CsBr  (+n, 0)           a CsBr layer grows;   PbBr2 (0, +n) a PbBr2 layer grows;
  swap  (-n, +k) etc.     a layer of one salt replaced by the other (termination change).
python graph.py -> graph.json (nodes with key, cs, pb, om0, kind; edges [a, b, dCs, dPb, path id])"""
import json
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
S = json.load(open(ROOT / "p5map" / "page" / "data" / "states.json")); K = {r["key"]: r for r in S}
d = json.load(open(ROOT / "tree" / "steps_page.json")); idx = [s["key"] for s in d["states"]]
E = {}; paths = 0
for pid, (p, c, fam, path) in enumerate(d["steps"]):
    keys = [(x[2:] if isinstance(x, str) else idx[x]) for x, _ in path]
    keys = [p] + keys + [c]
    if not all(k in K for k in keys):
        continue
    paths += 1
    for a, b in zip(keys, keys[1:]):
        if a != b and (a, b) not in E and (b, a) not in E:
            E[(a, b)] = (K[b]["cs"] - K[a]["cs"], K[b]["pb"] - K[a]["pb"], pid, fam)


def typ(dc, dp):
    if dc == 0 and dp == 0:
        return "iso"
    if dc >= 0 and dp >= 0:
        return "CsBr" if dp == 0 else "PbBr2" if dc == 0 else "both"
    if dc <= 0 and dp <= 0:
        return "loss"
    return "swap"


nodes = sorted({k for e in E for k in e})
print("paths", paths, "edges", len(E), "nodes", len(nodes), Counter(typ(v[0], v[1]) for v in E.values()))
json.dump({"nodes": [{k: K[n].get(k) for k in ("key", "kind", "cs", "pb", "br", "n", "om0", "exc0", "flag", "fam")} for n in nodes],
           "edges": [[a, b, v[0], v[1], v[2], v[3], typ(v[0], v[1])] for (a, b), v in E.items()]},
          open(HERE / "graph.json", "w"))
