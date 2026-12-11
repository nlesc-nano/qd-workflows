"""Growth network of the rebuilt CsPbBr3 map (QD_builder c304ac6; p2b/map_page/data/states.json), with the rule of
p6cal/graph.py unchanged: each dot-to-dot step's chain = parent, its layer-step states in the order of
p2b/steps/tasks.json, child; consecutive states of a chain are joined; a chain enters only if all its states are relaxed. Each node lists the
centres of the chains it lies on ("cen"): on this map the Pb- and Cs-centred families share the stoichiometric n^3
cubes, so the simulator takes the Cs-centred family from "cen" instead of from a separate component.
python p6new/graph_new.py -> p6new/graph.json"""
import json
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent; ROOT = HERE.parent
S = json.load(open(ROOT / "p2b/map_page/data/states.json")); K = {r["key"]: r for r in S}
TT = json.load(open(ROOT / "p2b/steps/tasks.json")); T = TT["steps"]
tid2key = {int(k): v for k, v in json.load(open(ROOT / "p2b/steps/tid2key.json")).items()}   # every built cut (Hyperion rows)
cut2key = {t["cut_key"]: tid2key.get(t["tid"]) for t in TT["tasks"]}
E = {}; paths = 0; CEN = {}                      # CEN: centres (Pb/Cs) of the chains each state lies on
for pid, s in enumerate(T):
    keys = [s["parent"]] + [st.get("is") or cut2key.get(st["cut_key"]) for st in s["states"]] + [s["child"]]
    if not all(k in K for k in keys):
        continue
    paths += 1
    for k in keys:
        CEN.setdefault(k, set()).add(s["centre"])
    for a, b in zip(keys, keys[1:]):
        if a != b and (a, b) not in E and (b, a) not in E:
            E[(a, b)] = (K[b]["cs"] - K[a]["cs"], K[b]["pb"] - K[a]["pb"], pid, s["family"])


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
json.dump({"nodes": [{k: K[n].get(k) for k in ("key", "kind", "cs", "pb", "br", "n", "om0", "exc0", "flag", "fam")} | {"cen": sorted(CEN[n])}
                     for n in nodes],
           "edges": [[a, b, v[0], v[1], v[2], v[3], typ(v[0], v[1])] for (a, b), v in E.items()]},
          open(HERE / "graph.json", "w"))
