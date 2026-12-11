"""Assemble stage A of the closed map: states (key, composition, framework, reuse of an old relaxation by exact
structure key), unit steps, framework links. -> closed_map_A.json"""
import json, collections
from pathlib import Path
ROOT = Path("/Users/ivaninfante/Documents/University/escience/qd-workflows/.claude/worktrees/cspbbr3-pilot/docs/plans/cspbbr3_pilot")
net = json.load(open("net_A.json")); fw = json.load(open("fw.json")); lin = json.load(open("lin.json"))["links"]
rows = {json.loads(l)["id"]: json.loads(l) for l in open("buildA/rows_0.jsonl")}
old = {}
for kind, d in (("dot", "p4relax"), ("step", "p4relax_steps"), ("unit", "p8units")):
    for f in (ROOT / d / "xyz_in").glob("*.xyz"):
        if (ROOT / d / "out/xyz" / f.name).exists(): old.setdefault(f.stem, (kind, d))
T = {s["key"]: s for s in json.load(open(ROOT / "p10term/term.json"))["states"]}
states = []
for s in net["states"]:
    r = rows[s["id"]]; k = r["key"]; o = old.get(k)
    states.append({"id": s["id"], "key": k, "Cs": r["Cs"], "Pb": r["Pb"], "Br": r["Br"], "n_atoms": r["n_atoms"],
                   "framework": s["fw"] is not None and s["fw"] >= 0, "fw_index": s["fw"], "links": s["links"],
                   "relaxed_from": None if o is None else f"{o[1]}/out/xyz/{k}.xyz", "old_kind": None if o is None else o[0],
                   "E_old": T[k]["E"] if k in T else None, "xyz": f"xyz/s{s['id']:05d}.xyz"})
fwA = sorted({s["fw"] for s in net["states"] if s["fw"] is not None})
out = {"stage": "A", "rule": "closed octahedra (QD_builder 37e89b7, passivation.closed_octahedra with explicit Pb sets)",
       "states": states, "steps": net["steps"],
       "frameworks": [{"index": i, "cen": fw[i]["cen"], "H_doubled": fw[i]["H"], "Pb": fw[i]["m"], "Cs": fw[i]["Cs"]} for i in fwA],
       "links": [l for l in lin if l[0] in fwA and fw[l[0]]["m"] <= 200]}
json.dump(out, open("closed_map_A.json", "w"))
reuse = [s for s in states if s["relaxed_from"]]
print("states", len(states), "frameworks", sum(s["framework"] for s in states), "steps", len(net["steps"]), "links", len(out["links"]))
print("already relaxed (exact structure key):", len(reuse), collections.Counter(s["old_kind"] for s in reuse), "| to relax:", len(states) - len(reuse))
print("atoms to relax: %.2e, largest %d" % (sum(s["n_atoms"] for s in states if not s["relaxed_from"]), max(s["n_atoms"] for s in states)))
