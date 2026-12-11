"""Unit intermediates and quenched isomers into the network (laptop, light): one record per relaxed state with the
fields the simulator reads from the map (cs, pb, br, E, gtr, kind), its vdW surface (relaxed, as surface.py) and its
ligand sites (as built, as sites.py; a quenched isomer takes the sites of its start), and the steps:
  unit steps of grow_units.py (CsBr, PbBr2, loss), between map states and intermediates alike;
  iso steps from every quenched isomer <key>_q to its start.
python pack_units.py -> units_states.json, units_graph.json ({"edges": [[a, b, dCs, dPb, 0, "unit", typ], ...]})"""
import glob
import json
import sys
from pathlib import Path

import numpy as np
from ase.io import read

HERE = Path(__file__).resolve().parent; ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "p5map")); sys.path.insert(0, str(ROOT / "p6cal"))
_src = open(ROOT / "p5map" / "pack_map.py").read()        # pack_map runs its CLI on import: take only g_trrot
exec(_src[_src.index("T = 298.15"):_src.index("    return float(g - KB * T * np.log(q))") + 41], globals())
from sites import csbr_layer_sites, open_pb  # noqa: E402
from surface import s_vdw  # noqa: E402

U = json.load(open(HERE / "units.json"))
rows = {r["key"]: r for f in glob.glob(str(HERE / "out" / "rows_*.jsonl")) for r in map(json.loads, open(f))
        if r.get("status") == "ok"}
iso = [r for f in glob.glob(str(HERE / "out" / "iso_*.jsonl")) for r in map(json.loads, open(f)) if r["kept"]]
St = {r["key"]: r for r in json.load(open(ROOT / "p5map" / "page" / "data" / "states.json"))}
SI = json.load(open(ROOT / "p6cal" / "sites.json"))
info = {s["key"]: s for s in U["states"]}


def rec(key, xyz_rel, xyz_built, E, start=None):
    a = read(xyz_rel); el = a.get_chemical_symbols()
    b = read(xyz_built); eb = np.array(["Br" if s == "Cl" else s for s in b.get_chemical_symbols()])
    return {"key": key, "kind": "unit" if start is None else "iso", "cs": el.count("Cs"), "pb": el.count("Pb"),
            "br": el.count("Br"), "n": len(el), "E": round(E, 5), "gtr": round(g_trrot(el, a.positions), 4),
            "S": round(s_vdw(el, a.positions), 1), "NX": len(csbr_layer_sites(eb, b.positions)), "NL": open_pb(eb, b.positions),
            "flag": [], "start": start, "pairs": info.get(start or key, {}).get("pairs")}


out = []
for k, r in rows.items():
    out.append(rec(k, HERE / "out" / "xyz" / f"{k}.xyz", HERE / "xyz_in" / f"{k}.xyz", r["E"]))
for r in iso:
    k = r["start"]
    built = HERE / "xyz_in" / f"{k}.xyz" if k in info and not info[k]["map"] else \
        (glob.glob(str(ROOT / "p4relax*" / "xyz_in" / f"{k}.xyz")))[0]
    out.append(rec(k + "_q", HERE / "out" / "xyz" / f"{k}_q.xyz", built, r["E_q"], start=k))
have = {r["key"] for r in out} | set(St)
E = []
for a, b, typ in U["edges"]:
    if a in have and b in have:
        ca = St.get(a) or next(x for x in out if x["key"] == a); cb = St.get(b) or next(x for x in out if x["key"] == b)
        E.append([a, b, cb["cs"] - ca["cs"], cb["pb"] - ca["pb"], 0, "unit", typ])
for r in out:
    if r["kind"] == "iso":
        E.append([r["start"], r["key"], 0, 0, 0, "unit", "iso"])
json.dump(out, open(HERE / "units_states.json", "w"))
json.dump({"edges": E}, open(HERE / "units_graph.json", "w"))
print(len(out), "states (", sum(r["kind"] == "iso" for r in out), "quenched isomers );", len(E), "steps;",
      len(U["edges"]) - sum(e[6] != "iso" for e in E), "unit steps dropped (state not relaxed)")
