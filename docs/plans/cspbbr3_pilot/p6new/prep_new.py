"""Ligand sites (p6cal/sites.py) and vdW surface (p6cal/surface.py) of the structures new in the rebuilt map
(p2b/relax/new: xyz_in as built, out/xyz relaxed), merged with the old map's values (same keys = same structure):
python prep_new.py ROOT -> ROOT/p6new/sites.json, surface.json"""
import json, sys
from pathlib import Path

import numpy as np
from ase.io import read

ROOT = Path(sys.argv[1]); sys.path.insert(0, str(ROOT / "p6cal"))
from sites import csbr_layer_sites, open_pb          # noqa: E402
from surface import s_vdw                             # noqa: E402

NEW = ROOT / "relax_new"
sites = json.load(open(ROOT / "p6cal/sites.json")); surf = json.load(open(ROOT / "p6cal/surface.json"))
keys = sorted(p.stem for p in (NEW / "out/xyz").glob("*.xyz"))
for i, k in enumerate(keys):
    a = read(NEW / "xyz_in" / f"{k}.xyz"); el = np.array(["Br" if s == "Cl" else s for s in a.get_chemical_symbols()])
    sites[k] = [len(csbr_layer_sites(el, a.positions)), open_pb(el, a.positions)]
    b = read(NEW / "out/xyz" / f"{k}.xyz"); surf[k] = round(s_vdw(b.get_chemical_symbols(), b.positions), 1)
    if i % 100 == 0:
        print(i, k, len(a), sites[k], surf[k], flush=True)
json.dump(sites, open(ROOT / "p6new/sites.json", "w")); json.dump(surf, open(ROOT / "p6new/surface.json", "w"))
print(len(keys), "new structures;", len(sites), "sites,", len(surf), "surfaces")
