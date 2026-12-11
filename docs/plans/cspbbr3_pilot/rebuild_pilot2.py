"""Pilot inputs, second round: the same recipes as pilot/in, built with the QD_builder that orders A-site removal by
role (vertex, edge, facet) with 3D spacing and drops Pb with fewer than 3 halides (prepass_min_cn_by_species
{Pb: [3, 3, 3]}). k moves use z_type_target (role order), not the old z_type_displacement. Duplicates (two cuts that
end as the same dot) are kept once.
PYTHONPATH=<QD_builder src> python rebuild_pilot2.py  -> pilot2/in/*.xyz, pilot2/manifest.json"""
import contextlib, copy, hashlib, io, json, os, subprocess, sys, tempfile
from pathlib import Path

import numpy as np
import yaml

from build_cuts import CIF, PRESET
from builder.scripts.generate_library import _build

HERE = Path(__file__).resolve().parent
OUT = HERE / "pilot2"
(OUT / "in").mkdir(parents=True, exist_ok=True)
(OUT / "build").mkdir(exist_ok=True)
P2 = copy.deepcopy(PRESET)
P2["passivation"]["prepass_min_cn_by_species"] = {"Pb": [3, 3, 3]}
TOPO = {"enabled": True, "passes": [{"target": "cation", "target_symbol": "Pb", "smiles": "CCP(=O)(CC)CC",
                                     "ratio": 1.0, "distribution": "uniform"}]}
CHG = {"Cs": 1, "Pb": 2, "Br": -1, "Cl": -1}


def describe(sym, X):
    s = np.array(sym)
    core = np.isin(s, ["Cs", "Pb", "Br", "Cl"])
    hal = (s == "Br") | (s == "Cl")
    pb = X[s == "Pb"]
    cn = (np.linalg.norm(pb[:, None] - X[hal][None], axis=2) < 3.6).sum(1)
    c = X[core].mean(0)
    fp = hashlib.md5(json.dumps([sorted(s[core].tolist()),
                                 np.round(np.sort(np.linalg.norm(X[core] - c, axis=1)), 2).tolist()]).encode()).hexdigest()[:10]
    return dict(natoms=len(s), Cs=int((s == "Cs").sum()), Pb=len(pb), Br=int((s == "Br").sum()), Cl=int((s == "Cl").sum()),
                m=len(pb), k=int((s == "Cs").sum()) - len(pb), Q=int(sum(CHG.get(e, 0) for e in s)),
                PbCN={str(k): int((cn == k).sum()) for k in sorted(set(cn.tolist()))}, fp=fp)


def lib(rec):
    with contextlib.redirect_stdout(io.StringIO()):
        res = _build(CIF, rec, "remove", Path(tempfile.mkdtemp()) / "b")
    if res is None or "error" in res or not len(res["symbols"]):
        return None
    return list(res["symbols"]), np.asarray(res["pts"], float)


def cli(name, rec):
    y = OUT / "build" / f"{name}.yaml"
    y.write_text(yaml.safe_dump(rec, default_flow_style=None))
    xyz = OUT / "build" / f"{name}.xyz"
    r = subprocess.run([sys.executable, "-c", "import sys; from builder.main import main; sys.exit(main())",
                        CIF, str(y), "-o", str(xyz), "--positive-q-mode", "remove"],
                       capture_output=True, text=True, env=dict(os.environ))
    (OUT / "build" / f"{name}.log").write_text(r.stdout + r.stderr)
    if not xyz.exists():
        return None
    from ase.io import read
    a = read(xyz)
    return a.get_chemical_symbols(), a.positions


def rec_cut(fd, centre, **post):
    r = dict(copy.deepcopy(P2), facet_distances=fd, construction_origin={"center_on_species": centre})
    if post:
        r["post_treatment"] = post
    return r


jobs = []  # (label prefix, old name, recipe, via)
old = json.load(open(HERE / "pilot/manifest.json"))
rows = {r["xyz"]: r for r in map(json.loads, open(HERE / "out/build/rows.jsonl")) if r.get("xyz")}
lad = {f"lad100_{r['centre']}{r['level']}": r for r in json.load(open(HERE / "out/ladder/ladder100.json"))}
for name, v in old.items():
    src = Path(v["src"]).name
    if name.startswith("cut_"):
        r = rows[src]
        jobs.append(("cut", name, rec_cut(r["fd"], r["centre"]), "lib"))
    elif name.startswith("lad_"):
        r = lad["_".join(src.split("_")[:2])]
        jobs.append(("lad", name, rec_cut({"100": round(r["h"], 4)}, r["centre"]), "lib"))
one, cube = {"100": 3.274}, {"100": 9.223}
for k in (2, 1, 0, -1):   # the m = 1 row from Cs4PbBr6
    jobs.append(("row1", f"row1_m1_k{k}", rec_cut(one, "Pb", z_type_target={"target_total": k}), "lib"))
jobs.append(("kmove", "disp_m27_k0", rec_cut(cube, "Pb", z_type_target={"target_total": 0}), "lib"))
jobs.append(("kmove", "disp_m27_km13", rec_cut(cube, "Pb", z_type_target={"target_total": -13}), "lib"))
jobs.append(("L", "L_m1_k0", rec_cut(one, "Pb", z_type_target={"target_total": 0}, neutral_ligands=TOPO), "cli"))
jobs.append(("L", "L_m1_km1", rec_cut(one, "Pb", z_type_target={"target_total": -1}, neutral_ligands=TOPO), "cli"))
jobs.append(("L", "L_m23_km15", rec_cut({"100": 6.249}, "Pb", neutral_ligands=TOPO), "cli"))
jobs.append(("L", "L_m27_k0", rec_cut(cube, "Pb", z_type_target={"target_total": 0}, neutral_ligands=TOPO), "cli"))

man, seen = {}, {}
for prefix, oldname, rec, via in jobs:
    got = cli(oldname, rec) if via == "cli" else lib(rec)
    if got is None:
        print(f"{oldname:14s} -> nothing built"); continue
    sym, X = got
    d = describe(sym, X)
    if d["Pb"] == 0:
        print(f"{oldname:14s} -> no Pb left"); continue
    key = (prefix == "L", d["fp"])
    if key in seen:
        man[seen[key]]["also"].append(oldname)
        print(f"{oldname:14s} -> same dot as {seen[key]}"); continue
    kk = str(d["k"]).replace("-", "m") if prefix == "L" else str(d["k"])
    name = f"{prefix}_m{d['m']}_k{kk}"
    n = 2
    while name in man:
        name = f"{prefix}_m{d['m']}_k{kk}_{chr(96 + n)}"; n += 1
    seen[key] = name
    (OUT / "in" / f"{name}.xyz").write_text(
        f"{len(sym)}\n{name}\n" + "".join(f"{s} {x:.6f} {y:.6f} {z:.6f}\n" for s, (x, y, z) in zip(sym, X)))
    man[name] = dict(d, old=oldname, also=[], recipe=rec)
    print(f"{oldname:14s} -> {name:16s} atoms {d['natoms']:4d} Cl {d['Cl']:2d} Q {d['Q']} PbCN {d['PbCN']}", flush=True)
json.dump(man, open(OUT / "manifest.json", "w"), indent=1)
print(len(man), "structures")
