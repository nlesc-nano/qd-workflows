"""Cs-DOPA exchange pilot, builds (QD_builder from_xyz, phosphinate anion support on feat/phosphinate-anion).
For each reference dot of ref_built/ (P2 builds, X = Br; the builder's Cl placeholders become Br):
  1. ref/<key>.xyz: the reference state (Cl -> Br), and its builder surface metadata (roles per atom);
  2. exchange sites: terminal Br (one Pb within 3.5 A), grouped by builder role, facet families and host-Pb CN;
     up to NREP representatives per group, spread out (greedy farthest point);
  3. ex/<key>_b<idx>.xyz: the builder's X-type exchange of that one Br for Et2PO2- (CCP(=O)(O)CC, charge -1).
Writes prep.json (groups, representatives, multiplicities). python prep.py"""
import json
import os
import subprocess
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
QDB = Path("/Users/ivaninfante/Documents/University/escience/QD_builder")
SRC = QDB / ".claude/worktrees/phosphinate/src"
CIF = QDB / "examples/library/cifs/CsPbBr3_cubic.cif"
EXE = "/Users/ivaninfante/miniforge3/envs/qd_builder/bin/nc-builder"
NREP = 3
YAML = """charges: {{Cs: 1, Pb: 2, Br: -1, Cl: -1, I: -1}}
passivation: {{ligand: Cl, surf_tol: 2.6}}
facets:
  - {{hkl: "100", scope: family, gamma: 1.0}}
  - {{hkl: "110", scope: family, gamma: 1.0}}
  - {{hkl: "111", scope: family, gamma: 1.0}}
post_treatment:
  ligand_exchange:
    enabled: {en}
    seed: 7
    passes:
      - replace: I
        charge: -1
        smiles: "CCP(=O)(O)CC"
        target_count: 1
"""


def read_xyz(f):
    L = Path(f).read_text().splitlines(); n = int(L[0])
    return [l.split()[0] for l in L[2:2 + n]], [l.split(None, 1)[1] for l in L[2:2 + n]]


def write_xyz(f, el, rest, title):
    Path(f).write_text(f"{len(el)}\n{title}\n" + "".join(f"{e} {r}\n" for e, r in zip(el, rest)))


def builder(inp, out, en):
    y = HERE / "work" / (Path(out).stem + ".yaml")
    y.write_text(YAML.format(en="true" if en else "false"))
    env = dict(os.environ, PYTHONPATH=str(SRC))
    r = subprocess.run([EXE, str(CIF), str(y), "--from-xyz", str(inp), "-o", str(out)], env=env,
                       capture_output=True, text=True)
    if r.returncode:
        raise RuntimeError(r.stderr[-800:])
    return r.stdout


for d in ("ref", "ex", "work"):
    (HERE / d).mkdir(exist_ok=True)
rows = []
for f in sorted((HERE / "ref_built").glob("*.xyz")):
    key = f.stem
    el, rest = read_xyz(f)
    el = ["Br" if e == "Cl" else e for e in el]
    write_xyz(HERE / "ref" / f"{key}.xyz", el, rest, f"{key} reference X=Br")
    builder(HERE / "ref" / f"{key}.xyz", HERE / "work" / f"{key}_meta.xyz", False)
    meta = json.load(open(HERE / "work" / f"{key}_meta_metadata.json"))
    qa = {q["atom_index_0based"]: q for q in meta["qd_atoms"]}
    x = np.array([[float(v) for v in r.split()[:3]] for r in rest]); el = np.array(el)
    pbt = cKDTree(x[el == "Pb"]); pb_idx = np.flatnonzero(el == "Pb")
    pbcn = {int(i): len(cKDTree(x[el == "Br"]).query_ball_point(x[i], 3.5)) for i in pb_idx}
    groups = {}
    for i in np.flatnonzero(el == "Br"):
        nb = pbt.query_ball_point(x[i], 3.5)
        if len(nb) != 1:
            continue
        q = qa.get(int(i), {})
        g = (q.get("role", "?"), "+".join(sorted(set(q.get("facet_families") or []))) or "-", pbcn[int(pb_idx[nb[0]])])
        groups.setdefault(g, []).append(int(i))
    sites = []
    for g, mem in sorted(groups.items()):
        P = x[mem]; c = x[el == "Pb"].mean(0)
        pick = [int(np.argmax(np.linalg.norm(P - c, axis=1)))]
        while len(pick) < min(NREP, len(mem)):
            dmin = np.min(np.linalg.norm(P[:, None] - P[pick][None], axis=2), axis=1)
            pick.append(int(np.argmax(dmin)))
        reps = [mem[j] for j in pick]
        for i in reps:
            e2 = list(el); e2[i] = "I"
            inp = HERE / "work" / f"{key}_b{i}_in.xyz"
            write_xyz(inp, e2, rest, f"{key} site {i}")
            out = HERE / "ex" / f"{key}_b{i}.xyz"
            log = builder(inp, out, True)
            if "Exchanged 1 native" not in log:
                raise RuntimeError(f"{key} site {i}: no exchange\n{log[-600:]}")
        sites.append({"role": g[0], "facets": g[1], "pb_cn": g[2], "n_sites": len(mem), "reps": reps})
    row = {"key": key, "Cs": int((el == "Cs").sum()), "Pb": int((el == "Pb").sum()), "Br": int((el == "Br").sum()),
           "n_terminal": sum(len(v) for v in groups.values()), "groups": sites}
    rows.append(row)
    print(key, f"Cs{row['Cs']}Pb{row['Pb']}Br{row['Br']}", "terminal", row["n_terminal"],
          [(s["role"], s["facets"], s["pb_cn"], s["n_sites"]) for s in sites], flush=True)
json.dump(rows, open(HERE / "prep.json", "w"), indent=1)
print("exchanged structures:", sum(len(s["reps"]) for r in rows for s in r["groups"]))
