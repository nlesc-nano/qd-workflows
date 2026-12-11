"""Ligand states of the calibration set, built on the as-built structures (QD_builder from_xyz, phosphinate branch).
For each calibration state (calset.json):
  ref/<key>.xyz   the as-built structure, Cl placeholders -> Br (atom order as in the map relaxation);
  TOPO (Et3PO, L-type): the builder's neutral_ligands pass fills every open Pb site (ratio 1, uniform); each placed
      ligand is then taken alone: lig/<key>_L<pb>.xyz = ref + that one Et3PO (23 atoms appended). Sites are grouped by
      the host Pb's builder role, facet families and Br count; up to NREP representatives per group, spread out;
  Cs-DOPA (X-type exchange, Et2PO2- for one Br; dot + CsX -> dot(X) + CsBr): terminal Br (one Pb within 3.5 A)
      grouped by builder role, facet families and host-Pb Br count, as in ../p3x/prep.py; the builder's ligand
      exchange of that Br; the output is reordered to ref order (minus the Br) + the 17 ligand atoms.
Each ligand state records core_idx (index in ref of each atom, -1 for ligand atoms), so the relaxation can reuse the
reference's rattle. python build_lig.py -> lig/*.xyz, lig.json"""
import json, os, subprocess
from collections import Counter
from pathlib import Path

import numpy as np
from ase import Atoms
from ase.io import read, write
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
QDB = Path("/Users/ivaninfante/Documents/University/escience/QD_builder")
SRC = QDB / ".claude/worktrees/phosphinate/src"
CIF = QDB / "examples/library/cifs/CsPbBr3_cubic.cif"
EXE = "/Users/ivaninfante/miniforge3/envs/qd_builder/bin/nc-builder"
NREP = 2
HEAD = """charges: {Cs: 1, Pb: 2, Br: -1, Cl: -1, I: -1}
passivation: {ligand: Cl, surf_tol: 2.6}
facets:
  - {hkl: "100", scope: family, gamma: 1.0}
  - {hkl: "110", scope: family, gamma: 1.0}
  - {hkl: "111", scope: family, gamma: 1.0}
post_treatment:
"""
TOPO = HEAD + """  neutral_ligands:
    enabled: true
    passes:
    - {target: cation, target_symbol: Pb, smiles: CCP(=O)(CC)CC, ratio: 1.0, distribution: uniform}
"""
DOPA = HEAD + """  ligand_exchange:
    enabled: true
    seed: 7
    passes:
      - replace: I
        charge: -1
        smiles: "CCP(=O)(O)CC"
        target_count: 1
"""


def builder(yaml, inp, out):
    y = HERE / "work" / (Path(out).stem + ".yaml"); y.write_text(yaml)
    r = subprocess.run([EXE, str(CIF), str(y), "--from-xyz", str(inp), "-o", str(out)],
                       env=dict(os.environ, PYTHONPATH=str(SRC)), capture_output=True, text=True)
    if r.returncode:
        raise RuntimeError(r.stderr[-800:])
    return r.stdout


def spread(P, n):
    """Up to n points far apart (greedy farthest point, starting from the outermost)."""
    c = P.mean(0); pick = [int(np.argmax(np.linalg.norm(P - c, axis=1)))]
    while len(pick) < min(n, len(P)):
        d = np.min(np.linalg.norm(P[:, None] - P[pick][None], axis=2), axis=1); pick.append(int(np.argmax(d)))
    return pick


def fam(q):
    return "+".join(sorted(set(q.get("facet_families") or []))) or "-"


def main():
    for d in ("ref", "lig", "work"):
        (HERE / d).mkdir(exist_ok=True)
    C = json.load(open(HERE / "calset.json"))
    rows = []
    for s in C:
        key = s["key"]
        src = ROOT / ("p4relax" if s["kind"] == "dot" else "p4relax_steps") / "xyz_in" / f"{key}.xyz"
        a = read(src); a.set_chemical_symbols(["Br" if e == "Cl" else e for e in a.get_chemical_symbols()])
        a.info = {}; write(HERE / "ref" / f"{key}.xyz", a)
        el = np.array(a.get_chemical_symbols()); x = a.positions; N = len(a)
        ipb = np.flatnonzero(el == "Pb"); ibr = np.flatnonzero(el == "Br")
        tbr = cKDTree(x[ibr]); tpb = cKDTree(x[ipb])
        brcn = {int(i): len(tbr.query_ball_point(x[i], 3.5)) for i in ipb}
        # TOPO: all open Pb sites filled by the builder, then one ligand at a time
        out = HERE / "work" / f"{key}_topo.xyz"
        log = builder(TOPO, HERE / "ref" / f"{key}.xyz", out)
        b = read(out); meta = json.load(open(HERE / "work" / f"{key}_topo_metadata.json"))
        assert np.abs(b.positions[:N] - x).max() < 1e-4
        qa = {q["atom_index_0based"]: q for q in meta["qd_atoms"]}
        elig = [l for l in log.splitlines() if "eligible atoms" in l]
        groups = {}
        for L in meta["ligands"]:
            h = L["host_atom_indices_0based"][0]; q = qa[h]
            groups.setdefault((q.get("role", "?"), fam(q), brcn[h]), []).append(L)
        tsites = []
        for g, mem in sorted(groups.items()):
            reps = [mem[j] for j in spread(x[[L["host_atom_indices_0based"][0] for L in mem]], NREP)]
            for L in reps:
                h = L["host_atom_indices_0based"][0]; li = L["atom_indices_0based"]
                c = a + b[li]
                dmin = float(np.min(np.linalg.norm(c.positions[N:, None] - np.delete(x, h, 0)[None], axis=2)))
                name = f"{key}_L{h}"
                write(HERE / "lig" / f"{name}.xyz", c)
                rows.append({"name": name, "key": key, "kind": "TOPO", "site": h, "role": g[0], "facets": g[1], "pb_br": g[2],
                             "n_group": len(mem), "natoms": len(c), "core_idx": list(range(N)) + [-1] * len(li),
                             "dmin_core": round(dmin, 2)})
            tsites.append((g, len(mem)))
        # Cs-DOPA: terminal Br
        dg = {}
        for i in ibr:
            nb = tpb.query_ball_point(x[i], 3.5)
            if len(nb) != 1:
                continue
            q = qa.get(int(i), {})
            dg.setdefault((q.get("role", "?"), fam(q), brcn[int(ipb[nb[0]])]), []).append(int(i))
        refused = []
        for g, mem in sorted(dg.items()):
            got = 0
            for j in spread(x[mem], len(mem)):          # all members, far-apart first; keep the first NREP the builder takes
                if got == NREP:
                    break
                i = mem[j]
                e2 = el.copy(); e2[i] = "I"
                inp = HERE / "work" / f"{key}_X{i}_in.xyz"; write(inp, Atoms(list(e2), positions=x))
                o = HERE / "work" / f"{key}_X{i}.xyz"
                lg = builder(DOPA, inp, o)
                if "Exchanged 1 native" not in lg:
                    refused.append(i); continue
                got += 1
                e = read(o); es = np.array(e.get_chemical_symbols())
                core = np.flatnonzero(np.isin(es, ["Cs", "Pb", "Br"])); lig = np.flatnonzero(~np.isin(es, ["Cs", "Pb", "Br"]))
                keep = np.delete(np.arange(N), i)
                t = cKDTree(e.positions[core]); dd, jj = t.query(x[keep])
                assert dd.max() < 1e-3 and len(core) == N - 1, (key, i, dd.max(), len(core))
                c = Atoms(list(el[keep]) + list(es[lig]), positions=np.vstack([e.positions[core][jj], e.positions[lig]]))
                name = f"{key}_X{i}"
                write(HERE / "lig" / f"{name}.xyz", c)
                rows.append({"name": name, "key": key, "kind": "DOPA", "site": i, "role": g[0], "facets": g[1], "pb_br": g[2],
                             "n_group": len(mem), "natoms": len(c), "core_idx": keep.tolist() + [-1] * len(lig)})
        nt = sum(1 for r in rows if r["key"] == key and r["kind"] == "TOPO"); nx = sum(1 for r in rows if r["key"] == key and r["kind"] == "DOPA")
        print(key, s["kind"], N, "TOPO placed", len(meta["ligands"]), elig[-1].strip() if elig else "", "groups", len(groups), "built", nt,
              "| terminal Br", sum(len(v) for v in dg.values()), "groups", len(dg), "built", nx, "refused", len(refused), flush=True)
    json.dump(rows, open(HERE / "lig.json", "w"))
    print("TOPO", sum(r["kind"] == "TOPO" for r in rows), "DOPA", sum(r["kind"] == "DOPA" for r in rows),
          "atoms", sum(r["natoms"] for r in rows))


if __name__ == "__main__":
    main()
