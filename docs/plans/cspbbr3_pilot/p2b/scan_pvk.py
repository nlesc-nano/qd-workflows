"""P2 dense Wulff scan of CsPbBr3: build every cut of enum_cuts_pvk.py with QD_builder, the library CsPbBr3 preset
(examples/library/cspbbr3_cubic.yaml: role-aware prepass, Pb 3/3/3, positive-q-mode remove), plane distances given
directly: a carving family at its largest atom projection + 0.3 A, a family that carves nothing far out.
Per build: composition (m = N_Pb, k = N_Cs - N_Pb, placeholder halides), charge, Pb/Cs coordination and a structure
key (positions on the a/2 grid, canonical over the 48 Oh operations and lattice translations), as the CdSe dense scan.
python scan_pvk.py cuts.json outdir nproc [i/n]      (QDB = QD_builder checkout, its src on PYTHONPATH)"""
import hashlib
import itertools
import json
import os
import subprocess
import sys
import tempfile
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import yaml

QDB = Path(os.environ.get("QDB", "/Users/ivaninfante/Documents/University/escience/QD_builder"))
CIF = str(QDB / "examples/library/cifs/CsPbBr3_cubic.cif")
LIB = yaml.safe_load(open(QDB / "examples/library/cspbbr3_cubic.yaml"))
PRESET = {k: v for k, v in LIB["preset"].items() if k != "facets"}
MARGIN, FAR = 0.3, 6.0
FAM = ["100", "110", "111"]
CHG = {"Cs": 1, "Pb": 2, "Br": -1, "Cl": -1}
A = 5.94863082
H = A / 2
OH = [np.array(P) * np.array(s)[:, None]
      for P in (np.eye(3, dtype=int)[list(p)] for p in itertools.permutations(range(3)))
      for s in itertools.product((1, -1), repeat=3)]


def structure_key(sym, pts):
    """Identity of a dot cut from this crystal: coordinates in units of a/2 (any Pb as origin), canonical over the
    Oh operations and lattice translations (the smallest Pb moved to the origin)."""
    sym = list(sym)
    if "Pb" not in sym:
        return None
    X = (np.asarray(pts, float) - np.asarray(pts, float)[sym.index("Pb")]) / H
    is_pb = np.array([s == "Pb" for s in sym])
    best = None
    for M in OH:
        Y = X @ M.T
        pb = np.rint(Y[is_pb]).astype(int)
        t = pb[np.lexsort(pb.T[::-1])[0]]
        Z = np.rint((Y - t) * 100).astype(int)
        rep = ";".join(sorted(f"{s}{z[0]},{z[1]},{z[2]}" for s, z in zip(sym, Z)))
        if best is None or rep < best:
            best = rep
    return hashlib.sha1(best.encode()).hexdigest()[:16]


def analyse(sym, pts):
    sym = np.array(sym)
    out = {e: int((sym == e).sum()) for e in ("Cs", "Pb", "Br", "Cl")}
    out["Q"] = int(sum(CHG.get(s, 0) for s in sym))
    out["m"], out["k"] = out["Pb"], out["Cs"] - out["Pb"]
    X = (sym == "Br") | (sym == "Cl")
    for el, cut in (("Pb", 3.6), ("Cs", 4.6)):
        idx = np.flatnonzero(sym == el)
        if len(idx) and X.any():
            cn = (np.linalg.norm(pts[idx][:, None] - pts[X][None], axis=2) < cut).sum(1)
            out[el + "CN"] = {str(c): int((cn == c).sum()) for c in sorted(set(cn.tolist()))}
    out["d_nm"] = round(float(np.ptp(pts, axis=0).max()) / 10, 2) if len(pts) else 0.0
    return out


def tasks_of(path):
    out = []
    for i, (c, e1, e2, e3, carve, npb, ncs, nbr, rmax) in enumerate(json.load(open(path))["rows"]):
        e = [e1, e2, e3]
        # a cut where no family carves alone (all three planes meet the same atoms) keeps every plane: with all
        # three far out the builder would cut a much larger dot than the enumerated one
        cv = carve if any(carve) else [1, 1, 1]
        fd = {f: round(e[j] + MARGIN if cv[j] else rmax + FAR, 4) for j, f in enumerate(FAM)}
        out.append({"cut": i, "centre": c, "fd": fd, "carve": carve, "cut_comp": [npb, ncs, nbr]})
    return out


def work(task):
    from builder.scripts.generate_library import _build
    t0 = time.time()
    row = dict(task)
    try:
        recipe = dict(PRESET, facet_distances=task["fd"], construction_origin={"center_on_species": task["centre"]})
        row["recipe"] = recipe
        res = _build(CIF, recipe, "remove", _TMP / f"b{task['cut']}")
        if res is None or "error" in res:
            row["status"] = str((res or {}).get("error"))[:200]
        else:
            sym, pts = list(res["symbols"]), np.asarray(res["pts"], float)
            row.update(status="ok", n_atoms=len(sym), **analyse(sym, pts))
            row["key"] = structure_key(sym, pts)
            if row["key"]:
                f = _XYZ / f"{row['key']}.xyz"
                if not f.exists():
                    name = f"m{row['m']}_k{row['k']} Cs{row['Cs']}Pb{row['Pb']}Br{row['Br']}Cl{row['Cl']} cut {task['cut']}"
                    f.write_text(f"{len(sym)}\n{name}\n" + "".join(f"{s} {x:.6f} {y:.6f} {z:.6f}\n" for s, (x, y, z) in zip(sym, pts)))
    except Exception as exc:
        row["status"] = f"exception: {type(exc).__name__}: {exc}"[:300]
    row["sec"] = round(time.time() - t0, 2)
    return row


def init(xyz):
    global _TMP, _XYZ
    _TMP, _XYZ = Path(tempfile.mkdtemp(prefix="pvkscan_")), Path(xyz)


if __name__ == "__main__":
    cuts, out, nproc = sys.argv[1], Path(sys.argv[2]), int(sys.argv[3])
    i, n = map(int, (sys.argv[4] if len(sys.argv) > 4 else "0/1").split("/"))
    (out / "xyz").mkdir(parents=True, exist_ok=True)
    rev = os.environ.get("QDB_REV") or subprocess.run(["git", "-C", str(QDB), "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip()
    dirty = "" if os.environ.get("QDB_REV") else subprocess.run(["git", "-C", str(QDB), "status", "--porcelain", "src", "examples/library"], capture_output=True, text=True).stdout.strip()
    (out / "builder.json").write_text(json.dumps({"qd_builder": rev, "src_dirty": bool(dirty), "preset": PRESET, "cif": CIF}, indent=1))
    tasks = tasks_of(cuts)
    rows_f = out / f"rows_{i}of{n}.jsonl"
    done = {json.loads(l)["cut"] for l in rows_f.read_text().splitlines()} if rows_f.exists() else set()
    todo = sorted((t for t in tasks[i::n] if t["cut"] not in done), key=lambda t: -t["cut_comp"][0])
    print(f"QD_builder {rev}{' (dirty)' if dirty else ''}; {len(tasks)} cuts, {len(todo)} to do, np={nproc}", flush=True)
    t0 = time.time()
    with open(rows_f, "a") as fh, Pool(nproc, initializer=init, initargs=(str(out / "xyz"),), maxtasksperchild=50) as pool:
        for k, row in enumerate(pool.imap_unordered(work, todo, chunksize=1), 1):
            fh.write(json.dumps(row) + "\n")
            if k % 200 == 0:
                fh.flush()
                print(f"{k}/{len(todo)} {time.time() - t0:.0f} s", flush=True)
    print(f"done {len(todo)} in {time.time() - t0:.0f} s", flush=True)
