"""Build every cut of enum_cuts_pvk.py with QD_builder (library CsPbBr3 preset, positive-q-mode remove), plane
distances given directly: a carving family at its largest atom projection + 0.3 A, a family that carves nothing far out.
Writes rows.jsonl (formula, m = N_Pb, k = N_Cs - N_Pb, charge, Pb coordination) and the built xyz files.
python build_cuts.py cuts.json outdir"""
import json
import sys
import tempfile
from pathlib import Path

import numpy as np

from builder.scripts.generate_library import _build

QDB = Path("/Users/ivaninfante/Documents/University/escience/QD_builder")
CIF = str(QDB / "examples/library/cifs/CsPbBr3_cubic.cif")
PRESET = {"charges": {"Cs": 1, "Pb": 2, "Br": -1, "Cl": -1},
          "passivation": {"ligand": "Cl", "surf_tol": 2.0, "prepass_mode": "role-aware",
                          "prepass_min_cn_terrace": 3, "prepass_min_cn_edge": 2, "prepass_min_cn_vertex": 1},
          "symmetry": {"proper_rotations_only": True}}
MARGIN, FAR = 0.3, 6.0
FAM = ["100", "110", "111"]
CHG = {"Cs": 1, "Pb": 2, "Br": -1, "Cl": -1}


def analyse(sym, pts):
    sym = np.array(sym)
    out = {e: int((sym == e).sum()) for e in ("Cs", "Pb", "Br", "Cl")}
    out["Q"] = int(sum(CHG.get(s, 0) for s in sym))
    out["m"], out["k"] = out["Pb"], out["Cs"] - out["Pb"]
    X = sym == "Br"
    X |= sym == "Cl"
    pb = np.flatnonzero(sym == "Pb")
    if len(pb) and X.any():
        d = np.linalg.norm(pts[pb][:, None] - pts[X][None], axis=2)
        cn = (d < 3.6).sum(1)
        out["PbCN"] = {str(c): int((cn == c).sum()) for c in sorted(set(cn.tolist()))}
    cs = np.flatnonzero(sym == "Cs")
    if len(cs) and X.any():
        d = np.linalg.norm(pts[cs][:, None] - pts[X][None], axis=2)
        cn = (d < 4.6).sum(1)
        out["CsCN"] = {str(c): int((cn == c).sum()) for c in sorted(set(cn.tolist()))}
    return out


def main(cuts, outdir):
    outdir = Path(outdir)
    (outdir / "xyz").mkdir(parents=True, exist_ok=True)
    rows = json.load(open(cuts))["rows"]
    tmp = Path(tempfile.mkdtemp(prefix="pvk_"))
    with open(outdir / "rows.jsonl", "w") as fh:
        for i, (c, e1, e2, e3, carve, npb, ncs, nbr, rmax) in enumerate(rows):
            e = [e1, e2, e3]
            fd = {f: round(e[j] + MARGIN if carve[j] else rmax + FAR, 4) for j, f in enumerate(FAM)}
            recipe = dict(PRESET, facet_distances=fd, construction_origin={"center_on_species": c})
            res = _build(CIF, recipe, "remove", tmp / f"b{i}")
            row = {"cut": i, "centre": c, "fd": fd, "carve": carve, "cut": [npb, ncs, nbr], "id": i}
            if res is None or "error" in res:
                row["status"] = str((res or {}).get("error"))[:200]
            else:
                sym, pts = list(res["symbols"]), np.asarray(res["pts"], float)
                row.update(status="ok", n=len(sym), **analyse(sym, pts))
                if sym:
                    name = f"{i:03d}_{c}_Cs{row['Cs']}Pb{row['Pb']}Br{row['Br']}" + (f"Cl{row['Cl']}" if row["Cl"] else "")
                    row["xyz"] = name + ".xyz"
                    (outdir / "xyz" / row["xyz"]).write_text(
                        f"{len(sym)}\n{name}\n" + "".join(f"{s} {x:.6f} {y:.6f} {z:.6f}\n" for s, (x, y, z) in zip(sym, pts)))
            fh.write(json.dumps(row) + "\n")
            print(i, c, row.get("status"), row.get("Cs"), row.get("Pb"), row.get("Br"), row.get("Cl"), "Q", row.get("Q"),
                  "PbCN", row.get("PbCN"), flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
