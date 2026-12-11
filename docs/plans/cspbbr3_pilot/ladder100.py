"""{100} plane ladder: cubes with the {100} planes on successive lattice levels (a/2 apart), on the Pb and Cs centres.
Each level step adds one layer per face, alternating PbBr2 and CsBr. Built with QD_builder, positive-q-mode remove.
python ladder100.py outdir"""
import json
import sys
import tempfile
from pathlib import Path

import numpy as np

from build_cuts import CIF, PRESET, analyse
from builder.scripts.generate_library import _build

A = 5.94863082
out = Path(sys.argv[1])
(out / "xyz").mkdir(parents=True, exist_ok=True)
tmp = Path(tempfile.mkdtemp(prefix="lad_"))
rows = []
for c in ("Pb", "Cs"):
    for j in range(1, 9):
        h = j * A / 2 + 0.3
        rec = dict(PRESET, facet_distances={"100": round(h, 4)}, construction_origin={"center_on_species": c})
        res = _build(CIF, rec, "remove", tmp / f"{c}{j}")
        row = {"centre": c, "level": j, "h": round(h, 3)}
        if res is None or "error" in res:
            row["status"] = str((res or {}).get("error"))[:200]
        else:
            sym, pts = list(res["symbols"]), np.asarray(res["pts"], float)
            row.update(status="ok", **analyse(sym, pts))
            # outer layer: which species sit on the outermost {100} level
            mx = np.abs(pts).max(1)
            outer = [s for s, v in zip(sym, mx) if v > mx.max() - 0.5]
            row["outer"] = {e: outer.count(e) for e in sorted(set(outer))}
            name = f"lad100_{c}{j}_Cs{row['Cs']}Pb{row['Pb']}Br{row['Br'] + row['Cl']}"
            (out / "xyz" / f"{name}.xyz").write_text(
                f"{len(sym)}\n{name}\n" + "".join(f"{s} {x:.6f} {y:.6f} {z:.6f}\n" for s, (x, y, z) in zip(sym, pts)))
        rows.append(row)
        print(c, j, row.get("status"), "Cs", row.get("Cs"), "Pb", row.get("Pb"), "X", (row.get("Br") or 0) + (row.get("Cl") or 0),
              "Q", row.get("Q"), "m,k", row.get("m"), row.get("k"), "outer", row.get("outer"), "PbCN", row.get("PbCN"), flush=True)
json.dump(rows, open(out / "ladder100.json", "w"), indent=1)
