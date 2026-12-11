"""Build every closed framework from its Wulff recipe (facet distances + centre + closed_octahedra: true) and check the
builder gives the enumerated Pb set. -> fwbuild/rows.jsonl, fwbuild/xyz/f<index>.xyz"""
import json, sys, time, tempfile, itertools, numpy as np
from pathlib import Path
import builder.scripts.generate_library as GL
import scan_pvk as SP
HG = 5.94863082 / 2; M = 0.3
fw = json.load(open("fw.json")); out = Path("fwbuild"); (out / "xyz").mkdir(parents=True, exist_ok=True)
tmp = Path(tempfile.mkdtemp(prefix="fw_"))
OPS = [np.array([[s[i] if p[i] == j else 0 for j in range(3)] for i in range(3)]) for p in itertools.permutations(range(3)) for s in itertools.product((1,-1), repeat=3)]
def canon(A):
    A = np.asarray(A); best = None
    for Mx in OPS:
        B = A @ Mx.T; B = B - B.min(0); t = B[np.lexsort(B.T[::-1])].tobytes()
        if best is None or t < best: best = t
    return best
with open(out / "rows.jsonl", "w") as fo:
    for i, f in enumerate(fw):
        t0 = time.time(); H1, H2, H3 = f["H"]
        fd = {"100": round(H1 * HG + M, 4), "110": round(H2 * HG / 2 ** .5 + M, 4), "111": round(H3 * HG / 3 ** .5 + M, 4)}
        pas = dict(SP.PRESET.get("passivation", {})); pas["closed_octahedra"] = True
        recipe = dict(SP.PRESET, passivation=pas, facet_distances=fd, construction_origin={"center_on_species": f["cen"]})
        row = {"index": i, "cen": f["cen"], "H": f["H"], "fd": fd, "m": f["m"]}
        try:
            res = GL._build(SP.CIF, recipe, "remove", tmp / f"f{i}")
            if res is None or "error" in res: row["status"] = str((res or {}).get("error"))[:300]
            else:
                sym, pts = list(res["symbols"]), np.asarray(res["pts"], float)
                a = SP.analyse(sym, pts); pb = pts[np.array(sym) == "Pb"]
                G = np.rint((pb - pb[0]) / HG).astype(int)
                same = len(G) == f["m"] and canon(G) == canon(f["P"])
                row.update(status="ok", n_atoms=len(sym), key=SP.structure_key(sym, pts), same_pb=bool(same),
                           **{k: a[k] for k in ("Cs", "Pb", "Br", "Cl", "d_nm")}, PbCN=a.get("PbCN"))
                (out / "xyz" / f"f{i:03d}.xyz").write_text(f"{len(sym)}\nframework {i} {f['cen']} H {f['H']}\n" + "".join(f"{e} {x:.6f} {y:.6f} {z:.6f}\n" for e, (x, y, z) in zip(sym, pts)))
        except Exception as exc:
            row["status"] = f"exception: {type(exc).__name__}: {exc}"[:300]
        row["sec"] = round(time.time() - t0, 2); fo.write(json.dumps(row) + "\n"); fo.flush()
