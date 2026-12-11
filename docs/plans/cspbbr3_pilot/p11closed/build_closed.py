"""Build closed states with QD_builder's closed-octahedra option (explicit Pb set, A to neutrality).
python build_closed.py NET.json OUTDIR PART(i/n) -> OUTDIR/xyz/s<id>.xyz, OUTDIR/rows_<i>.jsonl
Needs PYTHONPATH with QD_builder src (37e89b7) and scan_pvk.py (PRESET, CIF, structure_key, analyse) with QDB set."""
import json, sys, time, tempfile, numpy as np
from pathlib import Path
import builder.scripts.generate_library as GL
import scan_pvk as SP
HG = 5.94863082 / 2
net = json.load(open(sys.argv[1])); out = Path(sys.argv[2]); (out / "xyz").mkdir(parents=True, exist_ok=True)
i, n = map(int, sys.argv[3].split("/"))
main = GL.builder_main; R = {}
GL.builder_main = lambda argv: main(list(argv) + ["-r", f"{R['r']:.6f}"])
tmp = Path(tempfile.mkdtemp(prefix="closed_"))
rows = out / f"rows_{i}.jsonl"; done = {json.loads(l)["id"] for l in open(rows)} if rows.exists() else set()
for s in net["states"][i::n]:
    if s["id"] in done: continue
    t0 = time.time(); P = np.array(s["P"], float) * HG; P -= P.mean(0)
    R["r"] = float(np.linalg.norm(P, axis=1).max() + 2 * HG)
    pas = dict(SP.PRESET.get("passivation", {})); pas["closed_octahedra"] = {"b_sites": P.round(6).tolist()}
    recipe = dict(SP.PRESET, passivation=pas, facets=[{"hkl": "100", "gamma": 1.0, "scope": "family"}], construction_origin={"center_on_species": "Pb"})
    row = {"id": s["id"], "m": s["m"], "Cs_expected": s["Cs"], "Br_expected": s["Br"]}
    try:
        res = GL._build(SP.CIF, recipe, "remove", tmp / f"s{s['id']}")
        if res is None or "error" in res: row["status"] = str((res or {}).get("error"))[:300]
        else:
            sym, pts = list(res["symbols"]), np.asarray(res["pts"], float)
            cnt = {e: sym.count(e) for e in ("Cs", "Pb", "Br", "Cl")}
            row.update(status="ok", n_atoms=len(sym), **cnt, key=SP.structure_key(sym, pts),
                       ok=bool(cnt["Pb"] == s["m"] and cnt["Cs"] == s["Cs"] and cnt["Br"] + cnt["Cl"] == s["Br"]))
            (out / "xyz" / f"s{s['id']:05d}.xyz").write_text(f"{len(sym)}\nclosed state {s['id']} Cs{cnt['Cs']}Pb{cnt['Pb']}Br{cnt['Br']+cnt['Cl']} key {row['key']}\n"
                                                         + "".join(f"{e} {x:.6f} {y:.6f} {z:.6f}\n" for e, (x, y, z) in zip(sym, pts)))
    except Exception as exc:
        row["status"] = f"exception: {type(exc).__name__}: {exc}"[:300]
    row["sec"] = round(time.time() - t0, 2)
    with open(rows, "a") as f: f.write(json.dumps(row) + "\n")
