"""Read-only: pool coverages at the Akkerman 2022 SI conditions (Tables S1, S2), using p6cal's Pool. Writes nothing in p6cal."""
import sys, json
sys.dont_write_bytecode = True
P6 = "/Users/ivaninfante/Documents/University/escience/qd-workflows/.claude/worktrees/cspbbr3-pilot/docs/plans/cspbbr3_pilot/p6cal"
sys.path.insert(0, P6)
import numpy as np
from shell import Pool, HERE
PB, CS, TOPO = 0.04, 0.02, 0.2           # stock concentrations, M; PbBr2 stock carries TOPO 0.2 M (1:5)
rows = [  # label, hexane mL, PbBr2-TOPO uL, Cs uL, extra TOPO uL, size nm
 ("Fig 1c", 6, 80, 40, 160, 6.2), ("Dilution 483 uM", 6, 320, 160, 320, 8.2), ("Dilution 256 uM", 6, 160, 80, 160, 6.1),
 ("Dilution 132 uM", 6, 80, 40, 80, 4.4), ("Dilution 34 uM", 6, 40, 20, 40, 3.4),
 ("TOPO 1:20", 6, 80, 40, 240, 8.7), ("TOPO 1:15", 6, 80, 40, 160, 6.2), ("TOPO 1:10", 6, 80, 40, 80, 4.4), ("TOPO 1:5", 6, 80, 40, 0, 3.5),
 ("Conventional*", 0, 4000, 75, 0, 6.3), ("Dilution control", 6, 1280, 160, 160, 7.2), ("Dilution+TOPO control", 6, 40, 20, 160, 7.3),
 ("Fig 4b", 6, 160, 80, 320, 8.0),
 ("S1 0.5 mM", 6, 80, 40, 320, 4.4), ("S1 1 mM", 6, 160, 40, 320, 5.4), ("S1 2 mM", 6, 320, 40, 320, 7.0),
 ("S2 1:2", 4.2, 800, 800, 0, 7.0), ("S2 1:320", 10.4, 1600, 10, 0, 4.5), ("S3 Cs4PbBr6", 3, 20, 40, 20, None),
 ("S5 repeat", 5, 800, 50, 0, 4.2)]
P = Pool()
S = {r["key"]: r for r in json.load(open(HERE.parent / "p5map" / "page" / "data" / "states.json"))}
sites = json.load(open(HERE / "sites.json"))
out = []
print(f"g: X {P.g['X']:+.3f}  L {P.g['L']:+.3f}")
print("label                     V mL   Pb mM   Cs mM  TOPO mM  Pb:Cs  L:Pb  size | dmu_X  thX   dmu_L  thL  | dmu_CsBr dmu_PbBr2")
for lab, hx, pb, cs, L, d in rows:
    V = hx + (pb + cs + L) / 1000
    c = dict(pb=PB * pb / 1000 / V, cs=CS * cs / 1000 / V, L=TOPO * (pb + L) / 1000 / V)
    lam, conc, th, held, err, l4 = P.solve([c["cs"], c["pb"], c["cs"], c["L"]])
    dm = P.dmu(lam)
    mu = (lam[0] + lam[2], lam[1] + 2 * lam[2])
    g = {k: v for k, v in zip(P.names, P.G)}
    dmu = (mu[0] - g["CsBr"], mu[1] - g["PbBr2"])   # against the solvated 1 M monomer
    rec = dict(label=lab, V_mL=V, size=d, **{k + "_M": v for k, v in c.items()}, dmu_X=dm["X"], dmu_L=dm["L"], thX=th["X"], thL=th["L"], err=err,
               top={k: v for k, v in sorted(conc.items(), key=lambda kv: -kv[1])[:6]})
    out.append(rec)
    print(f"{lab:24s} {V:6.2f} {c['pb']*1e3:7.3f} {c['cs']*1e3:7.3f} {c['L']*1e3:8.2f} {c['pb']/c['cs']:6.1f} {c['L']/c['pb']:5.1f} {d or '-':>5} |"
          f" {dm['X']:+.3f} {th['X']:.2f}  {dm['L']:+.3f} {th['L']:.2f} | {dmu[0]:+.3f} {dmu[1]:+.3f}  res {err:.0e}")
# dots taking up Cs at the reference reaction (TOPO 1:10, 4.4 nm)
ref = [r for r in out if r["label"] == "TOPO 1:10"][0]
tot = [ref["cs_M"], ref["pb_M"], ref["cs_M"], ref["L_M"]]
cubes = sorted([r for r in S.values() if r["kind"] == "dot" and r.get("cube") and r["cs"] > r["pb"] and not r["flag"]], key=lambda r: r["pb"])
pick = [min(cubes, key=lambda r: abs(r["pb"] - p)) for p in (27, 125, 343)]
test = []
for r in pick:
    NX, NL = sites[r["key"]]; lam0 = None; row = []
    for f in (0.0, 0.3, 0.6, 0.9):
        cdot = f * tot[0] / r["cs"]
        lam, conc, th, held, err, lam0 = P.solve(tot, [(cdot, r["cs"], r["pb"], NX, NL)], lam0)
        row.append((f, th["X"], th["L"], held[2] / tot[2], held[3] / tot[3], err))
    test.append(dict(dot=f"Cs{r['cs']}Pb{r['pb']}Br{r['br']}", d=r.get("d"), NX=NX, NL=NL, rows=row))
    print(f"\n{test[-1]['dot']} d {r.get('d')} NX {NX} NL {NL}")
    for x in row: print("  Cs in dots %.0f%%  thX %.2f thL %.2f  X on dots %.2f  L on dots %.3f  res %.0e" % (x[0]*100, *x[1:]))
json.dump(dict(rows=out, test=test), open(__import__("os").path.join(__import__("os").path.dirname(__file__), "si_cov.json"), "w"), indent=1)
