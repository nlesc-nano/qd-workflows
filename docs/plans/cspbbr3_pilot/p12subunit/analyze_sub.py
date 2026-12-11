"""Sub-unit profiles. For each unit and route: Omega after each sub-step relative to the closed parent, at the four
limits of the relaxed window (mu_CsBr + mu_PbBr2 = E(CsPbBr3 bulk)); hump = highest point above the parent; end of the
route vs the closed child (Cs arrangement); flags for a new Pb that left its site or lost Br.
python analyze_sub.py OUTDIR -> subunit_profiles.json, a summary by corner class"""
import json, sys, glob, collections, numpy as np
from pathlib import Path
O = Path(sys.argv[1]); W = json.load(open("/private/tmp/claude-501/s/678187491168/scratchpad/p10b/window.json"))
EB = W["E_per_fu"]["CsPbBr3"]; LIM = {k: v["mu_CsBr"] for k, v in W["limits"].items()}
rows = {}; picks = []
for f in glob.glob(str(O / "rows_*.jsonl")):
    for l in open(f): r = json.loads(l); rows[r["tag"]] = r
for f in glob.glob(str(O / "picks_*.jsonl")):
    for l in open(f): picks.append(json.loads(l))
units = json.load(open("units.json")); out = []
for u in units:
    base = f"{u['link']}{u['j']:02d}"; c = u["c"]; par, chi = rows.get(f"{base}_parent"), rows.get(f"{base}_child")
    if not par or not chi: continue
    rec = {"unit": base, "c": c, "routes": {}, "E_parent": par["E"], "E_child": chi["E"]}
    for route in ("P", "C"):
        P = sorted([p for p in picks if p["unit"] == base and p["route"] == route], key=lambda p: p["k"])
        if len(P) != 5 - c: continue
        r = {"labels": [p["label"] for p in P], "n_cand": [p["n_cand"] for p in P], "Omega": {}, "flags": []}
        for p in P:
            row = rows[f"{base}_{route}{p['k']}_{p['label']}_{p['pick']}"]
            if row.get("new_Pb_shift", 0) > 1.0: r["flags"].append(f"{p['label']}: new Pb moved {row['new_Pb_shift']:.1f} A")
            if not row.get("converged", True): r["flags"].append(f"{p['label']}: not converged")
        for lim, muC in LIM.items():
            muP = EB - muC; om = [0.0]; prev = par["E"]
            for p in P:
                e = p["E"]; om.append(om[-1] + e - prev - (muP if p["label"] == "PbBr2" else muC)); prev = e
            r["Omega"][lim] = [round(x, 4) for x in om]
        r["end_minus_child"] = round(P[-1]["E"] - chi["E"], 4)
        rec["routes"][route] = r
    out.append(rec)
json.dump(out, open("subunit_profiles.json", "w"))
print(f"units with results: {len(out)} of {len(units)}")
for lim in ("CsBr", "PbBr2"):
    print(f"\n== {lim}-rich limit: by corner class c (mean +- sd over units; eV)")
    for c in (1, 2, 3):
        U = [r for r in out if r["c"] == c and len(r["routes"]) == 2]
        if not U: continue
        f = lambda rt, fn: np.array([fn(np.array(r["routes"][rt]["Omega"][lim])) for r in U])  # noqa: E731
        unit = f("P", lambda o: o[-1]); hP = f("P", lambda o: o.max()); hC = f("C", lambda o: o.max())
        first = f("P", lambda o: o[1]); firstC = f("C", lambda o: o[1])
        print(f" c={c} n={len(U):2d}: unit {unit.mean():+.2f}+-{unit.std():.2f} | hump P {hP.mean():.2f}+-{hP.std():.2f}, C {hC.mean():.2f}+-{hC.std():.2f}"
              f" | first step P (PbBr2) {first.mean():+.2f}, C (CsBr) {firstC.mean():+.2f}")
        steps = np.array([np.diff(np.array(r["routes"]["P"]["Omega"][lim])) for r in U])
        print(f"        P sub-steps {U[0]['routes']['P']['labels']}: " + ", ".join(f"{v:+.2f}" for v in steps.mean(0)))
        stepsC = np.array([np.diff(np.array(r["routes"]["C"]["Omega"][lim])) for r in U])
        print(f"        C sub-steps {U[0]['routes']['C']['labels']}: " + ", ".join(f"{v:+.2f}" for v in stepsC.mean(0)))
em = [r["routes"][rt]["end_minus_child"] for r in out for rt in r["routes"]]
print("\nroute end minus closed child (Cs arrangement): mean %+.3f, min %+.3f, max %+.3f eV" % (np.mean(em), np.min(em), np.max(em)))
fl = [(r["unit"], rt, f) for r in out for rt in r["routes"] for f in r["routes"][rt]["flags"]]
print("flags:", len(fl), fl[:10])
