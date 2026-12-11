"""Anneal check of the unit intermediates (Ivan, 2026-12-09: relaxations only, no MD isomer search; a few anneals to
confirm what the relaxations give). The registered energies stay the relaxed ones; this only reports how far an anneal
moves them.
Sample, per Pb count 1..pb_max over the new (non-map) relaxed states:
  - the lowest relaxed energy, E minus a per-element reference fitted to all relaxed rows (only to rank states of
    different Cs/Br content within one Pb count),
  - the most open state (lowest builder score per Pb: fewest Pb-Br-Pb links, lowest coordination),
  - the median-score state.
Each gets the calibration anneal (../p6cal/cal.py): 20 ps Langevin at 400 K, 2 fs, every atom free, then the map's
relaxation protocol. Reports E_anneal - E_relax, Kabsch rms and the Pb-Pb corner links (Pb-Pb < 7 A with a Br bridge)
before and after.
python anneal_units.py MODEL -> out/anneal.jsonl, out/anneal/<key>.xyz"""
import json
import sys
import time
from pathlib import Path

import numpy as np
from ase import units
from ase.io import read, write
from ase.md.langevin import Langevin
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution, Stationary, ZeroRotation

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "p6cal"))
from hess import calculator, relax_map  # noqa: E402

T_ANNEAL, PS, DT = 400.0, 20.0, 2.0


def kabsch_rms(x, y):
    x = x - x.mean(0); y = y - y.mean(0)
    u, s, vt = np.linalg.svd(x.T @ y)
    d = np.sign(np.linalg.det(u @ vt))
    r = u @ np.diag([1, 1, d]) @ vt
    return float(np.sqrt(((x @ r - y) ** 2).sum(1).mean()))


def moved(a, b):
    """Per element: atoms moving > 1 A after Kabsch alignment, and the Pb Br-coordination histogram before/after."""
    x = a.positions - a.positions.mean(0); y = b.positions - b.positions.mean(0)
    u, s, vt = np.linalg.svd(y.T @ x); d = np.sign(np.linalg.det(u @ vt))
    disp = np.linalg.norm(y @ (u @ np.diag([1, 1, d]) @ vt) - x, axis=1)
    sym = np.array(a.get_chemical_symbols()); sym[sym == "Cl"] = "Br"
    out = {e: [int((disp[sym == e] > 1).sum()), int((sym == e).sum())] for e in ("Pb", "Cs", "Br")}
    for tag, at in (("pbCN_relax", a), ("pbCN_anneal", b)):
        X = at.positions
        cn = (np.linalg.norm(X[sym == "Pb"][:, None] - X[sym == "Br"][None], axis=2) < 3.6).sum(1)
        out[tag] = np.bincount(cn, minlength=7).tolist()
    return out


def links(a):
    """Pb-Pb pairs sharing a Br (both Pb-Br < 3.6 A), split into corner (Pb-Pb > 5.2 A) and edge/face (closer)."""
    s = np.array(a.get_chemical_symbols()); X = a.positions
    pb = np.where(s == "Pb")[0]; br = np.where(s == "Br")[0]
    near = np.linalg.norm(X[pb][:, None] - X[br][None], axis=2) < 3.6
    corner = close = 0
    for i in range(len(pb)):
        for j in range(i + 1, len(pb)):
            if (near[i] & near[j]).any():
                if np.linalg.norm(X[pb[i]] - X[pb[j]]) > 5.2:
                    corner += 1
                else:
                    close += 1
    return corner, close


def sample():
    states = {s["key"]: s for s in json.load(open(HERE / "units.json"))["states"] if not s["map"]}
    rows = {}
    for f in sorted((HERE / "out").glob("rows_*.jsonl")):
        for l in open(f):
            r = json.loads(l)
            if r.get("status") == "ok" and r["key"] in states:
                rows[r["key"]] = r
    keys = list(rows)
    A = np.array([[states[k]["cs"], states[k]["pb"], states[k]["br"]] for k in keys], float)
    E = np.array([rows[k]["E"] for k in keys])
    mu = np.linalg.lstsq(A, E, rcond=None)[0]          # per-element reference, only to rank within one Pb count
    rel = dict(zip(keys, E - A @ mu))
    pick = []
    for npb in sorted({states[k]["pb"] for k in keys}):
        ks = [k for k in keys if states[k]["pb"] == npb]
        sc = sorted(ks, key=lambda k: states[k]["score"] / (states[k]["cs"] + states[k]["pb"]))
        for k in (min(ks, key=rel.get), sc[0], sc[len(sc) // 2]):
            if k not in pick:
                pick.append(k)
    return pick, rows, states


if __name__ == "__main__":
    calc = calculator(sys.argv[1])
    (HERE / "out" / "anneal").mkdir(parents=True, exist_ok=True)
    res = HERE / "out" / "anneal.jsonl"
    done = {json.loads(l)["key"] for l in open(res)} if res.exists() else set()
    pick, rows, states = sample()
    print(len(pick), "states to anneal", flush=True)
    for key in pick:
        if key in done:
            continue
        t = time.time(); a0 = read(HERE / "out" / "xyz" / f"{key}.xyz"); b = a0.copy(); b.calc = calc
        MaxwellBoltzmannDistribution(b, temperature_K=T_ANNEAL, rng=np.random.default_rng(0)); Stationary(b); ZeroRotation(b)
        md = Langevin(b, DT * units.fs, temperature_K=T_ANNEAL, friction=0.01 / units.fs, rng=np.random.default_rng(1))
        Tk = []
        md.attach(lambda: Tk.append(float(b.get_temperature())), interval=250)
        md.run(int(PS * 1000 / DT))
        b.set_velocities(np.zeros_like(b.positions))
        rx = relax_map(b)
        write(HERE / "out" / "anneal" / f"{key}.xyz", b)
        st = states[key]
        row = {"key": key, "cs": st["cs"], "pb": st["pb"], "br": st["br"], "natoms": len(a0), "score": st["score"],
               "E_relax": rows[key]["E"], "E_anneal": float(b.get_potential_energy()), "anneal_relax": rx,
               "T_mean": float(np.mean(Tk[len(Tk) // 2:])), "rms": kabsch_rms(a0.positions, b.positions),
               "links_relax": links(a0), "links_anneal": links(b), "moved_1A": moved(a0, b), "sec": round(time.time() - t, 1)}
        row["dE"] = row["E_anneal"] - row["E_relax"]
        with open(res, "a") as fh:
            fh.write(json.dumps(row) + "\n")
        print(key, f"Cs{st['cs']}Pb{st['pb']}Br{st['br']}", "dE %+.3f" % row["dE"], "rms %.2f" % row["rms"],
              "links", row["links_relax"], "->", row["links_anneal"], row["sec"], "s", flush=True)
