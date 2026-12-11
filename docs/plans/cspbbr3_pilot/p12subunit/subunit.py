"""Sub-unit profiles of closed units. For unit (parent closed state, new Pb q sharing c corners) two routes:
  P: PbBr2 (Pb + 2 Br on q's open octahedron sites), then CsBr x (4 - c) (one Br on an open site + one Cs on an empty
     A site next to it);
  C: CsBr x (4 - c) first, then PbBr2 (Pb + the last 2 Br).
Each sub-step: every candidate distinct by symmetry (Br site x Cs site; Cs restricted to the empty A sites next to the
new Br with the most Br neighbours) is built on the lattice and relaxed independently with the map protocol (rattle
0.05 A seed 0, MACE-MH-1 omat_pbe float64 + D3(BJ), FIRE 0.1, LBFGS 0.01 eV/A, FIRE again if needed); the lowest
continues (greedy). The closed parent and child of every unit are relaxed too.
python subunit.py MODEL TASK NTASK [--dry]  -> out/rows_<task>.jsonl, out/xyz/"""
import json, sys, time, itertools
from pathlib import Path
import numpy as np
HG = 5.94863082 / 2
H = Path(__file__).resolve().parent; (H / "out" / "xyz").mkdir(parents=True, exist_ok=True)
MODEL, TASK, NT = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); DRY = "--dry" in sys.argv
AX = [(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)]
A8 = list(itertools.product((1,-1), repeat=3))
CODE = {"Cs": 0, "Pb": 1, "Br": 2}
OPS = [np.array([[s[i] if p[i] == j else 0 for j in range(3)] for i in range(3)]) for p in itertools.permutations(range(3)) for s in itertools.product((1,-1), repeat=3)]
add = lambda a, b: (a[0]+b[0], a[1]+b[1], a[2]+b[2])  # noqa: E731
def key(st):
    sp = np.array([CODE[s] for s, sites in st.items() for _ in sites]); G = np.array([g for sites in st.values() for g in sites])
    best = None
    for M in OPS:
        Y = G @ M.T; pb = Y[sp == 1]; Y = Y - pb[np.lexsort(pb.T[::-1])[0]]
        A = np.column_stack([sp, Y]); t = A[np.lexsort(A.T[::-1])].tobytes()
        if best is None or t < best: best = t
    return best
def br_around_A(a, Br): return sum(add(a, d) in Br for d in [(x, y, 0) for x in (1,-1) for y in (1,-1)] + [(x, 0, z) for x in (1,-1) for z in (1,-1)] + [(0, y, z) for y in (1,-1) for z in (1,-1)])
def csbr_cands(st, q):
    """one Br on an open site of q's octahedron + one Cs on an empty A site next to it (best-scored tier)"""
    out = []
    for d in AX:
        b = add(q, d)
        if b in st["Br"]: continue
        perp = [i for i in range(3) if d[i] == 0]
        As = []
        for s1, s2 in itertools.product((1,-1), repeat=2):
            v = [0, 0, 0]; v[perp[0]] = s1; v[perp[1]] = s2; a = add(b, v)
            if a not in st["Cs"] and a not in st["Pb"]: As.append(a)
        if not As: continue
        Br2 = st["Br"] | {b}; sc = {a: br_around_A(a, Br2) for a in As}; top = max(sc.values())
        for a in As:
            if sc[a] == top: out.append((b, a))
    return [{"Cs": st["Cs"] | {a}, "Pb": st["Pb"], "Br": st["Br"] | {b}} for b, a in out]
def pbbr2_cands(st, q):
    open_ = [add(q, d) for d in AX if add(q, d) not in st["Br"]]
    return [{"Cs": st["Cs"], "Pb": st["Pb"] | {q}, "Br": st["Br"] | set(pr)} for pr in itertools.combinations(open_, min(2, len(open_)))]
def uniq(C):
    seen = {}; 
    for st in C: seen.setdefault(key(st), st)
    return list(seen.values())
if not DRY:
    from ase import Atoms
    from ase.calculators.mixing import SumCalculator
    from ase.io import write
    from ase.optimize import FIRE, LBFGS
    from torch_dftd.torch_dftd3_calculator import TorchDFTD3Calculator
    from symmetrix.experimental import MACEFoundation
    calc = SumCalculator([MACEFoundation(MODEL, device="cuda", dtype="float64"), TorchDFTD3Calculator(device="cuda", damping="bj", xc="pbe")])
res = H / "out" / f"rows_{TASK}.jsonl"
done = {}
if res.exists():
    for l in open(res): r = json.loads(l); done[r["tag"]] = r
def relax(st, tag, q=None):
    if tag in done: return done[tag]["E"], done[tag]
    sym = [s for s, sites in st.items() for _ in sites]; G = np.array([g for sites in st.values() for g in sites], float)
    row = {"tag": tag, "natoms": len(sym)}
    if DRY:
        row.update(E=0.0); done[tag] = row; return 0.0, row
    a = Atoms(sym, positions=G * HG); a.positions += np.random.default_rng(0).normal(scale=0.05, size=a.positions.shape); a.calc = calc
    t0 = time.time(); f1 = FIRE(a, logfile=None); f1.run(fmax=0.1, steps=2000); opt = LBFGS(a, logfile=None, maxstep=0.1); opt.run(fmax=0.01, steps=4000)
    if np.abs(a.get_forces()).max() > 0.0101: f2 = FIRE(a, logfile=None); f2.run(fmax=0.01, steps=12000)
    fm = float(np.abs(a.get_forces()).max()); X = a.positions; shift = (X - G * HG).mean(0)
    row.update(E=float(a.get_potential_energy()), fmax=fm, converged=bool(fm <= 0.0101), sec=round(time.time() - t0, 1),
               dmax=float(np.linalg.norm(X - G * HG - shift, axis=1).max()))
    if q is not None and q in st["Pb"]:
        iq = [i for i, (s, g) in enumerate(zip(sym, G)) if s == "Pb" and tuple(int(v) for v in g) == q][0]
        dq = np.linalg.norm(X - X[iq], axis=1); row["new_Pb_shift"] = float(np.linalg.norm(X[iq] - G[iq] * HG - shift))
        row["new_Pb_nBr"] = int(sum(1 for i, s in enumerate(sym) if s == "Br" and dq[i] < 3.6))
    write(H / "out" / "xyz" / f"{tag}.xyz", a)
    with open(res, "a") as fh: fh.write(json.dumps(row) + "\n")
    done[tag] = row; print(row, flush=True); return row["E"], row
units = json.load(open(H / "units.json"))
mine = [u for n, u in enumerate(units) if n % NT == TASK]
ncand = 0
for u in mine:
    q = tuple(u["q"]); c = u["c"]; nC = 4 - c; base = f"{u['link']}{u['j']:02d}"
    def st_of(d): 
        st = {"Cs": set(), "Pb": set(), "Br": set()}
        for s, g in zip(d["sym"], d["G"]): st[s].add(tuple(g))
        return st
    par = st_of(u["parent"]); chi = st_of(u["child"])
    relax(par, f"{base}_parent"); relax(chi, f"{base}_child", q)
    for route in ("P", "C"):
        st = par; seq = (["PbBr2"] + [f"CsBr{k}" for k in range(1, nC + 1)]) if route == "P" else ([f"CsBr{k}" for k in range(1, nC + 1)] + ["PbBr2"])
        for k, lab in enumerate(seq, 1):
            C = uniq(pbbr2_cands(st, q) if lab == "PbBr2" else csbr_cands(st, q)); ncand += len(C)
            best = None
            for ci, cand in enumerate(C):
                E, r = relax(cand, f"{base}_{route}{k}_{lab}_{ci}", q)
                if best is None or E < best[0]: best = (E, ci, cand)
            st = best[2]
            with open(H / "out" / f"picks_{TASK}.jsonl", "a") as fh:
                fh.write(json.dumps({"unit": base, "c": c, "route": route, "k": k, "label": lab, "n_cand": len(C), "pick": best[1], "E": best[0]}) + "\n")
        if key(st) != key(chi) and route == "P":
            pass
print("task", TASK, "units", len(mine), "candidates", ncand, flush=True)
