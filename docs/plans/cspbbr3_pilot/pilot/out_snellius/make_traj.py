"""One Kristyx trajectory per pilot dot: built -> relaxed -> MD (every 250 fs) -> quenched.
Per atom: disp = distance (A) from its built position after a rigid fit of the Cs/Pb/Br atoms (Kabsch),
off_site = 1 when disp > 2.1 A (half the Br-Br distance), placeholder = 1 for a halide the builder added (Cl in the build).
python make_traj.py  -> traj/<name>.extxyz"""
from pathlib import Path
import numpy as np
from ase.io import read, write

HERE = Path(__file__).resolve().parent
IN, RAW, OUT = HERE.parent / "in", HERE / "raw", HERE / "traj"
OUT.mkdir(exist_ok=True)


def fit(P, Q):  # move P onto Q
    Pc, Qc = P - P.mean(0), Q - Q.mean(0)
    U, _s, Vt = np.linalg.svd(Pc.T @ Qc)
    d = np.sign(np.linalg.det(U @ Vt))
    return U @ np.diag([1, 1, d]) @ Vt, P.mean(0), Q.mean(0)


for f in sorted(IN.glob("*.xyz")):
    name = f.stem
    built = read(f)
    ph = np.array([s == "Cl" for s in built.get_chemical_symbols()], int)
    built.set_chemical_symbols(["Br" if s == "Cl" else s for s in built.get_chemical_symbols()])
    frames = [("built", built)]
    for tag in ("relax", "md", "quench"):
        p = RAW / f"{name}_{tag}.xyz"
        if p.exists():
            frames += [(tag, a) for a in read(p, ":")]
    sym = np.array(built.get_chemical_symbols())
    inorg = np.isin(sym, ["Cs", "Pb", "Br"])
    X0 = built.positions
    out = []
    for i, (tag, a) in enumerate(frames):
        R, cp, cq = fit(a.positions[inorg], X0[inorg])
        X = (a.positions - cp) @ R + cq
        b = built.copy()
        b.positions = X
        b.cell, b.pbc = np.zeros((3, 3)), False
        disp = np.linalg.norm(X - X0, axis=1)
        b.arrays["disp"] = disp
        b.arrays["off_site"] = ((disp > 2.1) & inorg).astype(int)
        b.arrays["placeholder"] = ph
        b.info = {"stage": tag, "frame": i}
        out.append(b)
    write(OUT / f"{name}.extxyz", out, format="extxyz")
    print(name, len(out), "frames; off site at end:", int(out[-1].arrays["off_site"].sum()))
