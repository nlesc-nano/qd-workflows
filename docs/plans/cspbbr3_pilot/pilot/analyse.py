"""Lattice retention of the pilot dots: built (in/) against relaxed and quenched-after-300K-MD (out/).
Per structure: Pb coordination, Pb-Br lengths, octahedral angle error (Br-Pb-Br against 90/180), Pb-Br-Pb bridge
angle (180 = untilted), and the displacement of every Cs/Pb/Br from its built lattice site after a rigid fit
(Kabsch), with the share of atoms that left their site (moved > 2.1 A, half the Br-Br distance), and fragments.
python analyse.py  -> analysis.json, analysis.md"""
import json
from pathlib import Path

import numpy as np
from ase.io import read

HERE = Path(__file__).resolve().parent
PBBR, CSBR, LEAVE = 3.6, 4.6, 2.1


def kabsch(P, Q):
    Pc, Qc = P - P.mean(0), Q - Q.mean(0)
    U, _s, Vt = np.linalg.svd(Pc.T @ Qc)
    d = np.sign(np.linalg.det(U @ Vt))
    R = U @ np.diag([1, 1, d]) @ Vt
    return Pc @ R + Q.mean(0)


def geom(sym, X):
    sym = np.array(sym)
    pb, br, cs = (np.flatnonzero(sym == e) for e in ("Pb", "Br", "Cs"))
    out = {}
    if len(pb) and len(br):
        D = np.linalg.norm(X[pb][:, None] - X[br][None], axis=2)
        nb = D < PBBR
        cn = nb.sum(1)
        out["PbCN"] = {str(c): int((cn == c).sum()) for c in sorted(set(cn.tolist()))}
        out["PbBr_mean"] = round(float(D[nb].mean()), 3) if nb.any() else None
        out["PbBr_max"] = round(float(D[nb].max()), 3) if nb.any() else None
        errs = []
        for i in range(len(pb)):
            js = np.flatnonzero(nb[i])
            v = X[br[js]] - X[pb[i]]
            for a in range(len(js)):
                for b in range(a + 1, len(js)):
                    c = np.dot(v[a], v[b]) / np.linalg.norm(v[a]) / np.linalg.norm(v[b])
                    ang = np.degrees(np.arccos(np.clip(c, -1, 1)))
                    errs.append(min(abs(ang - 90), abs(ang - 180)))
        if errs:
            out["oct_err_mean"], out["oct_err_max"] = round(float(np.mean(errs)), 1), round(float(np.max(errs)), 1)
        bridges = []
        for j in range(len(br)):
            ps = np.flatnonzero(nb[:, j])
            if len(ps) == 2:
                u, w = X[pb[ps[0]]] - X[br[j]], X[pb[ps[1]]] - X[br[j]]
                bridges.append(np.degrees(np.arccos(np.clip(np.dot(u, w) / np.linalg.norm(u) / np.linalg.norm(w), -1, 1))))
        if bridges:
            out["bridge_mean"], out["bridge_min"] = round(float(np.mean(bridges)), 1), round(float(np.min(bridges)), 1)
    # fragments of the inorganic part
    inorg = np.flatnonzero(np.isin(sym, ["Cs", "Pb", "Br"]))
    if len(inorg):
        Y, s = X[inorg], sym[inorg]
        D = np.linalg.norm(Y[:, None] - Y[None], axis=2)
        cut = np.where((s[:, None] == "Cs") | (s[None] == "Cs"), CSBR, PBBR)
        A = (D < cut) & (((s[:, None] == "Br") ^ (s[None] == "Br")))
        seen, nfrag = np.zeros(len(Y), bool), 0
        for i in range(len(Y)):
            if seen[i]:
                continue
            nfrag += 1
            st = [i]
            seen[i] = True
            while st:
                k = st.pop()
                for j in np.flatnonzero(A[k] & ~seen):
                    seen[j] = True
                    st.append(j)
        out["fragments"] = nfrag
    # L-type: P=O oxygens bound to Pb
    o = np.flatnonzero(sym == "O")
    if len(o) and len(pb):
        D = np.linalg.norm(X[o][:, None] - X[pb][None], axis=2)
        out["L_bound"] = f"{int((D.min(1) < 3.0).sum())}/{len(o)}"
    return out


def disp(sym, X0, X1):
    sym = np.array(sym)
    m = np.isin(sym, ["Cs", "Pb", "Br"])
    Y = kabsch(X1[m], X0[m])
    d = np.linalg.norm(Y - X0[m], axis=1)
    s = sym[m]
    out = {"rmsd": round(float(np.sqrt((d ** 2).mean())), 3), "dmax": round(float(d.max()), 2)}
    for e in ("Cs", "Pb", "Br"):
        if (s == e).any():
            out[f"d_{e}"] = round(float(d[s == e].mean()), 2)
            out[f"left_{e}"] = int((d[s == e] > LEAVE).sum())
    return out


rows = []
res = {json.loads(l)["name"]: json.loads(l) for l in (HERE / "out/results.jsonl").read_text().splitlines()}
for name, r in sorted(res.items(), key=lambda kv: kv[1]["natoms"]):
    a0 = read(HERE / "in" / f"{name}.xyz")
    sym = ["Br" if s == "Cl" else s for s in a0.get_chemical_symbols()]
    X0 = a0.get_positions()
    row = {"name": name, "natoms": r["natoms"], "E_relax": r["relax_E"], "E_quench": r.get("quench_E"),
           "built": geom(sym, X0)}
    for tag in ("relax", "quench"):
        f = HERE / "out" / f"{name}_{tag}.xyz"
        if f.exists():
            X = read(f).get_positions()
            row[tag] = {**geom(sym, X), **disp(sym, X0, X)}
    rows.append(row)
json.dump(rows, open(HERE / "analysis.json", "w"), indent=1)

hdr = ("| state | atoms | Pb CN built → quench | oct. error mean/max (°) | Pb–Br–Pb mean/min (°) | rmsd relax / quench (Å) "
       "| atoms off site (Cs/Pb/Br) | frag | L bound | ΔE quench−relax (eV) |")
lines = [hdr, "|" + "---|" * 10]
for r in rows:
    q, rl, b = r.get("quench", {}), r.get("relax", {}), r["built"]
    left = "/".join(str(q.get(f"left_{e}", "-")) for e in ("Cs", "Pb", "Br"))
    dE = round(r["E_quench"] - r["E_relax"], 2) if r["E_quench"] is not None else ""
    lines.append(f"| {r['name']} | {r['natoms']} | {b.get('PbCN')} → {q.get('PbCN')} | {q.get('oct_err_mean')}/{q.get('oct_err_max')} "
                 f"| {q.get('bridge_mean', '-')}/{q.get('bridge_min', '-')} | {rl.get('rmsd')} / {q.get('rmsd')} | {left} "
                 f"| {q.get('fragments')} | {q.get('L_bound', '')} | {dE} |")
(HERE / "analysis.md").write_text("\n".join(lines) + "\n")
print("\n".join(lines))
