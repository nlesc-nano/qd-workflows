"""Free-species pool of the CsPbBr3 synthesis: every free species s (CsBr, PbBr2 and their L-adducts, CsX, Cs2X2,
PbBrX, PbX2, CsPbBr3, Cs_nPbBr_(2+n), Et3PO; X = Et2PO2- for DOPA, L = Et3PO for TOPO) in equilibrium,

    c_s = c0 exp(-(G_s + W_s - sum_e n_se lambda_e) / kT),    e in {Cs, Pb, Br, X, L},

with the totals c_Cs = c_X = c(Cs-DOPA), c_Pb = c(PbBr2), c_Br = 2 c(PbBr2), c_L = c(TOPO) minus what the dots hold.
Every species is neutral, so lambda is fixed up to a shift along the charges; the gauge lambda_Br = 0 removes it and the
Br balance follows from the others. The map's chemical potentials are gauge invariant:

    mu_CsBr = lambda_Cs + lambda_Br,   mu_PbBr2 = lambda_Pb + 2 lambda_Br,   Delta mu = mu - mu0 (gas monomer at 1 M).

G_s from cal_results.json (E + G_trrot(1 M) + F_vib qRRHO, T = 298.15 K); W_s (solvation) optional, a json {species: eV}.
python pool.py --cs 0.0025 --pb 0.01 --L 0.1 [--solv W.json] [--held-cs .. --held-pb ..]"""
import argparse, json, re
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

HERE = Path(__file__).resolve().parent
KT = 8.617333262e-5 * 298.15
EL = ("Cs", "Pb", "Br", "X", "L", "A")                 # A = DOPA acid HX (Et2PO2H), p7cs


def composition(name):
    """Species name -> counts (Cs, Pb, Br, X, L, A). Names: a formula of Cs, Pb, Br, X, then _L<n> (TOPO) and _A<n> (DOPA
    acid) adducts; A<n> alone is the free acid (monomer, dimer); _vacuum_lowest marks an isomer."""
    n = {e: 0 for e in EL}
    if name == "Et3PO":
        n["L"] = 1
        return np.array([n[e] for e in EL])
    toks = name.replace("_vacuum_lowest", "").split("_")
    if toks[0].startswith("A") and toks[0][1:].isdigit():
        n["A"] = int(toks[0][1:]); toks = toks[1:]
    else:
        for e, k in re.findall(r"(Cs|Pb|Br|X)(\d*)", toks[0]):
            n[e] += int(k or 1)
        toks = toks[1:]
    for t in toks:
        if t[:1] in ("L", "A") and t[1:].isdigit():
            n[t[0]] += int(t[1:])
    return np.array([n[e] for e in EL])


def load(solv=None):
    R = json.load(open(HERE / "cal_results.json"))
    W = json.load(open(solv)) if solv else {}
    sp = {k: (composition(k), v["G"] + W.get(k, 0.0)) for k, v in R["free"].items()}
    mu0 = {"CsBr": R["free"]["CsBr"]["E"] + R["free"]["CsBr"]["G_trrot"],
           "PbBr2": R["free"]["PbBr2"]["E"] + R["free"]["PbBr2"]["G_trrot"]}
    return sp, mu0


def solve(sp, tot, lam0=None):
    """tot: totals (Cs, Pb, X, L[, A]) in mol/L; without A the acid species are left out. Returns lambda (Cs, Pb,
    Br = 0, X, L, A) and the concentrations."""
    tot = np.asarray(tot, float); acid = len(tot) == 5
    names = [k for k in sp if acid or sp[k][0][5] == 0]
    N = np.array([sp[k][0] for k in names], float); G = np.array([sp[k][1] for k in names])
    use = [0, 1, 3, 4, 5] if acid else [0, 1, 3, 4]     # balances solved (Br follows from neutrality)

    def conc(l):
        lam = np.zeros(6); lam[use] = l
        return lam, np.exp(np.clip(-(G - N @ lam) / KT, -700, 700))

    def res(l):
        lam, c = conc(l)
        return np.log(N[:, use].T @ c + 1e-300) - np.log(tot)

    if lam0 is None:                                    # start: each element in its simplest carrier at its total
        g = dict(zip(names, G))
        lam0 = [g["CsBr"], g["PbBr2"] + KT * np.log(tot[1]), g["CsX"] + KT * np.log(tot[2]) - g["CsBr"],
                g["Et3PO"] + KT * np.log(tot[3])] + ([g["A1"] + KT * np.log(tot[4])] if acid else [])
    r = least_squares(res, lam0, xtol=1e-14, ftol=1e-14, gtol=1e-14, max_nfev=20000)
    lam, c = conc(r.x)
    return lam, dict(zip(names, c)), float(np.abs(r.fun).max())


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--cs", type=float, required=True, help="Cs-DOPA, mol/L")
    ap.add_argument("--pb", type=float, required=True, help="PbBr2, mol/L")
    ap.add_argument("--L", type=float, required=True, help="TOPO, mol/L")
    ap.add_argument("--solv")
    ap.add_argument("--acid", type=float, default=0.0, help="free DOPA acid per Cs (0: no acid species)")
    a = ap.parse_args()
    sp, mu0 = load(a.solv)
    lam, c, err = solve(sp, [a.cs, a.pb, a.cs, a.L] + ([a.acid * a.cs] if a.acid > 0 else []))
    mu = {"CsBr": lam[0] + lam[2], "PbBr2": lam[1] + 2 * lam[2]}
    print(f"residual {err:.1e}")
    for k in ("CsBr", "PbBr2"):
        print(f"mu_{k} {mu[k]:.4f}  mu0 {mu0[k]:.4f}  Delta mu {mu[k] - mu0[k]:+.3f} eV")
    for k, v in sorted(c.items(), key=lambda kv: -kv[1]):
        if v > 1e-12:
            print(f"  {k:24s} {v:.3e} M")
