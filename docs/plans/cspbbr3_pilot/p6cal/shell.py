"""Ligand shells of the dots in the pool's mass balance (the module the growth simulator calls).

Each dot state i carries N_X,i Cs-DOPA sites (Br of an outer CsBr layer) and N_L,i TOPO sites (open Pb), from sites.py.
The shells are Langmuir (no measurable ligand-ligand interaction with the ethyl models, coverage series 2026-12-09),
with a steric cap theta_max (tunable; the real chains crowd more than the ethyl models):

    theta_s = theta_max,s / (1 + exp((g_s - d_mu_s) / kT)),
    d_mu_X = lambda_X - (G_CsX - G_CsBr)        (CsX + dot-Br -> dot-X + CsBr; gauge lambda_Br = 0)
    d_mu_L = lambda_L - G_Et3PO
    Omega_shell,i = -kT sum_s theta_max,s N_s,i ln(1 + exp(-(g_s - d_mu_s)/kT))   (adds to the dot's grand potential)

g_s = free energy per ligand against the 1 M solvated monomers (coverage.json, median over the calibration states):
    Cs-DOPA: ethyl value + the real-chain correction (+0.099 eV, one site, MACE + ALPB, 2026-12-09);  TOPO: ethyl value.
The dots hold Cs, Pb, Br in their cores, X = theta_X N_X and L = theta_L N_L in their shells, so the pool totals are

    c_e,tot = c_e,pool(lambda) + sum_i c_i (n_e,i + shell_e,i(lambda)),   e in {Cs, Pb, X, L},

solved for lambda together (Br follows from neutrality: every dot and every species is neutral).
python shell.py -> test: Cs-DOPA and TOPO coverage as Cs is taken up into dots of a few sizes"""
import json
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares
from scipy.special import expit

from pool import KT, load

HERE = Path(__file__).resolve().parent
CHAIN_X = 0.099
_cov = json.load(open(HERE / "coverage.json"))
G_SITE = {"X": float(np.median([v["dg"] for k, v in _cov["states"].items() if k.startswith("DOPA")])) + CHAIN_X,
          "L": float(np.median([v["dg"] for k, v in _cov["states"].items() if k.startswith("TOPO")]))}
THETA_MAX = {"X": 1.0, "L": 0.85}          # L: median fraction of open Pb the builder fills with ethyl ligands


class Pool:
    """The free species of pool.py with the dots' shells. acid=True adds the DOPA acid species (p7cs) and a fifth
    balance (A); then tot and the potentials v carry five entries (Cs, Pb, X, L, A), else four."""

    def __init__(self, solv=HERE / "W_ALPB.json", g=None, theta_max=None, acid=False):
        sp, _ = load(str(solv))
        self.names = [k for k in sp if acid or sp[k][0][5] == 0]
        self.N = np.array([sp[k][0] for k in self.names], float)
        self.G = np.array([sp[k][1] for k in self.names]); g_ = dict(zip(self.names, self.G))
        self.use = [0, 1, 3, 4, 5] if acid else [0, 1, 3, 4]; self.acid = acid
        self.ref = {"X": g_["CsX"] - g_["CsBr"], "L": g_["Et3PO"]}
        self.g = dict(G_SITE, **(g or {})); self.tmax = dict(THETA_MAX, **(theta_max or {}))

    def dmu(self, lam):
        return {"X": lam[3] - self.ref["X"], "L": lam[4] - self.ref["L"]}

    def theta(self, lam):
        d = self.dmu(lam)
        return {s: self.tmax[s] * expit((d[s] - self.g[s]) / KT) for s in ("X", "L")}

    def omega_shell(self, lam, NX, NL):
        d = self.dmu(lam)
        return -KT * sum(self.tmax[s] * n * np.logaddexp(0, -(self.g[s] - d[s]) / KT) for s, n in (("X", NX), ("L", NL)))

    def conc(self, l):
        lam = np.zeros(6); lam[self.use] = l
        return lam, np.exp(np.clip(-(self.G - self.N @ lam) / KT, -700, 700))

    def solve(self, tot, dots=(), lam0=None):
        """tot: (Cs, Pb, X, L[, A]) mol/L. dots: iterable of (c_i mol/L, Cs_i, Pb_i, N_X,i, N_L,i).
        Returns lambda (6), pool concentrations, theta, the amounts held by the dots, the residual, the potentials."""
        D = np.array(list(dots), float).reshape(-1, 5); tot = np.asarray(tot, float)

        def held(lam):
            th = self.theta(lam)
            h = [D[:, 0] @ D[:, 1], D[:, 0] @ D[:, 2], th["X"] * (D[:, 0] @ D[:, 3]), th["L"] * (D[:, 0] @ D[:, 4])]
            return np.array(h + [0.0] * (len(self.use) - 4))

        def res(l):
            lam, c = self.conc(l)
            free = self.N[:, self.use].T @ c
            return np.log(free + 1e-300) - np.log(np.maximum(tot - held(lam), 1e-300))

        if lam0 is None:
            g = dict(zip(self.names, self.G))
            lam0 = [g["CsBr"], g["PbBr2"] + KT * np.log(tot[1]), self.ref["X"], g["Et3PO"] + KT * np.log(tot[3])]
            if self.acid:
                lam0.append(g["A1"] + KT * np.log(tot[4]))
        r = least_squares(res, lam0, xtol=1e-14, ftol=1e-14, gtol=1e-14, max_nfev=20000)
        lam, c = self.conc(r.x)
        return lam, dict(zip(self.names, c)), self.theta(lam), held(lam), float(np.abs(r.fun).max()), r.x


if __name__ == "__main__":
    S = {r["key"]: r for r in json.load(open(HERE.parent / "p5map" / "page" / "data" / "states.json"))}
    sites = json.load(open(HERE / "sites.json"))
    P = Pool()
    print(f"g per ligand: Cs-DOPA {P.g['X']:+.3f} eV, TOPO {P.g['L']:+.3f} eV; theta_max {P.tmax}")
    cubes = sorted([r for r in S.values() if r["kind"] == "dot" and r.get("cube") and r["cs"] > r["pb"] and not r["flag"]],
                   key=lambda r: r["pb"])
    pick = [min(cubes, key=lambda r: abs(r["pb"] - p)) for p in (27, 125, 343)]
    pick += [r for r in [min([r for r in S.values() if r["kind"] == "dot" and r.get("cube") and r["pb"] > r["cs"]],
                             key=lambda r: abs(r["pb"] - 125), default=None)] if r]
    tot = [0.0025, 0.01, 0.0025, 0.1]
    for r in pick:
        NX, NL = sites[r["key"]]
        print(f"\ndot {r['key']} Cs{r['cs']}Pb{r['pb']}Br{r['br']} ({r['d']} nm): N_X {NX}, N_L {NL}")
        print("  Cs in dots   c_dot (uM) |  d_mu_X  theta_X   d_mu_L  theta_L | X on dots / X total, L on dots / L total")
        lam0 = None
        for f in (0.0, 0.1, 0.3, 0.5, 0.7, 0.9):
            cdot = f * tot[0] / r["cs"]
            lam, c, th, held, err, lam0 = P.solve(tot, [(cdot, r["cs"], r["pb"], NX, NL)], lam0)
            d = P.dmu(lam)
            print(f"  {f:10.0%}   {cdot * 1e6:9.3f}  | {d['X']:+.3f}  {th['X']:.3f}    {d['L']:+.3f}  {th['L']:.3f}  |"
                  f"  {held[2] / tot[2]:.2f}  {held[3] / tot[3]:.3f}   (res {err:.0e})")
