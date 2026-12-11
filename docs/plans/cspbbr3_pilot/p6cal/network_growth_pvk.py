"""
Network growth of CsPbBr3: the CdSe network simulator (qd_workflows.network_growth, claude/hungry-booth-0119af) ported to
the perovskite's pool and rules (Ivan, 2026-12-09). Same model, a Markov chain over the relaxed states: the population
N_i (mol/L) moves over the steps of the growth graph with rates fixed by the grand potential

    Omega_i = G_i - Cs_i mu_CsBr - Pb_i mu_PbBr2 + Omega_shell,i
    G_i = E_i + G_trrot,i + F_vib(Cs_i, Pb_i) + w_A S_i

(MACE-MH-1 + D3 energies; F_vib = a Cs + b Pb + c fitted on the calibration Hessians; w_A S the hexane solvation, w_A from
xtb ALPB on bare map states, S the vdW surface; Omega_shell the Langmuir Cs-DOPA and TOPO shells, shell.py). Each step
a -> b is taken in the direction that adds material and has one top, which both directions climb:

    Omega_top = max(Omega_a + w_c, Omega_b),   w_c = -kT ln(C_c / c0)
    k_ab = nu_ab exp(-(Omega_top - Omega_a)/kT),   k_ba = nu_ab exp(-(Omega_top - Omega_b)/kT)

C_c = total of the added element in solution: Cs for CsBr steps, Pb for PbBr2 and swap steps, the scarcer for steps adding
both; iso steps w = 0. No island barrier (the layer-step states are the intermediates). Sources, as the CdSe nuclei:
the Pb-centred root is the pool's Cs4PbBr6 (both isomers), so its steps are sources c_root k_f into the child and sinks
k_r back to the pool; the smallest Cs-centred dots (8 Pb) are entered from the pool with one arrival of the scarcer
carrier, top = max(w_c, Omega_e) over the pool at c0 (Omega = 0). Detailed balance holds by construction: at a fixed
pool every state relaxes to N_i = c0 exp(-Omega_i / kT).

The flask: Cs-DOPA, PbBr2 and TOPO all present at t = 0 (no conversion). The pool (pool.py: CsBr, PbBr2, their TOPO
adducts, CsX, Cs2X2, PbBrX, PbX2, CsPbBr3, Cs4PbBr6, ...; X = DOPA, L = TOPO; G incl. ALPB solvation) is solved with
the populations at every implicit (backward Euler) step: sparse LU for N, Newton on the element potentials
v = lambda / kT (Cs, Pb, X, L; lambda_Br = 0) with the exact Jacobian, the four balances

    free_e(v) + sum_i N_i (Cs_i, Pb_i) + theta_X(v) sum_i N_i N_X,i , theta_L(v) sum_i N_i N_L,i = totals,

and the step control of the CdSe code (largest change of v and of ln(number of dots) per step, of <Pb> once dots exist).
With --units the unit-by-unit intermediates of the small dots (../p8units: one CsBr or PbBr2 per step between parent
and child up to 32 Pb, quenched isomers of the smallest bins joined by iso steps) are added to the states and steps; the
Cs-centred family is then reached from the root by units, so --no-entry is the consistent choice.

With --package (Ivan, 2026-12-10) the material arrives as the packages of the Akkerman mechanism:
  + CsPbBr3   from the monomer Cs[PbBr3].TOPO_n (pool species with Cs1 Pb1 Br3), w = -kT ln c_monomer. Monomer steps
              a -> b are added wherever a CsBr step and a PbBr2 step (either order) join a to b through a third state;
  +- PbBr2    from the PbBr2.TOPO_n pool (all Pb in solution), as before;
  +- CsBr     by exchange, monomer in and PbBr2.TOPO_n out: carrier = the monomer (--no-cs-by-monomer: all Cs in
              solution, the old rule).
Omega is unchanged (mu_monomer = mu_CsBr + mu_PbBr2 at the pool's equilibrium); only the steps and their carriers
change. --dg-mono shifts the free energy of every monomer species (eV; 0 = computed), the tunable that sets how much
Cs[PbBr3] the PbBr2:Cs[PbBr3] equilibrium holds.
python network_growth_pvk.py --cs 1.3e-4 --pb 5.2e-4 --L 5.2e-3 --t-end 10 [--units --no-entry] [--json out.json]
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from pool import KT
from shell import Pool

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
# PVK_NET = a folder with graph.json, sites.json, surface.json and states.json of another map (p6new: the map rebuilt
# on QD_builder c304ac6); default: this folder and the p5map states
NET = Path(os.environ["PVK_NET"]) if os.environ.get("PVK_NET") else None
STATES = (NET / "states.json") if NET else None
ROOT_KEY = "57a3aeab9a73fab9"                # Cs4PbBr6, the Pb-centred root = the pool species
T = 298.15
NA, KB_J, H_EV, AMU = 6.02214076e23, 1.380649e-23, 4.135667696e-15, 1.66053907e-27
KB_EV = KT / T
TOL = 1e-8                                   # pool residual (relative to the totals)
NEWTON_MAX = 1.0                             # largest Newton step in v = lambda / kT
CH_MAX = 0.2                                 # largest change per time step of v and of ln(number of dots)
M_STEP = 5.0                                 # largest change of the dots' <Pb> per step, once they hold DOT_SEEN
DOT_SEEN = 1e-6                              # ... this share of the Pb
STALL_TRIES = 400
CAR_NONE, CAR_CS, CAR_PB, CAR_MIN, CAR_MON = -1, 0, 1, 2, 3

DEFAULTS = {"cs": 1.3e-4, "pb": 5.2e-4, "L": 5.2e-3,      # Akkerman TOPO 1:10 reference (SI Tables S1-S2, mol/L)
            "t_start": 1e-12, "t_end": 10.0, "n_out": 60,
            "s_nu": 1.0, "s_iso": 1.0, "eta_mPas": 0.3,   # hexane at 298 K
            "r_carrier_A": 5.0, "m_carrier_amu": 400.0,   # the arriving carrier (Cs-DOPA / PbBr2.TOPO_n scale)
            "entry": True,                                # Cs-centred dots entered from the pool (decision 2)
            "acid_per_cs": 0.0,                           # free DOPA acid per Cs-DOPA (SI stock ~4.1; 0: no acid species)
            "units": False,                               # add the unit-by-unit intermediates (../p8units)
            "package": False,                             # Cs[PbBr3] monomer steps and carriers (see the header)
            "cs_by_monomer": True,                        # with package: CsBr steps carried by the monomer
            "dg_mono": 0.0,                               # shift of the monomer species' free energy (eV)
            "max_wall_s": 1800.0}


def fvib_fit():
    C = json.load(open(HERE / "cal_results.json"))["cal"]
    r = [(v["cs"], v["pb"], v["F_vib"]) for v in C.values() if v.get("F_vib") is not None and v["pb"] > 1]
    return np.linalg.lstsq(np.array([[a, b, 1.0] for a, b, _ in r]), np.array([f for *_, f in r]), rcond=None)[0]


def w_area():
    S = json.load(open((NET or HERE) / "surface.json")); W = json.load(open(HERE / "W_dots.json"))
    k = [x for x in W if x in S]; s = np.array([S[x] for x in k]); w = np.array([W[x] for x in k])
    return float(s @ w / (s @ s)), S


class Network:
    def __init__(self, pool: Pool | None = None, entry=True, acid=False, units=False, package=False, cs_by_monomer=True):
        self.pool = P = pool or Pool(acid=acid)
        g = json.load(open((NET or HERE) / "graph.json"))
        St = {r["key"]: r for r in json.load(open(STATES or ROOT / "p5map" / "page" / "data" / "states.json"))}
        sites = json.load(open((NET or HERE) / "sites.json"))
        self.wA, Sa = w_area(); self.fvib = fvib_fit(); a_, b_, c_ = self.fvib
        adj = {}
        for e in g["edges"]:
            adj.setdefault(e[0], set()).add(e[1]); adj.setdefault(e[1], set()).add(e[0])
        map_adj = {k: set(v) for k, v in adj.items()}
        if units:
            Us = json.load(open(ROOT / "p8units" / "units_states.json"))
            for r in Us:
                St[r["key"]] = r; Sa[r["key"]] = r["S"]; sites[r["key"]] = [r["NX"], r["NL"]]
            ue = json.load(open(ROOT / "p8units" / "units_graph.json"))["edges"]
            ue = [e for e in ue if e[0] in St and e[1] in St]      # units built on the old map: drop links to states it lost
            g = {"edges": g["edges"] + ue}
            for e in ue:
                adj.setdefault(e[0], set()).add(e[1]); adj.setdefault(e[1], set()).add(e[0])

        def comp(k, A=adj):
            s, st = {k}, [k]
            while st:
                for y in A.get(st.pop(), ()):
                    if y not in s:
                        s.add(y); st.append(y)
            return s
        gm = json.load(open((NET or HERE) / "graph.json"))
        pbc_map = comp(ROOT_KEY, map_adj)
        if "cen" in gm["nodes"][0]:     # graphs that mark the centre of each state's chains (p6new: the families touch)
            csc = {n["key"] for n in gm["nodes"] if "Cs" in n["cen"]}
        else:
            csc = max((comp(n["key"], map_adj) for n in gm["nodes"] if n["key"] not in pbc_map), key=len)   # Cs-centred family
        pbc = comp(ROOT_KEY)
        # pool nodes: map/unit states whose composition is a pool species (the root Cs4PbBr6; with the units also the Pb1
        # states CsPbBr3, Cs2PbBr4, Cs3PbBr5): their population is the pool's, every step into them is a source or sink
        elN = dict(zip(P.names, P.N))
        self.pool_nodes = {ROOT_KEY: [x for x in ("Cs4PbBr6", "Cs4PbBr6_vacuum_lowest") if x in elN]}
        for r in (Us if units else []):
            if r["pb"] == 1:
                nm = [x for x, v in elN.items() if (v[0], v[1], v[2], v[3], v[5]) == (r["cs"], 1, r["cs"] + 2, 0, 0)]
                if nm:
                    self.pool_nodes[r["key"]] = nm
        PN = list(self.pool_nodes); pnix = {k: i for i, k in enumerate(PN)}
        self.node_sp = [np.array([P.names.index(x) for x in self.pool_nodes[k]]) for k in PN]
        self.S_node = np.array([495.2 if k == ROOT_KEY else Sa[k] for k in PN])    # surface.json of the root (11 atoms)
        keys = sorted((pbc | csc) - set(PN)); ix = {k: i for i, k in enumerate(keys)}
        self.keys, self.n = keys, len(keys)
        R = [St[k] for k in keys]
        self.cs = np.array([r["cs"] for r in R], float); self.pb = np.array([r["pb"] for r in R], float)
        self.S = np.array([Sa[k] for k in keys])
        self.NX = np.array([sites[k][0] for k in keys], float); self.NL = np.array([sites[k][1] for k in keys], float)
        self.G = np.array([r["E"] + r["gtr"] for r in R]) + a_ * self.cs + b_ * self.pb + c_ + self.wA * self.S
        self.kind = np.array([r["kind"] for r in R]); self.d = np.array([r.get("d") or np.nan for r in R], float)
        self.cube = np.array([bool(r.get("cube")) for r in R])
        self.cs_centred = np.array([k in csc or any(p.split(">")[1] in {c[:6] for c in csc} for p in (St[k].get("pairs") or []))
                                    for k in keys])
        # steps (oriented to add material) and sources (root steps, Cs-centred entries)
        self.package = package
        self.mono = np.array([i for i, v in enumerate(P.N) if (v[0], v[1], v[2], v[3]) == (1, 1, 3, 0)])   # Cs[PbBr3].L_n.A_n
        edges = list(g["edges"]); known = set(ix) | set(PN)
        if package:                                                  # monomer steps: a CsBr and a PbBr2 step in a row
            add = {(1, 0): {}, (0, 1): {}}; have = set()
            for ea, eb, dc, dp, *_ in edges:
                if not {ea, eb} <= known:
                    continue
                have.add((ea, eb)); have.add((eb, ea))
                if (dc, dp) in ((-1, 0), (0, -1)):
                    ea, eb, dc, dp = eb, ea, -dc, -dp
                if (dc, dp) in add:
                    add[(dc, dp)].setdefault(ea, set()).add(eb)
            mono = {(a_k, b_k) for x, y in (((1, 0), (0, 1)), ((0, 1), (1, 0))) for a_k, mid in add[x].items()
                    for c_k in mid for b_k in add[y].get(c_k, ())}
            mono = sorted(e for e in mono if e not in have and e[0] != e[1])
            edges += [[a_k, b_k, 1, 1, -1, "mono", "mono"] for a_k, b_k in mono]
        self.n_mono = 0

        def carrier(typ, dc, dp):
            if typ == "iso":
                return CAR_NONE
            if typ == "mono":
                return CAR_MON
            if typ in ("PbBr2", "swap"):
                return CAR_PB
            if typ == "both":
                return CAR_MON if package else CAR_MIN
            if typ == "CsBr" or dc > 0:
                return CAR_MON if package and cs_by_monomer else CAR_CS
            return CAR_PB
        A, B, CAR, SRC = [], [], [], []
        for ea, eb, dc, dp, *_, typ in edges:
            if not ({ea, eb} <= known) or {ea, eb} <= set(PN):
                continue
            if typ == "loss" or (typ == "swap" and dp < 0):
                ea, eb, dc, dp = eb, ea, -dc, -dp
            car = carrier(typ, dc, dp); self.n_mono += typ == "mono"
            if ea in pnix:
                SRC.append((ix[eb], car, 0, pnix[ea]))             # 0: pool node + carrier -> state
            elif eb in pnix:
                SRC.append((ix[ea], car, 2, pnix[eb]))             # 2: state + carrier -> pool node (unit loss steps)
            else:
                A.append(ix[ea]); B.append(ix[eb]); CAR.append(car)
        dots_cs = [k for k in csc if St[k]["kind"] == "dot"]; pmin = min(St[k]["pb"] for k in dots_cs)
        self.entry = [ix[k] for k in dots_cs if St[k]["pb"] == pmin]
        if entry:
            SRC += [(j, CAR_MIN, 1, 0) for j in self.entry]         # 1: from the pool at c0
        self.a, self.b, self.car = np.array(A), np.array(B), np.array(CAR)
        self.src = np.array(SRC, int).reshape(-1, 4)
        self.grows = np.zeros(self.n, bool); self.grows[self.a] = True

    # ---------------------------------------------------------------- prefactors
    def prefactors(self, c):
        """nu of every step and source (1/s at c0 = 1 M): the carrier's collisions with the parent's vdW surface in
        series with diffusion to it (Stokes-Einstein); iso steps s_iso kT/h. Root sources: the root's surface."""
        eta = float(c["eta_mPas"]) * 1e-3
        R = np.sqrt(np.maximum(self.S, 1.0) / (4 * math.pi)) * 1e-10
        D = KB_J * T / (6 * math.pi * eta * R)
        rs = float(c["r_carrier_A"]) * 1e-10; ds = KB_J * T / (6 * math.pi * eta * rs)
        v = math.sqrt(KB_J * T / (2 * math.pi * float(c["m_carrier_amu"]) * AMU))

        def nu(S_A2, R_, D_):
            k_d = 4 * math.pi * (D_ + ds) * (R_ + rs) * NA * 1e3
            k_r = S_A2 * 1e-20 * v * NA * 1e3
            return float(c["s_nu"]) / (1.0 / k_r + 1.0 / k_d)
        nu_st = np.where(self.car == CAR_NONE, float(c["s_iso"]) * KB_EV * T / H_EV, nu(self.S[self.a], R[self.a], D[self.a]))
        j, nd = self.src[:, 0], self.src[:, 3]
        Sn = self.S_node[nd]; Rn = np.sqrt(Sn / (4 * math.pi)) * 1e-10; Dn = KB_J * T / (6 * math.pi * eta * Rn)
        nu_src = np.where(self.src[:, 2] == 0, nu(Sn, Rn, Dn), nu(self.S[j], R[j], D[j]))
        return nu_st, nu_src

    # ---------------------------------------------------------------- pool and rates
    def pool_state(self, v):
        """Free species at v = lambda / kT (Cs, Pb, X, L): concentrations, free element totals, C_Cs, C_Pb, root."""
        P = self.pool
        lam = np.zeros(6); lam[P.use] = np.asarray(v) * KT
        c = np.exp(np.clip(-(P.G - P.N @ lam) / KT, -700, 700))
        free = P.N[:, P.use].T @ c
        conc = dict(zip(P.names, c))
        c_node = np.array([c[i].sum() for i in self.node_sp]); c_root = float(c_node[0])
        return {"lam": lam, "c": c, "free": free, "C_Cs": free[0], "C_Pb": free[1], "C_mon": float(c[self.mono].sum()),
                "c_root": c_root, "c_node": c_node,
                "theta": P.theta(lam), "mu_CsBr": lam[0] + lam[2], "mu_PbBr2": lam[1] + 2 * lam[2]}

    def rates(self, pl, nu, nu_src):
        om = self.G - self.cs * pl["mu_CsBr"] - self.pb * pl["mu_PbBr2"] + self.pool.omega_shell(pl["lam"], self.NX, self.NL)
        w = -KT * np.log(np.maximum([pl["C_Cs"], pl["C_Pb"], min(pl["C_Cs"], pl["C_Pb"]), pl["C_mon"]], 1e-300))
        wsel = lambda car: np.where(car == CAR_NONE, 0.0, w[np.clip(car, 0, 3)])  # noqa: E731
        oa, ob = om[self.a], om[self.b]
        top = np.maximum(oa + wsel(self.car), ob)
        kf = nu * np.exp(np.minimum(-(top - oa) / KT, 0.0)); kr = nu * np.exp(np.minimum(-(top - ob) / KT, 0.0))
        j, car, frm, nd = self.src.T
        rt = frm != 1                                       # pool-node sources (0: node + carrier, 2: state + carrier)
        cn = np.maximum(pl["c_node"][nd], 1e-300)
        o0 = np.where(rt, -KT * np.log(cn), 0.0)            # the source's Omega (pool node / pool at c0)
        c0 = np.where(rt, cn, 1.0)
        t_ = np.where(frm == 2, np.maximum(om[j] + wsel(car), o0), np.maximum(o0 + wsel(car), om[j]))
        s_f = nu_src * c0 * np.exp(np.minimum(-(t_ - o0) / KT, 0.0))
        s_r = nu_src * np.exp(np.minimum(-(t_ - om[j]) / KT, 0.0))
        return {"kf": kf, "kr": kr, "s_f": s_f, "s_r": s_r, "Omega": om}

    # ---------------------------------------------------------------- matrix (CdSe code)
    def _pattern(self):
        n, a, b, j, d = self.n, self.a, self.b, self.src[:, 0], np.arange(self.n)
        key, slot = np.unique(np.concatenate([a, b, a, b, j, d]) * n + np.concatenate([b, a, a, b, j, d]), return_inverse=True)
        self._indices = (key % n).astype(np.int32)
        self._indptr = np.searchsorted(key // n, np.arange(n + 1)).astype(np.int32)
        self._slot, self._diag = slot[:-n], slot[-n:]

    def matrix(self, r):
        n = self.n
        if not hasattr(self, "_slot"):
            self._pattern()
        data = np.concatenate([r["kf"], r["kr"], -r["kf"], -r["kr"], -r["s_r"]])
        M = sp.csc_matrix((np.bincount(self._slot, weights=data, minlength=len(self._indices)), self._indices,
                           self._indptr), shape=(n, n))
        s = np.bincount(self.src[:, 0], weights=r["s_f"], minlength=n)
        return M, s

    def system(self, M, dt):
        data = -dt * M.data
        data[self._diag] += 1.0
        return sp.csc_matrix((data, self._indices, self._indptr), shape=M.shape)

    def fluxes(self, r, N):
        return r["kf"] * N[self.a] - r["kr"] * N[self.b], r["s_f"] - r["s_r"] * N[self.src[:, 0]]


class _Solver:
    """Sparse LU of I - dt M (CdSe code): MUMPS if installed, else SuperLU; kept for solves with the same matrix."""

    def __init__(self, n):
        self.A, self.lu, self.n_lu, self.mumps, self._analysed = None, None, 0, None, False
        if os.environ.get("QDW_LU", "mumps").lower() != "superlu":
            try:
                import mumps
                self.mumps = mumps.Context()
            except ImportError:
                pass
        self.backend = "MUMPS" if self.mumps is not None else "SuperLU"

    def factor(self, A):
        self.A, self.lu = A, None; self.n_lu += 1
        if self.mumps is not None:
            try:
                self.mumps.set_matrix(A)
                if not self._analysed:
                    self.mumps.mumps_instance.icntl[6] = 0
                    self.mumps.analyze(ordering="metis"); self._analysed = True
                self.mumps.factor(reuse_analysis=True)
                return
            except Exception:                                           # noqa: BLE001
                pass
        self.lu = splu(A, permc_spec="MMD_AT_PLUS_A", options={"SymmetricMode": True})

    def solve(self, A, b):
        if A is not self.A:
            self.factor(A)
        return self.lu.solve(b) if self.lu is not None else self.mumps.solve(b)


def simulate(net: Network, cond: dict | None = None, log=None) -> dict:
    c = {**DEFAULTS, **(cond or {})}
    tot = np.array([c["cs"], c["pb"], c["cs"], c["L"]] + ([c["acid_per_cs"] * c["cs"]] if net.pool.acid else []), float)
    nu, nu_src = net.prefactors(c)
    P = net.pool; Nel = P.N[:, P.use]; nv = len(P.use)
    if not hasattr(P, "G0"):
        P.G0 = P.G.copy()
    P.G = P.G0.copy(); P.G[net.mono] += float(c["dg_mono"])
    d_core = np.array([net.cs[net.b] - net.cs[net.a], net.pb[net.b] - net.pb[net.a]])   # what a step takes from the pool
    j_src = net.src[:, 0]; core_src = np.array([net.cs[j_src], net.pb[j_src]])          # a source takes the whole state
    t0, t_end = float(c["t_start"]), float(c["t_end"])
    t_out = list(np.geomspace(t0, t_end, int(c["n_out"])))
    sol0 = P.solve(tot)                                                  # the pool alone
    u = sol0[5] / KT
    N = np.zeros(net.n); t = 0.0; solver = _Solver(net.n)
    out = {"cond": c, "t": [], "mu_CsBr": [], "mu_PbBr2": [], "C_Cs": [], "C_Pb": [], "C_mon": [], "c_root": [], "theta_X": [], "theta_L": [],
           "Cs_in_dots": [], "Pb_in_dots": [], "n_dots": [], "pb_mean": [], "pb_std": [], "cs_centred": [], "cubes": [],
           "top": [], "N": [], "v": [], "steps": 0, "wall_s": 0.0, "stopped": None,
           "model": {"w_A": net.wA, "F_vib": [float(x) for x in net.fvib], "g_site": P.g, "theta_max": P.tmax,
                     "states": net.n, "steps": len(net.a), "sources": len(net.src),
                     "package": net.package, "monomer_steps": int(net.n_mono),
                     "monomer_species": [P.names[i] for i in net.mono]}}
    diag = {"newton": 0, "backtrack": 0, "failed": 0, "rejected": 0}
    w0 = time.time()

    def assemble(v):
        pl = net.pool_state(v); r = net.rates(pl, nu, nu_src)
        return (pl, r, *net.matrix(r))

    def moved(r, N1):
        J, js = net.fluxes(r, N1)
        return d_core @ J + core_src @ js

    def shells(pl, N1):
        th = pl["theta"]
        return np.array([th["X"] * (N1 @ net.NX), th["L"] * (N1 @ net.NL)] + [0.0] * (nv - 4))

    def solve(v, dt):
        pl, r, M, s = assemble(v)
        A = net.system(M, dt)
        N1 = solver.solve(A, N + dt * s)
        core = np.array([net.cs @ N, net.pb @ N]) + dt * moved(r, N1)
        held = np.concatenate([core, shells(pl, N1)])
        F = (pl["free"] + held - tot) / tot
        return {"F": F, "N": N1, "pl": pl, "r": r, "A": A, "M": M, "s": s}

    def jacobian(st, v, dt):
        pl, r, N1 = st["pl"], st["r"], st["N"]
        J = (Nel.T * pl["c"]) @ Nel / tot[:, None]                     # d free_e / d v_q = sum_s n_se n_sq c_s
        for q in range(nv):
            h = np.zeros(nv); h[q] = 1e-6
            plh, rh, Mh, sh = assemble(v + h)
            dN = solver.solve(st["A"], dt * (((Mh - st["M"]) @ N1) + (sh - st["s"])) / 1e-6)
            dr = {k: (rh[k] - r[k]) / 1e-6 for k in ("kf", "kr", "s_f", "s_r")}
            d_core = dt * (moved(dr, N1) + moved({**r, "s_f": np.zeros_like(r["s_f"])}, dN))
            d_sh = (shells(plh, N1) - shells(pl, N1)) / 1e-6 + shells(pl, dN)
            J[:, q] += np.concatenate([d_core, d_sh]) / tot
        return J

    def record(t_, N_, pl):
        nd = float(N_.sum()); pbw = N_ * net.pb; sw = max(pbw.sum(), 1e-300)
        out["t"].append(t_); out["mu_CsBr"].append(float(pl["mu_CsBr"])); out["mu_PbBr2"].append(float(pl["mu_PbBr2"]))
        out["C_Cs"].append(float(pl["C_Cs"])); out["C_Pb"].append(float(pl["C_Pb"])); out["C_mon"].append(float(pl["C_mon"]))
        out["c_root"].append(float(pl["c_root"]))
        out["theta_X"].append(float(pl["theta"]["X"])); out["theta_L"].append(float(pl["theta"]["L"]))
        out["Cs_in_dots"].append(float(net.cs @ N_ / tot[0])); out["Pb_in_dots"].append(float(net.pb @ N_ / tot[1]))
        out["n_dots"].append(nd)
        m = float(pbw.sum() / nd) if nd > 0 else 0.0
        out["pb_mean"].append(m); out["pb_std"].append(float(math.sqrt(max((N_ * (net.pb - m) ** 2).sum() / nd, 0))) if nd > 0 else 0.0)
        out["cs_centred"].append(float(pbw[net.cs_centred].sum() / sw)); out["cubes"].append(float(pbw[net.cube].sum() / sw))
        top = np.argsort(-pbw)[:8]
        out["top"].append([[net.keys[i], int(net.cs[i]), int(net.pb[i]), str(net.kind[i]), float(pbw[i] / sw)] for i in top])
        out["N"].append(N_.astype(np.float32)); out["v"].append((pl["lam"][P.use] / KT).tolist())
        if log:
            log(f"t {t_:9.3e} s  Pb in dots {out['Pb_in_dots'][-1]:.3f}  Cs in dots {out['Cs_in_dots'][-1]:.3f}  dots {nd:.3g} M  "
                f"<Pb> {m:6.1f}  Cs-centred {out['cs_centred'][-1]:.2f}  cubes {out['cubes'][-1]:.2f}  thX {out['theta_X'][-1]:.2f}  "
                f"({out['steps']} steps, {solver.n_lu} LU, {time.time() - w0:.0f} s)")

    pl_acc = net.pool_state(u)
    dt, tries, dudt = t0 * 1e-3, 0, None
    while t_out:
        tries += 1
        why = (f"wall-time limit {c['max_wall_s']:.0f} s" if time.time() - w0 > float(c["max_wall_s"]) else
               f"stalled before t = {t_out[0]:.4g} s" if tries > STALL_TRIES else None)
        if why:
            out["stopped"] = f"{why} (t = {t:.4g} s, dt = {dt:.3g} s, {diag})"
            break
        dt = min(dt, t_out[0] - t)
        v = u + (dudt * dt if dudt is not None else 0.0)
        st = solve(v, dt); ok = False
        for _it in range(30):
            if np.abs(st["F"]).max() < TOL:
                ok = True; break
            diag["newton"] += 1
            try:
                d = -np.linalg.solve(jacobian(st, v, dt), st["F"])
            except np.linalg.LinAlgError:
                break
            d *= min(1.0, NEWTON_MAX / max(np.abs(d).max(), 1e-30))
            lam, better = 1.0, False
            for _ls in range(8):
                st2 = solve(v + lam * d, dt)
                if np.abs(st2["F"]).max() < np.abs(st["F"]).max() * (1 - 0.2 * lam) or np.abs(st2["F"]).max() < TOL:
                    better = True; break
                lam *= 0.3; diag["backtrack"] += 1
            if not better:
                break
            v, st = v + lam * d, st2
        if not ok:
            diag["failed"] += 1; dt *= 0.25; dudt = None
            if dt < 1e-22:
                out["stopped"] = f"the pool does not converge (t = {t:.4g} s, {diag})"; break
            continue
        N1 = np.maximum(st["N"], 0.0)
        ch = float(np.abs(v - u).max())
        nd0, nd1 = N.sum(), N1.sum()
        if nd0 > 0 and net.pb @ N1 > 1e-3 * tot[1]:
            ch = max(ch, abs(math.log(max(nd1, 1e-300) / nd0)))
        if nd0 > 0 and nd1 > 0 and net.pb @ N1 > DOT_SEEN * tot[1]:
            ch = max(ch, CH_MAX * abs(net.pb @ N1 / nd1 - net.pb @ N / nd0) / M_STEP)
        if ch > CH_MAX and dt > t0 * 1e-6:
            diag["rejected"] += 1; dt *= 0.3; continue
        dudt = (v - u) / dt
        t, u, N, pl_acc = t + dt, v, N1, st["pl"]
        out["steps"] += 1
        if t >= t_out[0] * (1 - 1e-12):
            record(t, N, pl_acc); t_out.pop(0); tries = 0
        dt *= min(3.0, max(1.1, 0.5 * CH_MAX / max(ch, 1e-6)))
    out["lu"] = solver.n_lu; out["lu_backend"] = solver.backend; out["diag"] = diag; out["wall_s"] = time.time() - w0
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    for k, v in DEFAULTS.items():
        if isinstance(v, bool) and v:
            ap.add_argument(f"--no-{k.replace('_', '-')}", dest=k, action="store_false")
        elif isinstance(v, bool):
            ap.add_argument(f"--{k.replace('_', '-')}", dest=k, action="store_true")
        else:
            ap.add_argument(f"--{k.replace('_', '-')}", dest=k, type=type(v), default=v)
    ap.add_argument("--json")
    a = ap.parse_args(argv)
    cond = {k: getattr(a, k) for k in DEFAULTS}
    net = Network(entry=cond["entry"], acid=cond["acid_per_cs"] > 0, units=cond["units"], package=cond["package"],
                  cs_by_monomer=cond["cs_by_monomer"])
    print(f"{net.n} states, {len(net.a)} steps ({net.n_mono} monomer), {len(net.src)} sources; w_A {net.wA * 1e3:.2f} meV/A2, "
          f"F_vib {np.round(net.fvib, 4).tolist()}", flush=True)
    res = simulate(net, cond, log=lambda s: print(s, flush=True))
    print(f"{res['steps']} steps, {res['lu']} LU, {res['wall_s']:.1f} s" + (f"; stopped: {res['stopped']}" if res["stopped"] else ""))
    if a.json:
        Path(a.json).write_text(json.dumps({k: v for k, v in res.items() if k != "N"}, default=float))
    return 0


if __name__ == "__main__":
    sys.exit(main())
