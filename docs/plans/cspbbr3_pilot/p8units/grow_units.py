"""Unit-by-unit intermediates between small Wulff dots (Ivan, 2026-12-09: at small sizes go from parent to child one
salt unit at a time and cover every composition bin; larger dots keep layer steps and get islands as for CdSe).

Lattice. Every builder dot sits exactly on the cubic CsPbBr3 lattice (a = 5.949 A). In half-lattice units h = a/2:
Pb on (even, even, even), Cs on (odd, odd, odd), Br on sites with exactly one odd coordinate (Pb-Br-Pb midpoints).
The builder's Cl (anions added for charge balance) sit on Br sites and count as Br, as in the map.

Pairs. Every lineage edge (p2/res/lineage.json) whose child has at most PB_MAX Pb, plus root -> Cs1Pb8 (the smallest
Cs-centred dot), so the Cs-centred family is reached from the pool root by units instead of entering from the pool.
The parent is registered in the child's frame by the Oh operation and lattice translation with the largest overlap
of sites (cations first).

States. A state is a set of cation sites S with (parent & child) <= S <= (parent | child) cations: every child-only
cation is added and every parent-only cation removed, one at a time (one CsBr or one PbBr2 per step), so every path
runs monotonically from parent to child. The Pb must form one corner-sharing network (Pb-Pb
across a Br site) and every Cs must touch a Pb. Br: N_Br = N_Cs + 2 N_Pb sites taken from the Br sites next to
the cations, highest score first (3 per Pb neighbour + 1 per Cs neighbour, +0.5 if the site is Br in the parent or the
child dot, then nearest the centre). A state whose cations match a map state (as built) takes that state's Br and key.

Beam. Per composition bin (N_Cs, N_Pb) keep the K highest-scoring distinct states (score = sum of the Br scores:
3 per Pb-Br bond + 1 per Cs-Br contact); states are distinct under Oh and lattice translations (canonical key), so
copies reached from different pairs or frames are one state. Edges: every pair of kept states one unit apart.

python grow_units.py [PB_MAX K] -> units.json (states, edges, pairs), xyz/<key>.xyz"""
import glob
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from ase import Atoms
from ase.io import read, write

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
A_LAT = json.load(open(ROOT / "p2" / "res" / "cuts_1_2000.json"))["a"]; H = A_LAT / 2
PB_MAX = int(sys.argv[1]) if len(sys.argv) > 1 else 32
K = int(sys.argv[2]) if len(sys.argv) > 2 else 3
ROOT_KEY, CS_SEED = "57a3aeab9a73fab9", "f0773ffbc4561045"
OH = [np.diag(s) @ np.eye(3, dtype=int)[list(p)] for p in itertools.permutations(range(3))
      for s in itertools.product((1, -1), repeat=3)]
AX = [np.array(v) for v in ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1))]
CS_BR = [np.array(v) for v in itertools.product((-1, 0, 1), repeat=3) if sorted(map(abs, v)) == [0, 1, 1]]
CS_PB = [np.array(v) for v in itertools.product((-1, 1), repeat=3)]


def lat(path):
    a = read(path); s = np.array(["Br" if e == "Cl" else e for e in a.get_chemical_symbols()])
    pb0 = a.positions[s == "Pb"][0]; L = (a.positions - pb0) / H; R = np.round(L).astype(int)
    assert np.abs(L - R).max() < 0.05, path
    return {e: {tuple(int(v) for v in r) for r in R[s == e]} for e in ("Cs", "Pb", "Br")}


def tf(sites, M, t):
    return {tuple(int(v) for v in M @ np.array(x) + t) for x in sites}


def canon(st, cations_only=False):
    els = ("Cs", "Pb") if cations_only else ("Cs", "Pb", "Br")
    best = None
    for M in OH:
        T = {e: [M @ np.array(x) for x in st[e]] for e in els}
        allp = np.array([p for e in els for p in T[e]])
        t = 2 * np.floor(allp.min(0) / 2).astype(int)
        key = tuple(sorted((e, tuple(int(v) for v in p - t)) for e in els for p in T[e]))
        if best is None or key < best:
            best = key
    return hashlib.sha1(repr(best).encode()).hexdigest()[:16]


def register(par, chi):
    """Oh op + even translation putting the parent into the child's frame with the largest overlap."""
    best = None; com_c = np.mean([np.array(x) for e in chi for x in chi[e]], 0)
    for M in OH:
        P0 = M @ np.array(next(iter(par["Pb"])))
        for c in chi["Pb"] | ({x for x in chi["Cs"]} if False else set()):
            t = np.array(c) - P0
            T = {e: tf(par[e], M, t) for e in par}
            ov = (len(T["Pb"] & chi["Pb"]) + len(T["Cs"] & chi["Cs"]), len(T["Br"] & chi["Br"]))
            com = np.mean([np.array(x) for e in T for x in T[e]], 0)
            sc = (ov, -float(np.linalg.norm(com - com_c)))
            if best is None or sc > best[0]:
                best = (sc, T)
    return best[1]


def connected(cs, pb):
    """The Pb form one corner-sharing network (Pb-Pb across a Br site) and every Cs touches a Pb."""
    if not pb:
        return False
    if any(not any(tuple(np.array(c) + d) in pb for d in CS_PB) for c in cs):
        return False
    start = next(iter(pb)); seen, stack = {start}, [start]
    while stack:
        x = np.array(stack.pop())
        for d in AX:
            n = tuple(x + 2 * d)
            if n in pb and n not in seen:
                seen.add(n); stack.append(n)
    return len(seen) == len(pb)


def assign_br(cs, pb, pref):
    cand = defaultdict(float)
    for p in pb:
        for d in AX:
            cand[tuple(np.array(p) + d)] += 0
    for c in cs:
        for d in CS_BR:
            cand[tuple(np.array(c) + d)] += 0
    cen = np.mean([np.array(x) for x in list(cs) + list(pb)], 0)
    sc = {}
    for b in cand:
        x = np.array(b)
        npb = sum(tuple(x + d) in pb for d in AX)
        ncs = sum(tuple(x + d) in cs for d in CS_BR)
        sc[b] = (3 * npb + ncs + (0.5 if b in pref else 0.0), -float(np.linalg.norm(x - cen)), b)
    n = len(cs) + 2 * len(pb)
    if len(sc) < n:
        return None, None
    chosen = sorted(sc, key=lambda b: sc[b], reverse=True)[:n]
    score = sum(3 * sum(tuple(np.array(b) + d) in pb for d in AX) + sum(tuple(np.array(b) + d) in cs for d in CS_BR)
                for b in chosen)
    return set(chosen), score


def main():
    D = {d["key"]: d for d in json.load(open(ROOT / "p2" / "res" / "dots.json"))}
    Lin = json.load(open(ROOT / "p2" / "res" / "lineage.json"))
    St = {r["key"]: r for r in json.load(open(ROOT / "p5map" / "page" / "data" / "states.json"))}
    xyz = lambda k: (glob.glob(str(ROOT / "p4relax" / "xyz_in" / f"{k}*.xyz")) +              # noqa: E731
                     glob.glob(str(ROOT / "p4relax_steps" / "xyz_in" / f"{k}*.xyz")))[0]
    pairs = [(p, c) for p, c, *_ in Lin["edges"] if D[c]["Pb"] <= PB_MAX] + [(ROOT_KEY, CS_SEED)]
    # map states (as built) up to PB_MAX + 13: cation key -> (map key, Br canonical key)
    mapcat = {}
    for k, r in St.items():
        if r["pb"] <= PB_MAX + 13:
            L = lat(xyz(k)); mapcat.setdefault(canon(L, True), []).append((k, L))
    print(len(pairs), "pairs;", sum(len(v) for v in mapcat.values()), "map states indexed", flush=True)

    states = {}                     # key -> {cs, pb, br (sets), score, map, pairs}
    edges = set(); pair_rows = []
    (HERE / "xyz").mkdir(exist_ok=True)
    for p, c in pairs:
        chi = lat(xyz(c)); par = register(lat(xyz(p)), chi)
        pref = par["Br"] | chi["Br"]
        add_pb, add_cs = chi["Pb"] - par["Pb"], chi["Cs"] - par["Cs"]
        rem_pb, rem_cs = par["Pb"] - chi["Pb"], par["Cs"] - chi["Cs"]

        def make(cs, pb):
            ck = canon({"Cs": cs, "Pb": pb}, True)
            if ck in mapcat:                                   # a map state: its own Br and key
                hits = mapcat[ck]
                k, L = next((h for h in hits if h[0] in (p, c)), hits[0])   # the pair's own dot first
                T = register(L, {"Cs": set(cs), "Pb": set(pb), "Br": set()})      # the map state in this frame
                assert T["Cs"] == set(cs) and T["Pb"] == set(pb)
                return {"key": k, "cs": cs, "pb": pb, "br": frozenset(T["Br"]), "score": None, "map": True}, ck
            br, score = assign_br(cs, pb, pref)
            if br is None:
                return None, ck
            st = {"Cs": cs, "Pb": pb, "Br": br}
            return {"key": canon(st), "cs": cs, "pb": pb, "br": frozenset(br), "score": score, "map": False}, ck

        def moves(cs, pb):
            for x in add_pb - pb:
                yield cs, pb | {x}, "PbBr2"
            for x in add_cs - cs:
                yield cs | {x}, pb, "CsBr"
            for x in rem_pb & pb:
                yield cs, pb - {x}, "-PbBr2"
            for x in rem_cs & cs:
                yield cs - {x}, pb, "-CsBr"

        s0, _ = make(frozenset(par["Cs"]), frozenset(par["Pb"]))
        s0["map"] = True; s0["key"] = p          # the parent dot itself (registered copy)
        frontier = {p: s0}; local = {p: s0}; nstep = len(add_pb) + len(add_cs) + len(rem_pb) + len(rem_cs)
        for step in range(nstep):
            cand = defaultdict(dict)
            for k, s in frontier.items():
                for cs, pb, typ in moves(s["cs"], s["pb"]):
                    if not connected(cs, pb):
                        continue
                    n, _ = make(frozenset(cs), frozenset(pb))
                    if n is None:
                        continue
                    b = (len(cs), len(pb))
                    if n["key"] not in cand[b] or (n["score"] or 0) > (cand[b][n["key"]]["score"] or 0):
                        cand[b][n["key"]] = n
            frontier = {}
            for b, dd in cand.items():
                keep = sorted(dd.values(), key=lambda n: (not n["map"], -(n["score"] or 0), n["key"]))[:K]
                for n in keep:
                    frontier[n["key"]] = n; local[n["key"]] = n
        # edges among this pair's kept states (one unit apart, in this frame)
        bycat = {(s["cs"], s["pb"]): k for k, s in local.items()}
        for k, s in local.items():
            for cs, pb, typ in moves(s["cs"], s["pb"]):
                j = bycat.get((frozenset(cs), frozenset(pb)))
                if j and j != k:
                    edges.add((k, j, typ.lstrip("-") if not typ.startswith("-") else "loss"))
        reached = c in local or any(s["map"] and s["key"] == c for s in local.values())
        for k, s in local.items():
            g = states.setdefault(k, {**s, "pairs": []}); g["pairs"].append(f"{p[:6]}>{c[:6]}")
        pair_rows.append({"parent": p, "child": c, "par": f"Cs{D[p]['Cs']}Pb{D[p]['Pb']}", "chi": f"Cs{D[c]['Cs']}Pb{D[c]['Pb']}",
                          "add_cs": len(add_cs), "add_pb": len(add_pb), "rem_cs": len(rem_cs), "rem_pb": len(rem_pb),
                          "states": len(local), "new": sum(not s["map"] for s in local.values()), "child_reached": reached})
        print(pair_rows[-1], flush=True)
    new = {k: s for k, s in states.items() if not s["map"]}
    for k, s in new.items():
        sym = ["Cs"] * len(s["cs"]) + ["Pb"] * len(s["pb"]) + ["Br"] * len(s["br"])
        X = np.array([list(x) for x in list(s["cs"]) + list(s["pb"]) + list(s["br"])], float) * H
        a = Atoms(sym, positions=X - X.mean(0)); a.info = {"key": k}
        write(HERE / "xyz" / f"{k}.xyz", a)
    out = {"a": A_LAT, "pb_max": PB_MAX, "K": K, "pairs": pair_rows,
           "states": [{"key": k, "cs": len(s["cs"]), "pb": len(s["pb"]), "br": len(s["br"]), "map": s["map"],
                       "score": s["score"], "pairs": s["pairs"]} for k, s in sorted(states.items())],
           "edges": sorted(edges)}
    json.dump(out, open(HERE / "units.json", "w"), indent=0)
    nat = [3 * 0 + len(s["cs"]) + len(s["pb"]) + len(s["br"]) for s in new.values()]
    print(f"{len(states)} states ({len(new)} new, {len(states) - len(new)} map), {len(edges)} edges; "
          f"new atoms: median {int(np.median(nat))}, max {max(nat)}, sum {sum(nat)}")


if __name__ == "__main__":
    main()
