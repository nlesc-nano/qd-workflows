"""Layer-step states between the Wulff dots of the CsPbBr3 dense scan (p2: enum_cuts_pvk.py, scan_pvk.py,
lineage_pvk.py). A dot-to-dot step adds one lattice plane on every plane of one family ({100}: 6 planes, {110}: 12,
{111}: 8). The states in between have the new layer on only some planes of the family, the other planes where the
parent cut has them. As for the CdSe map extension (map_extension/partial.py):
- one family per step, the one with the fewest states;
- {100} and {111}: every subset of the planes that is distinct under Oh (8 and 20 states);
- {110}: one filling order, the new layer growing as one connected patch (11 states);
- one pair of cuts per step, the tightest (fewest atoms).
Each state is built with QD_builder as scan_pvk.py builds a cut (same preset, centre, positive-q-mode remove), with
the 26 planes given one by one (facets with scope: facet, distances in A, -r = the smallest distance).

python steps_pvk.py gen cuts.json rows.jsonl lineage.json tasks.json [nproc]   steps, states, unique lattice cuts
python steps_pvk.py check cuts.json rows.jsonl N outdir                N Wulff cuts by the plane route: same key?
python steps_pvk.py build tasks.json outdir nproc [i/n] [dots.json]    QD_builder on every state (restartable)
python steps_pvk.py collect tasks.json outdir dots.json prefix         unique new states, chains, counts
(QDB = QD_builder checkout with its src on PYTHONPATH; p2 on PYTHONPATH for scan_pvk)"""
import collections
import glob
import hashlib
import itertools
import json
import os
import sys
import tempfile
import time
from multiprocessing import Pool, get_context
from pathlib import Path

import numpy as np

FAM = ["100", "110", "111"]
MARGIN, FAR = 0.3, 6.0
GEN_MMAX = int(os.environ.get("STEPS_GEN_MMAX", "100000"))     # gen: only the steps of parents up to this many Pb
MMAX = int(os.environ.get("STEPS_MMAX", "600"))    # build only the states of parents with at most MMAX Pb (Ivan, 2026-12-08)
CENTRES = {"Pb": (1, 1, 1), "Cs": (0, 0, 0)}
SGN = list(itertools.product((1, -1), repeat=3))
NORMALS = {"100": [tuple(int(v) for v in s * row) for row in np.eye(3, dtype=int) for s in (1, -1)],
           "110": sorted({tuple(sg * v for sg, v in zip(s3, perm)) for perm in itertools.permutations((1, 1, 0))
                          for s3 in SGN}),
           "111": SGN}
OH = [np.diag(sg) @ np.eye(3, dtype=int)[list(perm)] for perm in itertools.permutations(range(3)) for sg in SGN]


def canon(S):
    return min(tuple(sorted(tuple(int(v) for v in M @ np.array(n)) for n in S)) for M in OH)


def subsets(fam):
    """Non-empty proper subsets of the family's planes, one per orbit of Oh."""
    N, seen = NORMALS[fam], {}
    for r in range(1, len(N)):
        for S in itertools.combinations(N, r):
            seen.setdefault(canon(S), S)
    return sorted(seen.values(), key=lambda S: (len(S), S))


def order110():
    """One filling order of the 12 {110} planes: from the first plane, always the plane that shares an edge (normals
    at 60 degrees) with the most planes already moved; ties in the order of NORMALS."""
    N = NORMALS["110"]
    order = [N[0]]
    while len(order) < len(N):
        rest = [n for n in N if n not in order]
        order.append(max(rest, key=lambda n: (sum(int(np.dot(n, q)) == 1 for q in order), -N.index(n))))
    return order


def lattice(C):
    """Per centre: species, the three family projections (as lineage_pvk.py) and the projection on every plane."""
    A = C["a"]; H = A / 2
    RMAX = 2.2 * (C["pbmax"] * A ** 3 * 3 / (4 * np.pi)) ** (1 / 3) + 4.0
    n = int(RMAX / H) + 2
    ax = np.arange(-n, n + 1)
    G = np.array(np.meshgrid(ax, ax, ax, indexing="ij")).reshape(3, -1).T
    odd = (G % 2).sum(1)
    spec = np.full(len(G), "", dtype=object)
    spec[odd == 0], spec[odd == 3], spec[odd == 2] = "Cs", "Pb", "Br"
    G, spec = G[spec != ""], spec[spec != ""]
    out = {}
    for cname, o in CENTRES.items():
        X = (G - np.array(o)) * H
        keep = np.linalg.norm(X, axis=1) <= RMAX
        X, s = X[keep], spec[keep]
        aX = np.sort(np.abs(X), axis=1)
        P = [np.round(aX[:, 2], 4), np.round((aX[:, 2] + aX[:, 1]) / 2 ** 0.5, 4), np.round(aX.sum(1) / 3 ** 0.5, 4)]
        pn = {f: {nn: np.round(X @ np.array(nn) / np.linalg.norm(nn), 4) for nn in NORMALS[f]} for f in FAM}
        code = np.array([{"Cs": 0, "Pb": 1, "Br": 2}[x] for x in s], dtype=np.int16)
        out[cname] = (s, P, pn, G[keep].astype(np.int16), code)
    return out


def cut_key(g, code):
    """Identity of a lattice cut: grid coordinates (units of a/2) and species, canonical over the 48 Oh operations
    and translations (the lexicographically smallest atom moved to the origin)."""
    best = None
    for M in OH:
        Y = g @ M.T
        Y = Y - Y[np.lexsort((Y[:, 2], Y[:, 1], Y[:, 0]))[0]]
        o = np.lexsort((code, Y[:, 2], Y[:, 1], Y[:, 0]))
        h = hashlib.sha1(np.column_stack([Y[o], code[o]]).astype(np.int16).tobytes()).hexdigest()[:20]
        if best is None or h < best:
            best = h
    return best


def key_job(job):
    """job = (id, centre, planes [[normal, distance]]) or (id, centre, None, family thresholds)."""
    s, P, pn, g, code = _L[job[1]]
    m = np.ones(len(s), bool)
    if job[2] is None:
        for q, t in enumerate(job[3]):
            m &= P[q] <= t + 1e-4
    else:
        for nn, h in job[2]:
            m &= pn[FAM[sum(abs(v) for v in nn) - 1]][tuple(nn)] <= h
    sm = s[m]
    return job[0], cut_key(g[m], code[m]), [int((sm == x).sum()) for x in ("Pb", "Cs", "Br")]


def gen(cuts, rows, lineage, out, nproc=1):
    global _L
    C = json.load(open(cuts))
    R = C["rows"]
    key_of, info = {}, {}
    for l in open(rows):
        r = json.loads(l)
        if r.get("status") == "ok" and r.get("key"):
            key_of[r["cut"]] = r["key"]
            info[r["key"]] = (r["m"], r["k"], r["n_atoms"])
    lin = {(a, b) for a, b, _ in json.load(open(lineage))["edges"]}
    index = {(r[0], round(r[1], 3), round(r[2], 3), round(r[3], 3)): i for i, r in enumerate(R)}
    _L = L = lattice(C)
    cand = collections.defaultdict(dict)                    # (parent key, child key) -> family -> [(i, j, level)]
    for cname in CENTRES:
        s, P, pn, g, code = L[cname]
        for i, r in enumerate(R):
            if r[0] != cname or i not in key_of:
                continue
            e, carve = [r[1], r[2], r[3]], r[4]
            t = [e[q] if carve[q] else 1e9 for q in range(3)]
            for f in range(3):
                if not carve[f]:
                    continue
                others = np.logical_and.reduce([P[q] <= t[q] for q in range(3) if q != f])
                above = P[f][others & (P[f] > e[f] + 1e-4)]
                if not len(above):
                    continue
                lev = float(above.min())
                sel = others & (P[f] <= lev)
                j = index.get((cname, *(round(float(P[q][sel].max()), 3) for q in range(3))))
                if j is None or j not in key_of:
                    continue
                a, b = key_of[i], key_of[j]
                if a != b:
                    cand[(a, b)].setdefault(FAM[f], []).append((i, j, lev))
    SUB = {f: subsets(f) for f in ("100", "111")}
    o110 = order110()
    SUB["110"] = [tuple(o110[:q]) for q in range(1, len(o110))]
    NST = {f: len(SUB[f]) for f in FAM}
    print("states per step:", NST, "; all Oh-distinct {110} subsets would be", len(subsets("110")), flush=True)
    steps, states = [], []
    for (a, b), byfam in sorted(cand.items(), key=lambda kv: (info[kv[0][0]][0], info[kv[0][1]][0], kv[0])):
        if info[a][0] > GEN_MMAX:
            continue
        fam = min(sorted(byfam), key=NST.get)
        f = FAM.index(fam)
        nat = lambda v: sum(R[v[0]][5:8]) + sum(R[v[1]][5:8])
        i, j, lev = min(byfam[fam], key=lambda v: (nat(v), v[0], v[1]))
        r = R[i]
        cname, e, carve = r[0], [r[1], r[2], r[3]], r[4]
        far = round(R[j][8] + FAR, 4)
        dp, dc = round(e[f] + MARGIN, 4), round(lev + MARGIN, 4)
        dist = {F: (round(e[q] + MARGIN, 4) if carve[q] else far) for q, F in enumerate(FAM) if q != f}
        sid = len(steps)
        steps.append({"step": sid, "parent": a, "child": b, "family": fam, "families": sorted(byfam),
                      "lineage": (a, b) in lin, "m_parent": info[a][0], "k_parent": info[a][1],
                      "n_parent": info[a][2], "m_child": info[b][0], "k_child": info[b][1], "n_child": info[b][2],
                      "centre": cname, "cut_parent": i, "cut_child": j, "d_parent": dp, "d_child": dc, "states": []})
        for q, S in enumerate(SUB[fam]):
            planes = [[list(nn), float((dc if nn in S else dp) if F == fam else dist[F])]
                      for F in FAM for nn in NORMALS[F]]
            states.append({"step": sid, "sub": q, "centre": cname, "n_moved": len(S), "planes": planes})
    print(f"{len(steps)} dot-to-dot steps, {sum(x['lineage'] for x in steps)} of them lineage edges; "
          f"{len(states)} states before merging", flush=True)
    # identity of every state's lattice cut and of every Wulff cut of the scan
    jobs = [(("s", q), st["centre"], st["planes"]) for q, st in enumerate(states)]
    top = max(x["m_child"] for x in steps)
    wcuts = [i for i in key_of if R[i][5] <= top]
    jobs += [(("w", i), R[i][0], None, [R[i][1], R[i][2], R[i][3]]) for i in wcuts]
    t0 = time.time()
    with get_context("fork").Pool(nproc) as pool:
        res = dict((r[0], r[1:]) for r in pool.imap_unordered(key_job, jobs, chunksize=20))
    print(f"cut keys of {len(jobs)} cuts in {time.time() - t0:.0f} s", flush=True)
    wulff = {res[("w", i)][0]: key_of[i] for i in wcuts}
    uniq = {}
    cnt = collections.Counter()
    for q, st in enumerate(states):
        ck, comp = res[("s", q)]
        sp = steps[st["step"]]
        rec = {"sub": st["sub"], "n_moved": st["n_moved"], "cut_key": ck, "cut": comp}
        if ck in wulff:
            rec["is"] = wulff[ck]; cnt["= a Wulff dot"] += 1
        else:
            t = uniq.get(ck)
            if t is None:
                t = uniq[ck] = {"cut_key": ck, "centre": st["centre"], "planes": st["planes"], "cut": comp,
                                "m_parent": sp["m_parent"], "lineage": False, "families": [], "steps": []}
            else:
                cnt["= another step state"] += 1
            t["lineage"] |= sp["lineage"]
            t["m_parent"] = min(t["m_parent"], sp["m_parent"])
            t["families"] = sorted(set(t["families"]) | {sp["family"]})
            t["steps"].append([st["step"], st["sub"]])
        sp["states"].append(rec)
    tasks = sorted(uniq.values(), key=lambda t: (t["m_parent"], sum(t["cut"]), t["cut_key"]))
    for q, t in enumerate(tasks):
        t["tid"] = q
    json.dump({"steps": steps, "tasks": tasks, "order110": [list(n) for n in o110]}, open(out, "w"))
    print(f"{len(states)} states: {cnt['= a Wulff dot']} are Wulff dots of the scan, {cnt['= another step state']} "
          f"repeat another state, {len(tasks)} unique new lattice cuts")
    bins = [1, 9, 28, 65, 126, 201, 401, 601, 1001, 1501, 2001]
    for name, pick in (("all steps", lambda x: True), ("lineage steps only", lambda x: x["lineage"])):
        st = [x for x in steps if pick(x)]
        tk = [t for t in tasks if pick(t)]
        print(f"\n{name}: {len(st)} steps ({ {F: sum(x['family'] == F for x in st) for F in FAM} }), "
              f"{sum(len(x['states']) for x in st)} states before merging, {len(tk)} unique new")
        print("  parent m     steps  unique states  atoms (lattice cut) median    max    sum atoms")
        for lo, hi in zip(bins[:-1], bins[1:]):
            t = [sum(x["cut"]) for x in tk if lo <= x["m_parent"] < hi]
            if t:
                print(f"  {lo:4d}-{hi - 1:4d} {sum(lo <= x['m_parent'] < hi for x in st):7d} {len(t):10d} "
                      f"{int(np.median(t)):16d} {max(t):6d} {sum(t):12d}")


# ---- builds ----
_R = {}


def init(xyz, skip=()):
    global _SP, _GL, _TMP, _XYZ, _SKIP
    import builder.scripts.generate_library as GL
    import scan_pvk as SP
    main = GL.builder_main
    GL.builder_main = lambda argv: main(list(argv) + ["-r", f"{_R['r']:.6f}"])
    _SP, _GL, _TMP, _XYZ, _SKIP = SP, GL, Path(tempfile.mkdtemp(prefix="pvkstep_")), Path(xyz), set(skip)


def work(task):
    t0 = time.time()
    row = {k: v for k, v in task.items() if k not in ("planes", "steps")}
    row["planes"] = task["planes"]                     # the recipe: (hkl, distance in A) per plane
    try:
        recipe = dict(_SP.PRESET, construction_origin={"center_on_species": task["centre"]},
                      facets=[{"hkl": list(pl[0]), "gamma": float(pl[1]), "scope": "facet"} for pl in task["planes"]])
        _R["r"] = min(float(pl[1]) for pl in task["planes"])
        res = _GL._build(_SP.CIF, recipe, "remove", _TMP / f"b{task.get('tid', task.get('cut'))}")
        if res is None or "error" in res:
            row["status"] = str((res or {}).get("error"))[:200]
        else:
            sym, pts = list(res["symbols"]), np.asarray(res["pts"], float)
            row.update(status="ok", n_atoms=len(sym), **_SP.analyse(sym, pts))
            row["key"] = _SP.structure_key(sym, pts)
            if row["key"] and row["key"] not in _SKIP:
                f = _XYZ / f"{row['key']}.xyz"
                if not f.exists():
                    # the construction origin in the frame of the written coordinates: (x - origin) / (a/2) are the
                    # lattice coordinates of this build, in which the task's planes are given
                    o = ((res.get("manifest") or {}).get("facet_geometry") or {}).get("origin_A") or [float("nan")] * 3
                    name = (f"tid {task.get('tid', -1)} origin {o[0]:.6f} {o[1]:.6f} {o[2]:.6f} "
                            f"Cs{row['Cs']}Pb{row['Pb']}Br{row['Br']}Cl{row['Cl']} cut {task.get('cut_key', task.get('cut'))}")
                    f.write_text(f"{len(sym)}\n{name}\n" + "".join(f"{s} {x:.6f} {y:.6f} {z:.6f}\n" for s, (x, y, z) in zip(sym, pts)))
    except Exception as exc:
        row["status"] = f"exception: {type(exc).__name__}: {exc}"[:300]
    row["sec"] = round(time.time() - t0, 2)
    return row


def check(cuts, rows, n, out):
    """N Wulff cuts of the scan by the plane route (every plane at the family distance the scan used)."""
    rows = [json.loads(l) for l in open(rows)]
    rows = [r for r in rows if r.get("status") == "ok" and r.get("key")]
    rng = np.random.default_rng(7)
    rng.shuffle(rows)
    pick, seen, quota = [], set(), collections.Counter()
    for r in sorted(rows, key=lambda r: r["m"] > 400):                     # mostly small and medium dots
        cls = (r["centre"], tuple(r["carve"]))
        if r["key"] in seen or quota[cls] >= max(2, n // 10) or len(pick) >= n:
            continue
        seen.add(r["key"]); quota[cls] += 1; pick.append(r)
    out = Path(out)
    (out / "xyz").mkdir(parents=True, exist_ok=True)
    init(str(out / "xyz"))
    same = 0
    for r in pick:
        planes = [[list(nn), r["fd"][f]] for f in FAM for nn in NORMALS[f]]
        row = work({"cut": r["cut"], "centre": r["centre"], "planes": planes})
        ok = row.get("key") == r["key"]
        same += ok
        print(f"cut {r['cut']:5d} {r['centre']} carve {r['carve']} m {r['m']:5d} k {r['k']:5d} "
              f"{'SAME' if ok else 'DIFFERENT: ' + str({k: row.get(k) for k in ('status', 'Cs', 'Pb', 'Br', 'Cl')})}"
              f" ({row['sec']} s)", flush=True)
    print(f"{same} of {len(pick)} identical to the scan's dot")


def build(tasks, out, nproc, part="0/1", dots=None):
    out = Path(out)
    (out / "xyz").mkdir(parents=True, exist_ok=True)
    i, n = map(int, part.split("/"))
    T = json.load(open(tasks))["tasks"]
    skip = [d["key"] for d in json.load(open(dots))] if dots else []
    rows_f = out / f"rows_{i}of{n}.jsonl"
    done = {json.loads(l)["tid"] for l in rows_f.read_text().splitlines()} if rows_f.exists() else set()
    todo = sorted((t for t in T[i::n] if t["tid"] not in done and t["m_parent"] <= MMAX), key=lambda t: -sum(t["cut"]))
    print(f"{len(T)} tasks, parents up to {MMAX} Pb, part {part}: {len(todo)} to do, np={nproc}", flush=True)
    t0 = time.time()
    with open(rows_f, "a") as fh, Pool(nproc, initializer=init, initargs=(str(out / "xyz"), skip), maxtasksperchild=50) as pool:
        for k, row in enumerate(pool.imap_unordered(work, todo, chunksize=1), 1):
            fh.write(json.dumps(row) + "\n")
            if k % 200 == 0:
                fh.flush()
                print(f"{k}/{len(todo)} {time.time() - t0:.0f} s", flush=True)
    print(f"done {len(todo)} in {time.time() - t0:.0f} s", flush=True)


def collect(tasks, out, dots, prefix):
    """Builder outcome of the unique lattice cuts: <prefix>_states.json (one row per built state)."""
    T = json.load(open(tasks))
    rows = {}
    for f in sorted(glob.glob(str(Path(out) / "rows_*.jsonl"))):
        for l in open(f):
            r = json.loads(l)
            rows[r["tid"]] = r
    wulff = {d["key"] for d in json.load(open(dots))}
    cnt, U, seen = collections.Counter(), [], {}
    for t in T["tasks"]:
        r = rows.get(t["tid"])
        if t["m_parent"] > MMAX:
            cnt[f"parent above {MMAX} Pb, not built"] += 1
        elif r is None:
            cnt["not built"] += 1
        elif r.get("status") != "ok" or not r.get("key"):
            cnt["failed: " + (r.get("status", "?") if r.get("status") != "ok" else "no Pb")[:60]] += 1
        else:
            cnt["built"] += 1
            cnt["charged"] += bool(r["Q"])
            if r["key"] in wulff:
                cnt["the builder turns it into a Wulff dot"] += 1
            elif r["key"] in seen:
                cnt["the builder turns it into another step state"] += 1
            else:
                seen[r["key"]] = 1
                U.append({"key": r["key"], "cut_key": t["cut_key"], "m": r["m"], "k": r["k"], "n": r["n_atoms"],
                          "Q": r["Q"], "Cs": r["Cs"], "Pb": r["Pb"], "Br": r["Br"], "Cl": r["Cl"],
                          "PbCN": r.get("PbCN"), "m_parent": t["m_parent"], "lineage": t["lineage"],
                          "families": t["families"], "steps": t["steps"]})
    json.dump(U, open(prefix + "_states.json", "w"))
    print(dict(cnt))
    bins = [1, 9, 28, 65, 126, 201, 401, 601, 1001, 1501, 2001]
    for name, pick in (("all steps", lambda d: True), ("lineage steps only", lambda d: d["lineage"])):
        S = [d for d in U if pick(d)]
        print(f"\n{name}: {len(S)} unique new states; by family "
              f"{dict(collections.Counter('+'.join(d['families']) for d in S))}; with added halide "
              f"{sum(1 for d in S if d['Cl'])}")
        print("  parent m    states  atoms median    max   sum atoms")
        for lo, hi in zip(bins[:-1], bins[1:]):
            n = [d["n"] for d in S if lo <= d["m_parent"] < hi]
            if n:
                print(f"  {lo:4d}-{hi - 1:4d} {len(n):7d} {int(np.median(n)):10d} {max(n):6d} {sum(n):11d}")


if __name__ == "__main__":
    a = sys.argv[2:]
    {"gen": lambda: gen(a[0], a[1], a[2], a[3], int(a[4]) if len(a) > 4 else 1),
     "check": lambda: check(a[0], a[1], int(a[2]), a[3]),
     "build": lambda: build(a[0], a[1], int(a[2]), a[3] if len(a) > 3 else "0/1", a[4] if len(a) > 4 else None),
     "collect": lambda: collect(a[0], a[1], a[2], a[3])}[sys.argv[1]]()
