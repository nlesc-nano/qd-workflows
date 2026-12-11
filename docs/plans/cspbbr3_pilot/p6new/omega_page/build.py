"""Data for the network Omega map page: every network state (map + unit-by-unit intermediates) and the pool nodes,
their Omega at a few times of the Akkerman reference run (relaxed energies only), the steps between them, and the
structures (int16 x 100 coordinates, gzip, base64, as the p5map page).

On the rebuilt map (p6new; copy of p6cal/omega_page/build.py with its paths moved).
    python p6new/omega_page/build.py
"""
import base64, gzip, json, sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent; P6N = HERE.parent; ROOT = P6N.parent; P6 = ROOT / "p6cal"
import os; os.environ["PVK_NET"] = str(P6N)      # the rebuilt map (QD_builder c304ac6): graph, sites, surface, states
NEW = ROOT / "p2b" / "map_page" / "data"
sys.path.insert(0, str(P6)); sys.argv = ["x"]
import network_growth_pvk as ng  # noqa: E402

RUN = P6N / "runs_new" / "units_noentry.json"
T_WANT = [1e-12, 1e-4, 2e-2, 10.0]

net = ng.Network(entry=False, acid=True, units=True)
netp = ng.Network(entry=False, acid=True, units=True, package=True)      # with the Cs[PbBr3] monomer steps
LAB = json.load(open(P6N / "labels.json"))
lab = lambda k: [LAB[k]["c"], LAB[k]["p"], LAB[k]["s"], int(LAB[k]["out"] == "PbBr2")]  # noqa: E731
R = json.load(open(RUN))
nu, ns = net.prefactors(ng.DEFAULTS)
St = {r["key"]: r for r in json.load(open(NEW / "states.json"))}
Us = {r["key"]: r for r in json.load(open(ROOT / "p8units" / "units_states.json"))}
PN = list(net.pool_nodes)
keys = list(net.keys) + PN
n = net.n

# times
ti = [int(np.argmin(np.abs(np.log10(np.array(R["t"])) - np.log10(t)))) for t in T_WANT]
times = []
for i in ti:
    pl = net.pool_state(np.array(R["v"][i])); r = net.rates(pl, nu, ns)
    o_node = -ng.KT * np.log(np.maximum(pl["c_node"], 1e-300))
    w = -ng.KT * np.log(np.maximum([pl["C_Cs"], pl["C_Pb"]], 1e-300))
    om = np.concatenate([r["Omega"], o_node])
    times.append({"t": R["t"][i], "om": [round(float(x), 3) for x in om], "w": [round(float(x), 3) for x in w],
                  "lam": [float(x) for x in pl["lam"]],
                  "C_Cs": float(pl["C_Cs"]), "C_Pb": float(pl["C_Pb"]),
                  "mu_CsBr": round(float(pl["mu_CsBr"]), 4), "mu_PbBr2": round(float(pl["mu_PbBr2"]), 4),
                  "pb_mean": R["pb_mean"][i], "Cs_in_dots": R["Cs_in_dots"][i], "Pb_in_dots": R["Pb_in_dots"][i],
                  "top": [[k, f] for k, *_, f in R["top"][i]]})

# steps: network steps plus pool-node sources (frm 0: node + carrier -> state, frm 2: state + carrier -> node)
# each step [a, b, carrier with single salts (-2: no such step), carrier with packages]
def steps(N):
    e = [[int(a), int(b), int(c)] for a, b, c in zip(N.a, N.b, N.car)]
    for j, car, frm, nd in N.src:
        e.append([n + int(nd), int(j), int(car)] if frm == 0 else [int(j), n + int(nd), int(car)])
    return e
assert netp.keys == net.keys
old = {}
for a, b, c in steps(net):
    old.setdefault((a, b), []).append(c)
E = []
for a, b, c in steps(netp):
    o = old.get((a, b))
    E.append([a, b, o.pop(0) if o else -2, c])

# states and structures
recs, chunks, acc, cur = [], {}, 0, 0
shard_cache = {}
def map_struct(k):
    ch = St[k]["ch"]
    if ch not in shard_cache:
        shard_cache[ch] = json.load(open(NEW / f"s{ch:02d}.json"))
    return shard_cache[ch][k]
ORD = {"Cs": 0, "Pb": 1, "Br": 2}
def unit_struct(k):
    L = open(ROOT / "p8units" / "out" / "xyz" / f"{k}.xyz").read().split("\n")
    nat = int(L[0]); at = [l.split() for l in L[2:2 + nat]]
    at.sort(key=lambda a: ORD[a[0]])
    X = np.array([[float(x) for x in a[1:4]] for a in at]); X -= X.mean(0)
    cnt = [sum(a[0] == s for a in at) for s in ("Cs", "Pb", "Br")] + [0]
    q = np.round(X * 100).astype(np.int16)
    return {"c": cnt, "z": base64.b64encode(gzip.compress(q.T.copy().tobytes(), 9)).decode()}

order = sorted(range(len(keys)), key=lambda i: (St.get(keys[i]) or Us[keys[i]])["n"])
ch_of = {}
for i in order:
    k = keys[i]; s = map_struct(k) if k in St else unit_struct(k)
    nat = sum(s["c"])
    if acc > 80000:
        cur += 1; acc = 0
    acc += nat; ch_of[i] = cur; chunks.setdefault(cur, {})[k] = s
for i, k in enumerate(keys):
    src = St.get(k) or Us[k]
    r = {"key": k, "kind": "pool" if i >= n else src["kind"], "cs": src["cs"], "pb": src["pb"], "br": src["br"],
         "n": src["n"], "ch": ch_of[i], "lab": lab(k)}
    if i < n:
        r["S"] = round(float(net.S[i]), 1); r["NX"] = int(net.NX[i]); r["NL"] = int(net.NL[i])
        r["G"] = round(float(net.G[i]), 3)
    else:
        r["sp"] = net.pool_nodes[k]
    if k in St:
        m = St[k]
        for f in ("brbr", "pbpb", "d", "cube", "main", "fam", "xa"):
            if m.get(f) is not None:
                r[f] = m[f]
    else:
        r["pairs"] = Us[k].get("pairs")
    recs.append(r)

out = HERE / "data"; out.mkdir(exist_ok=True)
for c, v in chunks.items():
    json.dump(v, open(out / f"s{c:02d}.json", "w"), separators=(",", ":"))
start = keys.index("14ee88c5134fdceb")
Pl = net.pool
pool = {"names": Pl.names, "N": Pl.N.astype(int).tolist(), "G": [float(x) for x in Pl.G], "use": Pl.use,
        "ref": Pl.ref, "g": Pl.g, "tmax": Pl.tmax, "node_sp": [x.tolist() for x in net.node_sp],
        "fvib": [float(x) for x in net.fvib], "mono": [int(i) for i in net.mono],
        "E_bulk_fu": json.load(open(NEW / "meta.json"))["bulk"]["E_per_fu"]}
for i, k in enumerate(keys[:n]):
    recs[i]["G"] = round(float(net.G[i]), 4)
json.dump({"states": recs, "edges": E, "times": times, "n_net": n, "start": start, "kT": ng.KT, "pool": pool,
           "car": {"none": ng.CAR_NONE, "Cs": ng.CAR_CS, "Pb": ng.CAR_PB, "min": ng.CAR_MIN, "mon": ng.CAR_MON},
           "dotlab": {k: lab(k) for k, r in St.items() if r["kind"] == "dot"},
           "cond": R["cond"], "n_chunks": len(chunks)},
          open(out / "net.json", "w"), separators=(",", ":"))
print(sum(e[2] == -2 for e in E), "monomer steps;", len(recs), "states,", len(E), "steps,", len(chunks), "chunks; times", [round(t["t"], 6) for t in times])
