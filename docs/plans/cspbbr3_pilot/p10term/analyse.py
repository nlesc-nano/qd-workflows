"""Figures and numbers for the termination question, from term.json (python term.py first).
python analyse.py -> summary.json, fig/*.png"""
import collections
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy.stats import spearmanr  # noqa: E402

HERE = Path(__file__).resolve().parent; FIG = HERE / "fig"; FIG.mkdir(exist_ok=True)
D = json.load(open(HERE / "term.json")); S = D["states"]
DM0 = D["E_CsBr"] - D["E_PbBr2"]
C = {"Cs-rich": "#257de0", "Pb-rich": "#f47230", "a = b": "#00b894"}
TXT, GRID = "#191919", "#e6e6e6"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": "#999999", "axes.labelcolor": TXT, "xtick.color": "#666666",
                     "ytick.color": "#666666", "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 150})
cls = lambda r: "Cs-rich" if r["a"] > r["b"] else ("Pb-rich" if r["b"] > r["a"] else "a = b")  # noqa: E731

for r in S:
    r["N"] = r["a"] + r["b"]; r["xPb"] = (r["b"] - r["a"]) / r["N"]; r["c"] = cls(r)
    pc = np.array(r["h_pb_cs"]); r["miss_cs"] = float((pc * (8 - np.arange(9))).sum() / r["b"])
    r["f_sh3"] = r["pb_sh_lt3"] / r["b"]
    pb = np.array([x for x in r["disp"]["pb_br"]]); r["pb_rms"] = float(np.sqrt(pb[:, 1].sum() / pb[:, 0].sum()))
    r["pb_cnchg"] = (r["br_loss"] + r["br_gain"]) / r["b"]
    t = r["fam"]; tot = sum(t[f][1] + t[f][2] for f in t) or 1
    r["top_pb100"] = t["100"][2] / tot; r["top_pb110"] = t["110"][2] / tot; r["top_pb111"] = t["111"][2] / tot
    r["fPb_top"] = sum(t[f][2] for f in t) / tot
out = {"n": collections.Counter(f"{r['kind']} {r['c']} {r['status']}" for r in S), "e_bulk_u": D["e_bulk_u"], "dmu0": DM0}


def de(r, dm=DM0):
    return r["de"] - (r["a"] - r["b"]) / (2 * r["N"]) * (dm - DM0)


# ---- 1. formation energy vs size ----
BINS = [20, 50, 100, 200, 400, 800, 1500, 5000]
fig, axs = plt.subplots(1, 2, figsize=(10, 4), sharey=True)
for ax, kind, ttl in zip(axs, ("dot", "step"), ("Wulff dots (463)", "Layer-step states (3,840)")):
    for c in ("Cs-rich", "Pb-rich", "a = b"):
        for st, fc in (("kept", None), ("removed", "none")):
            q = [r for r in S if r["kind"] == kind and r["c"] == c and r["status"] == st]
            if not q:
                continue
            ax.scatter([r["N"] for r in q], [r["de"] for r in q], s=10 if kind == "dot" else 4, lw=0.6,
                       facecolors=C[c] if fc is None else "none", edgecolors=C[c], alpha=0.85 if kind == "dot" else 0.45,
                       label=f"{c}, {'unchanged' if st == 'kept' else 'rebuilt/dropped'} in new map")
    ax.set_xscale("log"); ax.set_xlabel("a + b  (CsBr + PbBr$_2$ units)"); ax.set_title(ttl, color=TXT, fontsize=10)
    ax.grid(True, color=GRID, lw=0.6); ax.set_ylim(0, 1.0)
axs[0].set_ylabel(r"$\Delta e$ = E$_{form}$/(a+b) − e$_{bulk}$  (eV per unit)")
axs[1].legend(fontsize=7, frameon=False, loc="upper right")
fig.tight_layout(); fig.savefig(FIG / "f1_eform_size.png"); plt.close(fig)

gap = {}
for kind in ("dot", "step"):
    gap[kind] = []
    for lo, hi in zip(BINS[:-1], BINS[1:]):
        q = [r for r in S if r["kind"] == kind and lo <= r["N"] < hi]
        cs = [r for r in q if r["c"] == "Cs-rich"]; pb = [r for r in q if r["c"] == "Pb-rich"]
        if not cs or not pb:
            continue
        f = lambda dm: min(de(r, dm) for r in pb) - min(de(r, dm) for r in cs)  # noqa: E731
        grid = np.linspace(DM0 - 3, DM0 + 1, 2001); v = np.array([f(x) for x in grid])
        i = np.nonzero(np.diff(np.sign(v)))[0]
        gap[kind].append({"bin": [lo, hi], "n_cs": len(cs), "n_pb": len(pb), "gap_best": round(f(DM0), 3),
                          "gap_median": round(float(np.median([r["de"] for r in pb]) - np.median([r["de"] for r in cs])), 3),
                          "xPb_best_pb": round(min(pb, key=lambda r: r["de"])["xPb"], 3),
                          "xPb_best_cs": round(min(cs, key=lambda r: r["de"])["xPb"], 3),
                          "dmu_cross": round(float(grid[i[0]] - DM0), 2) if len(i) else None})
out["gap"] = gap
# kept-only robustness
out["gap_kept"] = {}
for kind in ("dot", "step"):
    out["gap_kept"][kind] = []
    for lo, hi in zip(BINS[:-1], BINS[1:]):
        q = [r for r in S if r["kind"] == kind and lo <= r["N"] < hi and r["status"] == "kept"]
        cs = [r["de"] for r in q if r["c"] == "Cs-rich"]; pb = [r["de"] for r in q if r["c"] == "Pb-rich"]
        if cs and pb:
            out["gap_kept"][kind].append({"bin": [lo, hi], "gap_best": round(min(pb) - min(cs), 3),
                                          "gap_median": round(float(np.median(pb) - np.median(cs)), 3)})

fig, ax = plt.subplots(figsize=(6, 3.6))
for kind, mk, lab in (("dot", "o", "Wulff dots"), ("step", "s", "step states")):
    g = gap[kind]; xs = [np.sqrt(x["bin"][0] * x["bin"][1]) for x in g]
    ax.plot(xs, [x["dmu_cross"] for x in g], marker=mk, color="#6a4ce2" if kind == "dot" else "#999999", lw=1.5, ms=6, label=lab)
ax.axhline(0, color="#666666", lw=0.8, ls="--"); ax.text(22, 0.04, "gas-phase monomer reference", fontsize=8, color="#666666")
ax.set_xscale("log"); ax.set_xlabel("size bin, a + b"); ax.set_ylim(-0.9, 0.2)
ax.set_ylabel(r"$\Delta\mu^* - \Delta\mu_{mono}$ (eV)")
ax.set_title("Shift of μ(CsBr) − μ(PbBr$_2$) at which the best Pb-rich\nand best Cs-rich dot of a size bin tie", fontsize=9, color=TXT)
ax.grid(True, color=GRID, lw=0.6); ax.legend(frameon=False, fontsize=8)
fig.tight_layout(); fig.savefig(FIG / "f2_dmu_cross.png"); plt.close(fig)

# ---- 2. distortion ----
fig, axs = plt.subplots(1, 2, figsize=(10, 4), sharey=True)
for ax, kind, ttl in zip(axs, ("dot", "step"), ("Wulff dots", "Layer-step states")):
    for c in ("Cs-rich", "Pb-rich", "a = b"):
        q = [r for r in S if r["kind"] == kind and r["c"] == c]
        ax.scatter([r["xPb"] for r in q], [r["pb_rms"] for r in q], s=9 if kind == "dot" else 4, color=C[c],
                   alpha=0.8 if kind == "dot" else 0.4, lw=0, label=c)
    ax.axvline(0, color="#999999", lw=0.8); ax.set_xlabel("(b − a)/(a + b)   ← Cs-rich | Pb-rich →")
    ax.set_title(ttl, fontsize=10, color=TXT); ax.grid(True, color=GRID, lw=0.6)
axs[0].set_ylabel("rms displacement of Pb beyond\nuniform contraction (Å)"); axs[0].legend(frameon=False, fontsize=8)
fig.tight_layout(); fig.savefig(FIG / "f3_pb_distortion.png"); plt.close(fig)
out["distortion"] = {}
for kind in ("dot", "step"):
    for c in ("Cs-rich", "Pb-rich"):
        q = [r for r in S if r["kind"] == kind and r["c"] == c]
        out["distortion"][f"{kind} {c}"] = {k: round(float(np.median([r[k] for r in q])), 3) for k in
                                            ("pb_rms", "rms_out", "pb_cnchg", "miss_cs", "f_sh3")}
        out["distortion"][f"{kind} {c}"]["n"] = len(q)

# per-Pb displacement by Cs neighbours and by Br CN (as built)
fig, axs = plt.subplots(1, 2, figsize=(10, 3.6))
for ax, key, n, lab in ((axs[0], "pb_cs", 9, "Cs around the Pb as built (bulk: 8)"), (axs[1], "pb_br", 7, "Br around the Pb as built (bulk: 6)")):
    rows = []
    for kind, col in (("dot", "#257de0"), ("step", "#999999")):
        tot = np.zeros((n, 2))
        for r in S:
            if r["kind"] == kind:
                tot += np.array(r["disp"][key])
        v = [np.sqrt(s / c) if c >= 50 else np.nan for c, s in tot]
        off = -0.2 if kind == "dot" else 0.2
        ax.bar(np.arange(n) + off, v, width=0.38, color=col, label="Wulff dots" if kind == "dot" else "step states")
        rows.append({"kind": kind, "count": tot[:, 0].astype(int).tolist(), "rms": [None if np.isnan(x) else round(float(x), 3) for x in v]})
    out[f"pb_disp_by_{key}"] = rows
    ax.set_xlabel(lab); ax.set_xticks(range(n)); ax.grid(True, axis="y", color=GRID, lw=0.6)
axs[0].set_ylabel("Pb rms displacement (Å)"); axs[0].legend(frameon=False, fontsize=8)
fig.tight_layout(); fig.savefig(FIG / "f4_pb_env.png"); plt.close(fig)

# per-facet top-plane cation displacement
fig, axs = plt.subplots(1, 2, figsize=(10, 3.6), sharey=True)
out["facet_disp"] = {}
for ax, c in zip(axs, ("Cs-rich", "Pb-rich")):
    q = [r for r in S if r["kind"] == "dot" and r["c"] == c]
    for j, (f, labf) in enumerate((("100", "{100}"), ("110", "{110}"), ("111", "{111}"))):
        ncs = sum(r["fam"][f][1] for r in q); npb = sum(r["fam"][f][2] for r in q)
        dcs = np.sqrt(sum(r["fam"][f][3] for r in q) / max(ncs, 1)); dpb = np.sqrt(sum(r["fam"][f][4] for r in q) / max(npb, 1))
        out["facet_disp"][f"{c} {f}"] = {"Cs_top": [ncs, round(float(dcs), 3)], "Pb_top": [npb, round(float(dpb), 3)]}
        for off, val, nn, col in ((-0.2, dcs, ncs, "#257de0"), (0.2, dpb, npb, "#f47230")):
            if nn >= 50:
                ax.bar(j + off, val, width=0.38, color=col)
                ax.text(j + off, val + 0.03, f"{nn}", ha="center", fontsize=7, color="#666666")
    ax.set_xticks(range(3)); ax.set_xticklabels(["{100}", "{110}", "{111}"]); ax.set_title(f"{c} Wulff dots", fontsize=10, color=TXT)
    ax.grid(True, axis="y", color=GRID, lw=0.6)
axs[0].set_ylabel("rms displacement of the\noutermost-plane cations (Å)")
from matplotlib.patches import Patch  # noqa: E402
axs[1].legend(handles=[Patch(color="#257de0", label="Cs in the outer plane"), Patch(color="#f47230", label="Pb in the outer plane")], frameon=False, fontsize=8)
fig.tight_layout(); fig.savefig(FIG / "f5_facet_disp.png"); plt.close(fig)

# ---- 3. fixed composition (reference-free) ----
groups = collections.defaultdict(list)
for r in S:
    groups[(r["a"], r["b"])].append(r)
keys = [k for k, v in groups.items() if len(v) >= 2]
NAMES = ["Pb instead of Cs on top of {100}", "Pb instead of Cs on top of {110}", "Pb instead of Cs on top of {111}",
         "Pb sharing < 3 corners"]


def X(r):
    t = r["fam"]
    return [t["100"][2] - t["100"][1], t["110"][2] - t["110"][1], t["111"][2] - t["111"][1], r["pb_sh_lt3"]]


def fe(ks, sel=lambda r: True):
    A, y = [], []
    for k in ks:
        v = [r for r in groups[k] if sel(r)]
        if len(v) < 2:
            continue
        M = np.array([X(r) for r in v], float); e = np.array([r["E"] for r in v])
        A += list(M - M.mean(0)); y += list(e - e.mean())
    A, y = np.array(A), np.array(y); c = np.linalg.lstsq(A, y, rcond=None)[0]
    return c, 1 - ((y - A @ c) ** 2).sum() / (y ** 2).sum(), len(y)


c0, R2, nfe = fe(keys)
rng = np.random.default_rng(1); B = np.array([fe([keys[i] for i in rng.choice(len(keys), len(keys))])[0] for _ in range(300)])
ck, R2k, nk = fe(keys, lambda r: r["status"] == "kept")
# half difference: each coefficient multiplies (Pb_top - Cs_top); swapping one Cs for one Pb changes it by 2
out["fixed_comp"] = {"n_states": nfe, "n_groups": len(keys), "R2": round(float(R2), 3),
                     "coef_per_swap": {n: [round(float(2 * c), 3), round(float(2 * s), 3)] for n, c, s in zip(NAMES, c0, B.std(0))},
                     "kept_only": {"n": nk, "R2": round(float(R2k), 3), "coef_per_swap": {n: round(float(2 * c), 3) for n, c in zip(NAMES, ck)}}}
out["fixed_comp"]["coef_per_swap"][NAMES[3]] = [round(float(c0[3]), 3), round(float(B.std(0)[3]), 3)]
out["fixed_comp"]["kept_only"]["coef_per_swap"][NAMES[3]] = round(float(ck[3]), 3)
fig, ax = plt.subplots(figsize=(6.5, 3.2))
vals = [out["fixed_comp"]["coef_per_swap"][n] for n in NAMES]
ax.barh(range(4), [v[0] for v in vals], xerr=[v[1] for v in vals], color=["#f47230", "#f47230", "#f47230", "#6a4ce2"], height=0.55,
        error_kw={"ecolor": "#666666", "lw": 1})
for i, v in enumerate(vals):
    ax.text(max(v[0], 0) + v[1] + 0.02, i, f"{v[0]:+.2f} eV", va="center", fontsize=8, color=TXT)
ax.set_yticks(range(4)); ax.set_yticklabels(["Cs → Pb in the top {100} plane", "Cs → Pb in the top {110} plane",
                                              "Cs → Pb in the top {111} plane", "one Pb sharing < 3 corners"], fontsize=9)
ax.invert_yaxis(); ax.axvline(0, color="#666666", lw=0.8); ax.set_xlim(-0.1, 0.65)
ax.set_xlabel("energy cost at fixed composition (eV)")
ax.grid(True, axis="x", color=GRID, lw=0.6)
fig.tight_layout(); fig.savefig(FIG / "f6_fixed_comp.png"); plt.close(fig)

# ---- discriminants ----
DK = ["xPb", "fPb_top", "top_pb100", "top_pb110", "top_pb111", "miss_cs", "f_sh3"]
out["rho_distortion"] = {kind: {k: round(float(spearmanr([r[k] for r in S if r["kind"] == kind], [r["pb_rms"] for r in S if r["kind"] == kind])[0]), 2) for k in DK} for kind in ("dot", "step")}
out["rho_distortion_within"] = {c: {k: round(float(spearmanr([r[k] for r in S if r["c"] == c], [r["pb_rms"] for r in S if r["c"] == c])[0]), 2) for k in DK} for c in ("Cs-rich", "Pb-rich")}
wc = {}
for k in DK:
    xs, ys = [], []
    for kk in keys:
        v = groups[kk]; x = np.array([r[k] for r in v]); e = np.array([r["E"] for r in v]) / v[0]["N"] ** (2 / 3)
        xs += list(x - x.mean()); ys += list(e - e.mean())
    wc[k] = round(float(spearmanr(xs, ys)[0]), 3)
out["rho_energy_within_comp"] = wc
mix = [r for r in S if r["kind"] == "dot" and r["c"] == "Cs-rich" and r["fam"]["111"][2] > r["fam"]["111"][1] and r["fam"]["111"][0] >= 4]
pure = [r for r in S if r["kind"] == "dot" and r["c"] == "Cs-rich" and r["fam"]["111"][2] == 0]
pbr = [r for r in S if r["kind"] == "dot" and r["c"] == "Pb-rich"]
pbr100 = [r for r in pbr if r["fam"]["100"][1] > r["fam"]["100"][2] and r["fam"]["100"][0] >= 4]
out["mixed"] = {nm: {"n": len(q), **{k: round(float(np.median([r[k] for r in q])), 3) for k in ("pb_rms", "de", "miss_cs", "f_sh3", "xPb")}}
                for nm, q in (("Cs-rich, Pb-topped {111}", mix), ("Cs-rich, Cs-topped {111}", pure), ("Pb-rich, all", pbr),
                              ("Pb-rich, CsBr-topped {100}", pbr100))}
# Cs4PbBr6-like octahedra after relaxation: Pb sharing 0 corners
for kind in ("dot", "step"):
    h = np.sum([r["h_pb_sh1"] for r in S if r["kind"] == kind], 0); h0 = np.sum([r["h_pb_sh"] for r in S if r["kind"] == kind], 0)
    out[f"shared_corners_{kind}"] = {"as_built": h0.tolist(), "relaxed": h.tolist()}
# what the c304ac6 rule changes
out["status_by_class"] = {f"{kind} {c}": collections.Counter(r["status"] for r in S if r["kind"] == kind and r["c"] == c) for kind in ("dot", "step") for c in ("Cs-rich", "Pb-rich", "a = b")}
out["removed_vs_kept"] = {st: {k: round(float(np.median([r[k] for r in S if r["status"] == st])), 3) for k in ("f_sh3", "pb_rms", "xPb")} for st in ("kept", "removed")}
json.dump(out, open(HERE / "summary.json", "w"), indent=1)
print(json.dumps({k: out[k] for k in ("gap", "gap_kept", "distortion", "fixed_comp", "rho_distortion", "rho_distortion_within", "rho_energy_within_comp", "mixed", "removed_vs_kept")}, indent=1))
