"""Compact structures for the family-tree page: every atom of an as-built dot is a site of the a/2 grid, so a dot is
stored as grid coordinates (uint8, shifted to >= 0), species blocks in the order Cs, Pb, Br, added halide (Cl
placeholder), gzip + base64.
python pack_xyz.py dots.json xyz_dir out.json [states.json ...]"""
import base64
import gzip
import json
import sys
from pathlib import Path

import numpy as np

H = 5.94863082 / 2
ORDER = ["Cs", "Pb", "Br", "Cl"]
keys = [d["key"] for f in [sys.argv[1]] + sys.argv[4:] for d in json.load(open(f))]
xyz = Path(sys.argv[2])
out, bad, tot = {}, 0, 0
for k in keys:
    f = xyz / f"{k}.xyz"
    if not f.exists():
        bad += 1
        continue
    at = [l.split() for l in f.read_text().split("\n")[2:] if l.strip()]
    sym = np.array([a[0] for a in at])
    X = np.array([[float(v) for v in a[1:4]] for a in at])
    g = (X - X[np.flatnonzero(sym == "Pb")[0]]) / H
    G = np.rint(g).astype(int)
    assert np.abs(g - G).max() < 0.05, (k, np.abs(g - G).max())
    G -= G.min(0)
    assert G.max() < 256
    blocks, cnt = [], []
    for s in ORDER:
        b = G[sym == s]
        b = b[np.lexsort((b[:, 2], b[:, 1], b[:, 0]))] if len(b) else b
        blocks.append(b); cnt.append(len(b))
    assert sum(cnt) == len(sym), (k, set(sym))
    raw = np.concatenate(blocks).astype(np.uint8).T.tobytes()          # all x, then all y, then all z
    out[k] = {"c": cnt, "z": base64.b64encode(gzip.compress(raw, 9)).decode()}
    tot += len(sym)
json.dump(out, open(sys.argv[3], "w"), separators=(",", ":"))
print(len(out), "dots,", tot, "atoms,", bad, "without xyz,", Path(sys.argv[3]).stat().st_size / 1e6, "MB")
