"""Rebuild exchanged structures whose ligand clashes (ligand-core < 2.2 A) with other builder seeds (8, 9, ...);
keeps the first seed without a clash. python reseed.py ex/<key>_b<i>.xyz ..."""
import os, subprocess, sys
from pathlib import Path
import numpy as np
from ase.io import read
HERE = Path(__file__).resolve().parent
import prep_cfg as P
for f in sys.argv[1:]:
    stem = Path(f).stem
    inp = HERE / "work" / f"{stem}_in.xyz"
    y0 = (HERE / "work" / f"{stem}.yaml").read_text()
    for seed in range(8, 40):
        y = HERE / "work" / f"{stem}_s{seed}.yaml"
        y.write_text(y0.replace("seed: 7", f"seed: {seed}"))
        out = HERE / "work" / f"{stem}_s{seed}.xyz"
        subprocess.run([P.EXE, str(P.CIF), str(y), "--from-xyz", str(inp), "-o", str(out)],
                       env=dict(os.environ, PYTHONPATH=str(P.SRC)), capture_output=True, text=True, check=True)
        a = read(out); s = np.array(a.get_chemical_symbols()); x = a.positions
        lig = np.isin(s, ["C", "H", "O", "P"])
        dmin = np.linalg.norm(x[lig][:, None] - x[~lig][None], axis=2).min()
        if lig.sum() == 17 and dmin > 2.4:
            out.replace(HERE / "ex" / f"{stem}.xyz"); print(stem, "seed", seed, "min %.2f" % dmin); break
    else:
        print(stem, "no clean seed")
