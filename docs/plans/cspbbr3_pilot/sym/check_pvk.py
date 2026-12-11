"""Parity and timing of the H-C-O-P-Br-Cs-Pb symmetrix extraction against PyTorch MACE-MH-1 omat_pbe float64,
plus the cost of the D3(BJ) term, on pilot2 structures.  python check_pvk.py SYM_JSON in/*.xyz"""
import sys, time, os
import numpy as np
from ase.io import read
from mace.calculators import MACECalculator
from symmetrix.experimental import MACEFoundation
from torch_dftd.torch_dftd3_calculator import TorchDFTD3Calculator

sym_json, files = sys.argv[1], sys.argv[2:]
MODEL = os.path.expanduser("~/software/mace_models/macemh1model")
calcs = {"torch64": MACECalculator(model_paths=MODEL, device="cuda", default_dtype="float64", head="omat_pbe"),
         "sym64": MACEFoundation(sym_json, device="cuda", dtype="float64"),
         "sym32mixed": MACEFoundation(sym_json, device="cuda", dtype="float32-mixed"),
         "d3": TorchDFTD3Calculator(device="cuda", damping="bj", xc="pbe")}

def timed(calc, at, n=10):
    x = at.copy(); x.calc = calc
    E = x.get_potential_energy(); F = x.get_forces()
    t = []
    for _ in range(n):
        x.positions += 1e-4; x.calc.results = {}
        t0 = time.time(); x.get_potential_energy(); x.get_forces(); t.append(time.time() - t0)
    return E, F, 1000 * float(np.median(t))

print(f"{'structure':16s} {'atoms':>5s} {'backend':10s} {'ms/step':>8s} {'dE meV/at':>10s} {'max|dF| eV/A':>13s}")
for f in files:
    at = read(f); at.set_chemical_symbols(["Br" if s == "Cl" else s for s in at.get_chemical_symbols()])
    at.center(vacuum=10.0); at.pbc = False
    ref = None
    for name, c in calcs.items():
        E, F, ms = timed(c, at)
        if name == "torch64":
            ref = (E, F); dE = dF = 0.0
        elif name == "d3":
            dE = dF = float("nan")
        else:
            dE = 1000 * (E - ref[0]) / len(at); dF = float(np.abs(F - ref[1]).max())
        print(f"{os.path.basename(f)[:-4]:16s} {len(at):5d} {name:10s} {ms:8.1f} {dE:10.4f} {dF:13.2e}", flush=True)
