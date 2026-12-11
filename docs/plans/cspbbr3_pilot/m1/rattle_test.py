"""Linear PbBr2 and lattice-cut Cs[PbBr3]: relax as built and after a random 0.03 A displacement (3 seeds), no MD.
Then the vibrational frequencies at the as-built relaxed geometry: an imaginary mode marks a saddle point."""
import sys, numpy as np, warnings
warnings.filterwarnings("ignore")
from ase.io import read
from ase.optimize import LBFGS, FIRE
from ase.calculators.mixing import SumCalculator
from ase.vibrations import VibrationsData
from torch_dftd.torch_dftd3_calculator import TorchDFTD3Calculator
if sys.argv[1].endswith(".json"):  # symmetrix extraction of MACE-MH-1 omat_pbe, on the GPU
    from symmetrix.experimental import MACEFoundation
    mace, dev = MACEFoundation(sys.argv[1], device="cuda", dtype="float64"), "cuda"
else:
    from mace.calculators import MACECalculator
    mace, dev = MACECalculator(model_paths=sys.argv[1], head="omat_pbe", default_dtype="float64", device="cpu"), "cpu"
calc = SumCalculator([mace, TorchDFTD3Calculator(device=dev, damping="bj", xc="pbe")])

def relax(a):
    a.calc = calc
    FIRE(a, logfile=None).run(fmax=0.1, steps=1500)
    o = LBFGS(a, logfile=None, maxstep=0.1); o.run(fmax=0.005, steps=3000)
    return a.get_potential_energy(), o.nsteps

def angles(a):
    s = np.array(a.get_chemical_symbols()); X = a.positions; v = X[s == "Br"] - X[s == "Pb"][0]
    return sorted(round(float(np.degrees(np.arccos(np.dot(v[i], v[j]) / np.linalg.norm(v[i]) / np.linalg.norm(v[j])))))
                  for i in range(len(v)) for j in range(i + 1, len(v)))

def freqs(a):
    a.calc = calc
    n = len(a); H = np.zeros((3 * n, 3 * n)); h = 0.005
    for i in range(n):
        for c in range(3):
            p = a.copy(); p.calc = calc; p.positions[i, c] += h; fp = p.get_forces().ravel()
            m = a.copy(); m.calc = calc; m.positions[i, c] -= h; fm = m.get_forces().ravel()
            H[3 * i + c] = -(fp - fm) / (2 * h)
    H = 0.5 * (H + H.T)
    f = VibrationsData.from_2d(a, H).get_frequencies()
    return [round(complex(x).real if abs(complex(x).imag) < 1e-6 else -abs(complex(x).imag), 1) for x in f]

for name in ("row1_m1_k-1", "row1_m1_k0"):
    a0 = read(f"in/{name}.xyz")
    a = a0.copy(); E0, n0 = relax(a)
    print(f"{name}: as built  -> E {E0:.3f} eV  steps {n0:4d}  Br-Pb-Br {angles(a)}")
    fr = freqs(a)
    print(f"   frequencies at that geometry (cm-1, negative = imaginary): {[x for x in fr if abs(x) > 5]}")
    for seed in (1, 2, 3):
        b = a0.copy(); b.positions += np.random.default_rng(seed).normal(scale=0.03, size=b.positions.shape)
        E, n = relax(b)
        print(f"   rattled 0.03 A, seed {seed} -> E {E:.3f} eV  steps {n:4d}  Br-Pb-Br {angles(b)}  dE {E - E0:+.3f}")
