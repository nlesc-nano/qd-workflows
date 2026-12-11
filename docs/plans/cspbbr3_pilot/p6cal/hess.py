"""Shared pieces of the calibration runs: the map's calculator (MACE-MH-1 omat_pbe float64 via symmetrix + D3(BJ)),
the map's relaxation protocol, and a central finite-difference Hessian with harmonic frequencies."""
import numpy as np
from ase import units
from ase.calculators.mixing import SumCalculator
from ase.optimize import BFGS, FIRE, LBFGS
from torch_dftd.torch_dftd3_calculator import TorchDFTD3Calculator
from symmetrix.experimental import MACEFoundation


def calculator(model):
    return SumCalculator([MACEFoundation(model, device="cuda", dtype="float64"),
                          TorchDFTD3Calculator(device="cuda", damping="bj", xc="pbe")])


def relax_map(a, fmax=0.01, cap=4000):
    """The map protocol: FIRE to 0.1 eV/A, LBFGS to fmax (cap steps), FIRE for 12,000 more if LBFGS stops at the cap."""
    f1 = FIRE(a, logfile=None); f1.run(fmax=0.1, steps=3000)
    l = LBFGS(a, logfile=None); l.run(fmax=fmax, steps=cap)
    steps, opt = l.nsteps, "lbfgs"
    if np.abs(a.get_forces()).max() > fmax * np.sqrt(3):
        f2 = FIRE(a, logfile=None); f2.run(fmax=fmax, steps=12000); steps += f2.nsteps; opt = "lbfgs+fire"
    return {"fire_steps": f1.nsteps, "steps": steps, "opt": opt, "fmax": float(np.linalg.norm(a.get_forces(), axis=1).max())}


def tighten(a, fmax=1e-3, steps=6000, small=False):
    """Tight relaxation before a Hessian: BFGS for molecules, LBFGS (then FIRE) for dots."""
    if small:
        o = BFGS(a, logfile=None); o.run(fmax=fmax, steps=steps); n = o.nsteps
    else:
        o = LBFGS(a, logfile=None); o.run(fmax=fmax, steps=steps); n = o.nsteps
        if np.linalg.norm(a.get_forces(), axis=1).max() > fmax:
            o = FIRE(a, logfile=None); o.run(fmax=fmax, steps=steps); n += o.nsteps
    return n, float(np.linalg.norm(a.get_forces(), axis=1).max())


def hessian(a, delta=0.01):
    """Central differences, all 3N coordinates; returns the symmetrised Hessian (eV/A^2)."""
    x0 = a.positions.copy(); n3 = 3 * len(a)
    H = np.empty((n3, n3))
    for i in range(n3):
        x = x0.copy(); x.flat[i] += delta; a.positions = x; fp = a.get_forces().ravel()
        x = x0.copy(); x.flat[i] -= delta; a.positions = x; fm = a.get_forces().ravel()
        H[i] = -(fp - fm) / (2 * delta)
    a.positions = x0
    return 0.5 * (H + H.T)


def partial_hessian(a, idx, delta=0.01):
    """PHVA: central differences over the atoms idx only, forces on the same atoms (the rest held fixed)."""
    idx = np.asarray(idx); x0 = a.positions.copy(); n3 = 3 * len(idx)
    H = np.empty((n3, n3))
    for k in range(n3):
        i, c = idx[k // 3], k % 3
        x = x0.copy(); x[i, c] += delta; a.positions = x; fp = a.get_forces()[idx].ravel()
        x = x0.copy(); x[i, c] -= delta; a.positions = x; fm = a.get_forces()[idx].ravel()
        H[k] = -(fp - fm) / (2 * delta)
    a.positions = x0
    return 0.5 * (H + H.T)


def frequencies(a, H, idx=None):
    """Harmonic wavenumbers in cm^-1, sorted by |value|; imaginary modes are negative. idx: PHVA atoms."""
    m = np.repeat(a.get_masses() if idx is None else a.get_masses()[np.asarray(idx)], 3)
    w2 = np.linalg.eigvalsh(H / np.sqrt(np.outer(m, m)))       # eV / (A^2 amu)
    conv = np.sqrt(units._e / units._amu) * 1e10 / (2 * np.pi * units._c * 100)   # sqrt(eV/A^2/amu) -> cm^-1
    nu = np.sign(w2) * np.sqrt(np.abs(w2)) * conv
    return sorted(nu.tolist(), key=abs)
