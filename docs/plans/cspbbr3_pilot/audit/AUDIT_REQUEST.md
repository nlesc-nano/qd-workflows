# Audit request: an atomistic nucleation and growth model for CsPbBr₃ nanocrystals

**Requested from:** Antigravity Carbon
**Prepared by:** Ivan Infante and co-workers
**Date:** 9 December 2026 · version 1
**Status of the work:** structure map complete and relaxed; free-energy terms calibrated; growth simulator written and in testing

## 0. What we ask

We are building a computational model of how CsPbBr₃ nanocrystals nucleate and grow in solution, modelled on the room-temperature synthesis of Akkerman et al. (Science 377, 1406, 2022). The model has two parts: a map of several thousand relaxed atomistic states of the crystal, from single formula units to about 4,500 atoms, each with a free energy; and a network simulator that moves material through that map under the chemical potentials of a precursor pool.

We ask Antigravity Carbon to audit the chemistry and the physics of this plan before we use it to interpret experiments. Specifically:

1. Is the chemistry sound: the precursor species, the surface chemistry of the two ligands, the charge rules, the choice of growth units?
2. Is the physics sound: the free-energy terms and their approximations, the solvation treatment, the grand-canonical bookkeeping, the kinetic model?
3. What are the strengths and the weaknesses of the approach, ranked by how much they could change the conclusions?
4. What improvements would you make, and at what cost?
5. Which experimental observations should the model be validated against, and in which order?

Section 12 lists the questions in detail and the form of reply we would find most useful. Sections 1–10 describe what we do; section 11 lists the weaknesses we already know of.

## 1. Goal and scope

The goal is a **nucleation and growth map** of CsPbBr₃ and a **network growth simulator** that runs on it, for the synthesis of Akkerman et al. 2022:

- PbBr₂ dissolved with trioctylphosphine oxide (TOPO) in a non-polar solvent (hexane or octane);
- caesium diisooctylphosphinate (Cs-DOPA) injected at room temperature;
- spheroidal, orthorhombic quantum dots of 3–13 nm, with sizes set by the TOPO amount, the dilution and the Pb:Cs ratio, and nucleation and growth separated in time.

From the paper and its supplement we take the qualitative chemistry: within 100 ms of injection PbBr₂·TOPO and Cs-DOPA form a Cs[PbBr₃] monomer and Pb(DOPA)₂, the species stay in fast equilibrium, and the incorporation of the monomer into the dots is rate limiting. TOPO pushes the equilibrium back to PbBr₂; four times more TOPO gives larger and fewer dots (3.5 → 8.7 nm); ten-fold dilution gives smaller dots (9 → 3 nm); a Pb:Cs ratio below about 2 gives Cs₄PbBr₆.

**Concentrations from the paper's supplement.** The simulator takes the concentrations of Cs-DOPA, PbBr₂ and TOPO as inputs. We use the reactions of Tables S1 and S2 of the supplement, converted to concentrations in the flask from the stock solutions:

- PbBr₂ stock 0.04 M, made with 5 TOPO per PbBr₂ (TOPO 0.2 M in the same stock);
- Cs-DOPA stock 0.02 M (100 mg Cs₂CO₃ with 1 mL diisooctylphosphinic acid, 30 mL in all, so the stock also carries free DOPA acid, roughly 4–5 per Cs);
- extra TOPO stock 0.2 M;
- each reaction: hexane plus the stated volumes of the three stocks, Cs-DOPA injected last.

| reaction (supplement) | PbBr₂ (mM) | Cs-DOPA (mM) | TOPO (mM) | Pb:Cs | TOPO:Pb | size (nm) |
|---|---|---|---|---|---|---|
| TOPO series 1:5 (Fig. 1j/k) | 0.523 | 0.131 | 2.61 | 4 | 5 | 3.5 |
| TOPO series 1:10 (Fig. 1j/k, 3e) | 0.516 | 0.129 | 5.16 | 4 | 10 | 4.4 |
| TOPO series 1:15 (Fig. 1c, 1j/k) | 0.510 | 0.127 | 7.64 | 4 | 15 | 6.2 |
| TOPO series 1:20 (Fig. 1j/k) | 0.503 | 0.126 | 10.06 | 4 | 20 | 8.7 |
| dilution, labelled 483 µM (Fig. 1h/i) | 1.882 | 0.471 | 18.82 | 4 | 10 | 8.2 |
| dilution, labelled 256 µM | 1.000 | 0.250 | 10.00 | 4 | 10 | 6.1 |
| dilution, labelled 132 µM | 0.516 | 0.129 | 5.16 | 4 | 10 | 4.4 |
| dilution, labelled 34 µM | 0.262 | 0.066 | 2.62 | 4 | 10 | 3.4 |
| PbBr₂ series 0.5 mM (Fig. S1) | 0.497 | 0.124 | 12.42 | 4 | 25 | 4.4 |
| PbBr₂ series 1 mM | 0.982 | 0.123 | 14.72 | 8 | 15 | 5.4 |
| PbBr₂ series 2 mM | 1.916 | 0.120 | 19.16 | 16 | 10 | 7.0 |
| Pb:Cs 2:1 (Fig. S2) | 5.517 | 2.759 | 27.59 | 2 | 5 | 7.0 |
| Pb:Cs 320:1 (Fig. S2) | 5.329 | 0.017 | 26.64 | 320 | 5 | 4.5 |
| Cs₄PbBr₆ forms (Fig. S3) | 0.260 | 0.260 | 2.60 | 1 | 10 | — |
| reproducibility (Fig. S5) | 5.470 | 0.171 | 27.35 | 32 | 5 | 4.2 |
| dilution control (Fig. 1l) | 6.737 | 0.421 | 37.89 | 16 | 5.6 | 7.2 |
| dilution + TOPO control (Fig. 1l) | 0.257 | 0.064 | 6.43 | 4 | 25 | 7.3 |
| conventional, 10× DOPA (Fig. 1l) | 39.26 | 0.368 | 196.3 | 107 | 5 | 6.3 |

The dilution labels match our Cs-DOPA concentrations (0.47, 0.25, 0.13 mM) except the last: the volumes in Table S1 give 66 µM, not 34 µM. The **reference reaction** in this document is the TOPO 1:10 reaction (0.52 mM PbBr₂, 0.13 mM Cs-DOPA, 5.2 mM TOPO, 4.4 nm dots), which also appears in Fig. 3e and Fig. S4. Unlike the test values used earlier in development (1–10 mM Cs-DOPA, 10 mM PbBr₂, 0.02–0.5 M TOPO), the real flask is 10–100 times more dilute.

The map is built for one synthesis-independent reference: **pure CsPbBr₃ with bromide as the only anion**. Ligands enter afterwards as shells whose coverage depends on the chemical potentials (section 7). Other syntheses (oleylamine/oleic acid, ammonium halides, zwitterions) are meant to reuse the same map with new ligand tables and a new precursor pool; they are outside this audit.

What the model is **not** meant to give: quantitative rates or absolute sizes. It is meant to give the right trends (size against TOPO, dilution and Pb:Cs; shape; the Cs₄PbBr₆ boundary) from computed inputs, with a small number of tunable parameters that start at their computed values.

## 2. Building the dots

### 2.1 Builder

All structures come from QD_builder, our open nanocrystal builder, at a fixed recorded version that includes support for ternary ABX₃ perovskites. It cuts the cubic $Pm\bar 3m$ CsPbBr₃ lattice (a = 5.9486 Å) by facet planes, assigns formal charges (Cs +1, Pb +2, Br −1), and makes every structure neutral by the rules below. The cubic lattice is used on purpose: the dots are built cubic and tilt their octahedra on relaxation (at room temperature the bulk is orthorhombic).

### 2.2 Wulff dots

$Pm\bar 3m$ has two sites of full $O_h$ symmetry, Pb (1a) and Cs (1b), so there are two families of dots: **Pb-centred** and **Cs-centred**. Each facet family alternates two kinds of layer, and the position of the cutting plane fixes which one is outside:

| family | layers | spacing | polar |
|---|---|---|---|
| {100} | PbBr₂ / CsBr (both neutral) | a/2 = 2.97 Å | no |
| {110} | CsPbBr (+2) / Br₂ (−2) | a/(2√2) = 2.10 Å | yes |
| {111} | Pb (+2) / CsBr₃ (−2) | a/(2√3) = 1.72 Å | yes |

Instead of choosing a few surface-energy ratios, we enumerate every $O_h$-symmetric cut on lattice plane levels $(h_{100}, h_{110}, h_{111})$, for both centres and both terminations, from the smallest unit up to about 2,000 Pb. Every cut is a Wulff shape for some set of surface energies; which one wins under given conditions is decided by the free energies on the map, so no slab surface energies are computed. The scan gives 1,762 cuts and **1,412 unique neutral dots with 1 to 1,984 Pb**: cubes (all 23, edge n = 1 to 12, both terminations; Pb-centred for odd n, Cs-centred for even n), cuboctahedra, rhombicuboctahedra (the shape reported by Akkerman et al.), rhombic dodecahedra and octahedra. 1,015 dots use all three facet families.

There is **no hand-over cluster and no separate nucleation grid**: unlike Cd in CdSe, Pb and Cs keep their octahedral and cuboctahedral environments at low coordination, so the smallest units are already lattice cuts. A short molecular-dynamics pilot (5 ps, 300 K) supported this for dots whose Pb are all six-coordinated; dots with under-coordinated Pb rebuilt their surface.

### 2.3 Intermediates: layer steps

Between two Wulff dots that differ by one layer on one facet family, the builder adds that layer in parts, in the parent's frame and origin. The added layer follows the termination: on a PbBr₂-terminated face a CsBr layer, on a CsBr-terminated face a PbBr₂ layer. On the polar {110} and {111} faces the layers are added in neutral pairs, split only as far as neutrality allows. One filling order is used per step (8 intermediate states per {100} step, 11 per {110}, 20 per {111}). Islands, shells and dissolution steps are planned only around the states that the first simulator runs populate.

### 2.4 Neutrality and charge

- **Neutral units.** Every state is a sum of neutral CsBr and PbBr₂ units; growth adds or removes whole units.
- **Positive excess charge** (a cut with too many cations): remove **outer-shell Cs only**, first by builder role (vertex, edge, facet), then farthest from earlier removals. A deeper Cs would leave a sub-surface vacancy, so it is never removed for charge.
- **When no outer Cs is left** (PbBr₂-terminated faces, with the Cs one layer down): add Br⁻ on open octahedral sites of surface Pb, at a/2 from Pb, most under-coordinated Pb first. No buried Cs and no Pb is ever removed for charge. The added halides are marked as exchangeable X-type sites.
- **Minimum coordination.** A pre-pass removes Pb with fewer than three Br, so no Pb with one or two halides is built.

351 of the 1,412 Wulff dots carry added halide.

### 2.5 Relaxed map

Every state is relaxed once (section 5.1). The map used here has **4,303 relaxed states**: 463 Wulff dots (all dots up to 600 Pb plus the dots their steps lead to; up to 1,000 Pb and 4,458 atoms) and 3,840 layer-step states (all steps from parents up to 200 Pb; up to 1,396 atoms). Step states of parents with 201–600 Pb (about 9,600 states) are built but not relaxed.

## 3. Nomenclature and mapping

### 3.1 Labels

A state is labelled as a CsPbBr₃ core with surface salts:

$$[\mathrm{CsPbBr_3}]_m\,(\mathrm{PbX_2})_k\,(\mathrm{CsX})_n,\qquad N_\mathrm{Cs}=m+n,\quad N_\mathrm{Pb}=m+k,\quad N_\mathrm{Br}=3m+2k+n .$$

In the reference map X = Br. A surface CsBr plus a surface PbBr₂ has the composition of one core unit, so the label uses the representative with $k\,n = 0$: $m = \min(N_\mathrm{Cs}, N_\mathrm{Pb})$, with $k$ PbBr₂ on a PbBr₂-rich (PbBr₂-terminated) state or $n$ CsBr on a CsBr-rich state. For example, Cs₄PbBr₆ is $[\mathrm{CsPbBr_3}]_1(\mathrm{CsBr})_3$, the monomer CsPbBr₃ is $m = 1$, and a 3×3×3 cube of octahedra with a CsBr shell, Cs₅₄Pb₂₇Br₁₀₈, is $[\mathrm{CsPbBr_3}]_{27}(\mathrm{CsBr})_{27}$. When ligands replace Br, the state keeps its reference label and adds the number of exchanged sites.

### 3.2 Keys, kinds and families

- **Key.** Each state has a 16-character hash of its structure, unique on the map, used to link structures, energies and edges.
- **Kind.** *dot* (a Wulff cut) or *step* (a layer-step intermediate). Steps also carry the facet family of the step ({100}, {110}, {111}).
- **Termination.** CsBr- or PbBr₂-terminated, by the outer layer.
- **Family.** Pb-centred or Cs-centred, by the lattice centre of the cut.
- **Flags.** Relaxed structures with contacts the lattice does not have (Br–Br < 2.9 Å, Pb–Pb < 3.6 Å) are flagged (section 11).
- **Shape tags.** Facet families present; cube or not.

### 3.3 The growth graph

The map is a **network, not a grid**: its nodes are the relaxed states, and its edges are consecutive states along the layer-step paths between Wulff dots, kept only where every state of the path is relaxed. Each edge carries its change in composition ($\Delta N_\mathrm{Cs}$, $\Delta N_\mathrm{Pb}$; Br follows from neutrality). The graph used by the simulator has **3,239 states and 3,330 edges**:

| edge type | change | count |
|---|---|---|
| iso | same composition, structural rearrangement | 1,420 |
| CsBr | a CsBr layer part grows | 813 |
| swap | a layer of one salt replaced by the other (termination change) | 639 |
| both | CsBr and PbBr₂ added together | 243 |
| PbBr₂ | a PbBr₂ layer part grows | 165 |
| loss | both counts fall along the builder's path (its charge rule); taken in reverse, as an addition | 50 |

The graph falls into two connected parts (plus one fragment of 2 states, not used): the **Pb-centred family, 1,866 states, rooted at Cs₄PbBr₆** (one PbBr₆ octahedron with four Cs on alternate faces), and the **Cs-centred family, 1,371 states**, whose smallest dots have 8 Pb (about 1.2 nm). There are no intermediates below 8 Pb in the Cs-centred family.

## 4. The free energy of a state

For every state $s$ on the map, at T = 298.15 K and a standard concentration $c^\circ$ = 1 mol/L:

$$G_s = E_s^{\mathrm{MACE+D3}} + G_s^{\mathrm{tr+rot}}(c^\circ) + F^{\mathrm{vib}}(N_{\mathrm{Cs},s},N_{\mathrm{Pb},s}) + W_s$$

and its grand potential in the pool is

$$\Omega_s = G_s - N_{\mathrm{Cs},s}\,\mu_{\mathrm{CsBr}} - N_{\mathrm{Pb},s}\,\mu_{\mathrm{PbBr_2}} + \Omega_s^{\mathrm{shell}}(\lambda_\mathrm{X},\lambda_\mathrm{L}).$$

The two salt potentials come from the precursor pool (section 6); $W_s$ is the solvation free energy (section 8) and $\Omega^{\mathrm{shell}}_s$ the ligand shell (section 7). Every map state is relaxed **once**; the vibrational, solvation and ligand terms are fitted on small calibration sets and added by formula, so no map state is recomputed for them.

## 5. Each term and how it is computed

### 5.1 Electronic energy and relaxation

- **Model.** MACE-MH-1 (a Multi-Atomic Cluster Expansion foundation model), head trained to OMat PBE data, in double precision (float64), plus Grimme's D3 dispersion with Becke–Johnson damping, PBE parameters. Run through a compiled MACE implementation that matches the reference PyTorch model to 10⁻⁶ eV/Å.
- **Relaxation protocol.** Atoms rattled by 0.05 Å (random, fixed seed) to break the lattice symmetry of the as-built structure; FIRE to 0.1 eV/Å; LBFGS to 0.01 eV/Å (4,000-step cap); if LBFGS stops at the cap, FIRE for up to 12,000 more steps. All 4,303 states converged to 0.01 eV/Å.
- **What relaxation does.** Dots contract by 2.3–2.7 % in length above 300 atoms (5–6 % below 100); the interior moves 0.6–0.7 Å rms (octahedral tilts) and the outer 6 Å by 1.0–1.3 Å. No state breaks up and no atom detaches.
- **Bulk reference.** A relaxed 2×2×2 supercell with tilted octahedra lies 0.117 eV per formula unit below the cubic cell (MACE lattice constant 5.927 Å, against 5.9486 Å in the CIF).
- **Free monomers.** Molecular starts (bent PbBr₂ at 100°, pyramidal PbBr₃⁻ in CsPbBr₃) rather than lattice fragments, keeping the lowest of several. Cs₄PbBr₆ is kept as the PbBr₆ octahedron with four Cs ($T_d$, a true minimum), although a broken-up isomer lies 0.10 eV lower in vacuum; both are in the pool.

### 5.2 Translational and rotational free energy

Ideal solute at 1 mol/L, rigid rotor from the relaxed geometry:

$$G^{\mathrm{tr+rot}} = -k_BT\ln\!\left[\frac{1}{c^\circ N_A}\left(\frac{2\pi M k_BT}{h^2}\right)^{3/2}\right] - k_BT\ln q_\mathrm{rot},\qquad q_\mathrm{rot}=\frac{\sqrt{\pi I_AI_BI_C}}{\sigma}\left(\frac{8\pi^2k_BT}{h^2}\right)^{3/2}.$$

Symmetry numbers $\sigma$ are set for CsBr, Cs₂Br₂ and PbBr₂ and taken as 1 elsewhere.

### 5.3 Vibrational free energy

- **Calibration set.** 25 relaxed map states, 11 to 1,407 atoms: 10 Wulff dots and 15 layer steps on all three facet families, both terminations. Each is tightened to 10⁻³ eV/Å and its full Hessian computed by central finite differences (0.01 Å).
- **qRRHO.** Quasi-rigid-rotor-harmonic-oscillator free energy (Grimme 2012): harmonic zero-point and thermal energy, with the entropy of each mode interpolated between harmonic oscillator and free rotor below about 100 cm⁻¹; the six lowest modes are dropped. The octahedral tilt modes are very soft, which is why the interpolation matters here.

   $$S_\nu = w(\nu)\,S^{\mathrm{HO}}_\nu + [1-w(\nu)]\,S^{\mathrm{FR}}_\nu,\qquad w(\nu) = \frac{1}{1+(\nu_0/\nu)^4},\quad \nu_0 = 100\ \mathrm{cm^{-1}}$$

- **Fit.** Over the 24 calibration states with more than one Pb:

   $$F^{\mathrm{vib}} \approx a\,N_\mathrm{Cs} + b\,N_\mathrm{Pb} + c,\qquad a = -0.132,\quad b = -0.183,\quad c = +0.21\ \mathrm{eV},$$

   with an rms residual of 0.09 eV. The fit is applied to every map state.

### 5.4 The anneal check (not used)

To estimate how far a single relaxation from a cubic start is from the relevant minimum, the same 25 states were annealed (Langevin molecular dynamics, 400 K, 20 ps, all atoms free) and relaxed again. The energy gain ranges from about 0 to −11.8 eV, with rms displacements of 0.01–1.9 Å; the PbBr₂-terminated states gain most. The scatter is large and shows no smooth trend with size or composition, so **no anneal correction is used**: map energies stay as relaxed once.

### 5.5 Ligands

The ligands are modelled with ethyl chains: TOPO as triethylphosphine oxide (Et₃PO), DOPA as diethylphosphinate (Et₂PO₂⁻). Their roles (section 7):

- **Cs-DOPA** only exchanges Br of **outer CsBr layers**: the phosphinate takes the place of a Br and the Cs stays, so a surface CsBr unit becomes CsX. A PbBr₂ layer is never exchanged.
- **TOPO** is a neutral L-type ligand that binds **open Pb** sites (Pb with fewer than six Br), mainly on PbBr₂-terminated surfaces. It is placed on the as-built dot and never replaces material.

## 6. The precursor pool

The pool contains 21 free species, each relaxed (to 10⁻⁴ eV/Å) with a full Hessian and its own ALPB solvation free energy (section 8): CsBr and (CsBr)₂; PbBr₂ and PbBr₂·L$_n$ (n = 1–3); CsPbBr₃ and CsPbBr₃·L$_n$ (n = 1, 2); Cs₂PbBr₄, Cs₃PbBr₅ and Cs₄PbBr₆ (two isomers); CsX and (CsX)₂; PbBrX and PbBrX·L; PbX₂ and PbX₂·L$_n$ (n = 1, 2); and free L. Here L = Et₃PO (TOPO) and X = Et₂PO₂⁻ (DOPA).

All species are in fast equilibrium with the dots. With element potentials $\lambda_e$, $e \in$ {Cs, Pb, Br, X, L}:

$$c_s = c^\circ\exp\!\left[-\frac{G_s + W_s - \sum_e n_{se}\,\lambda_e}{k_BT}\right],$$

$$\sum_s n_{se}\,c_s + \sum_i N_i\left(n_{ie} + \nu_{ie}\right) = c_e^{\mathrm{tot}},\qquad e \in \{\mathrm{Cs},\mathrm{Pb},\mathrm{X},\mathrm{L}\},$$

where $N_i$ is the concentration of dot state $i$, $n_{ie}$ its core content and $\nu_{ie}$ its ligand shell content (section 7). The totals are $c^{\mathrm{tot}}_\mathrm{Cs} = c^{\mathrm{tot}}_\mathrm{X} = c$(Cs-DOPA), $c^{\mathrm{tot}}_\mathrm{Pb} = c$(PbBr₂), $c^{\mathrm{tot}}_\mathrm{L} = c$(TOPO). Every species is neutral, so the $\lambda_e$ are defined only up to a shift along the charges; we fix the **gauge $\lambda_\mathrm{Br} = 0$** and the Br balance follows from neutrality. The potentials the map uses are gauge invariant:

$$\mu_{\mathrm{CsBr}} = \lambda_\mathrm{Cs} + \lambda_\mathrm{Br},\qquad \mu_{\mathrm{PbBr_2}} = \lambda_\mathrm{Pb} + 2\lambda_\mathrm{Br}.$$

The four balances are solved by least squares on the logarithms at every simulator step, so the potentials follow what the dots consume.

Selected free-species reaction free energies (MACE + D3, qRRHO, 1 M, gas phase, before solvation):

| reaction | ΔE (eV) | ΔG (eV) |
|---|---|---|
| PbBr₂ + L → PbBr₂·L | −1.14 | −0.61 |
| PbBr₂ + 2 L → PbBr₂·L₂ | −2.05 | −1.00 |
| PbBr₂ + 3 L → PbBr₂·L₃ | −2.66 | −1.07 |
| CsPbBr₃ + L → CsPbBr₃·L | −0.63 | −0.12 |
| CsBr + PbBr₂ → CsPbBr₃ | −1.93 | −1.49 |
| 4 CsBr + PbBr₂ → Cs₄PbBr₆ | −6.01 | −4.18 |
| 2 CsX → (CsX)₂ | −1.53 | −1.02 |
| CsX + PbBr₂·L → CsBr + PbBrX·L | −0.10 | −0.01 |
| CsX + 2 PbBr₂·L → CsPbBr₃·L + PbBrX·L | −1.52 | −1.01 |

The last line is the monomer-forming reaction the paper reports; TOPO binds PbBr₂ much more strongly than it binds the monomer, consistent with TOPO shifting the equilibrium back to PbBr₂.

At the supplement's conditions (table in section 1, before any dots form, with ALPB solvation), the pool gives salt potentials of $\Delta\mu_\mathrm{CsBr} \approx -0.72$ to $-0.76$ eV and $\Delta\mu_{\mathrm{PbBr_2}} \approx -0.74$ to $-0.84$ eV against the solvated monomers at 1 M. Along the TOPO series (TOPO:Pb from 5 to 20 at fixed Pb and Cs), $\Delta\mu_{\mathrm{PbBr_2}}$ falls from −0.74 to −0.82 eV as TOPO binds the PbBr₂, while $\Delta\mu_\mathrm{CsBr}$ changes by less than 0.03 eV.

The pool's X balance counts only the DOPA brought by Cs (X = Cs). The free DOPA acid of the Cs-DOPA stock is left out. The paper reports that a large excess of DOPA acid does not change size or growth rate (fig. S4).

## 7. Ligand shells

### 7.1 Sites

On the as-built structure of every map state we count $N_\mathrm{X}$, the Br on one Pb (within 3.5 Å) with at least two Cs in its own plane (outer CsBr layer), and $N_\mathrm{L}$, the Pb with fewer than six Br within 3.5 Å. Both counts match the builder's own placement on the calibration states.

### 7.2 Coverage series

On 20 calibration states (10 CsBr-terminated for Cs-DOPA, 10 PbBr₂-terminated for TOPO) we built $n$ = 1, N/8, N/4, N/2, 3N/4 and N ligands, in two arrangements (spread and clustered), and relaxed each once with the map protocol: 210 states, 206 relaxed with intact ligands. The energy per ligand was fitted as a lattice gas with mean-field interaction:

$$\Delta G_s(n) = n\,g_s + \frac{w}{2}\,\frac{n^2}{N}.$$

From $n \approx 4$ to full coverage the energy per ligand stays within ±0.05 eV in every state, for both arrangements, so **w ≈ 0 and the shells are Langmuir-like** with the ethyl models.

### 7.3 Free energy per ligand

Each ligand's free energy, against the free monomer at 1 mol/L in hexane, is

$$g = e_{\mathrm{state}} + f_{\mathrm{vib}} + w_{\mathrm{solv}} \;(+\,\delta_{\mathrm{chain}}\ \text{for Cs-DOPA}),$$

- $e_\mathrm{state}$: MACE + D3 energy per ligand from the coverage series (median over states). Cs-DOPA (CsBr → CsX): −0.12 to −0.36 eV by state; TOPO: −0.9 to −1.3 eV, stronger on larger dots.
- $f_\mathrm{vib}$: partial Hessian vibrational analysis (PHVA) of the ligand and every core atom within 6 Å, against the same atoms of the reference, plus the free species' translation, rotation and vibration: +0.14 eV (Cs-DOPA), +0.58 eV (TOPO).
- $w_\mathrm{solv}$: ALPB change per ligand on the dot (slope of an xtb coverage series: −0.16 eV Cs-DOPA, −0.34 eV TOPO) plus the free species' terms (+0.25 eV for CsX against CsBr, +0.41 eV for Et₃PO): net +0.09 and +0.07 eV.
- $\delta_\mathrm{chain}$ = +0.10 eV for Cs-DOPA: one real ligand, bis(2,4,4-trimethylpentyl)phosphinate (the commercial diisooctylphosphinate), on the same site as an ethyl single site (4 placements), against 8 free conformers (folded to extended), with MACE + D3 and ALPB. The bound pose binds 0.11 eV more weakly than ethyl (spread −0.10 to +0.20 eV over placements; free conformers spread 0.35 eV); solvation is the same within 0.01 eV per exchange.

Result: **Cs-DOPA g = +0.16 eV** (median; −0.01 to +0.20 by state), **TOPO g = −0.47 eV** (−0.63 to −0.21).

### 7.4 Shells in the mass balance

Each state carries Langmuir shells on its sites, with a steric cap $\theta_{\max}$:

$$\theta_j = \frac{\theta_{\max,j}}{1+\exp[(g_j - \Delta\mu_j)/k_BT]},\qquad \Omega_i^{\mathrm{shell}} = -k_BT\sum_{j\in\{\mathrm X,\mathrm L\}}\theta_{\max,j}\,N_{j,i}\,\ln\!\left(1 + e^{-(g_j-\Delta\mu_j)/k_BT}\right),$$

$$\Delta\mu_\mathrm{X} = \lambda_\mathrm{X} - (G_{\mathrm{CsX}} - G_{\mathrm{CsBr}}),\qquad \Delta\mu_\mathrm{L} = \lambda_\mathrm{L} - G_\mathrm{L},$$

with $\theta_{\max,\mathrm X} = 1$ and $\theta_{\max,\mathrm L} = 0.85$ (the builder fills a median 85 % of the open Pb with ethyl TOPO before neighbouring ligands clash; tunable). The bound ligands $\nu_{i\mathrm X} = \theta_\mathrm{X}N_{\mathrm X,i}$, $\nu_{i\mathrm L} = \theta_\mathrm{L}N_{\mathrm L,i}$ are removed from the pool totals, and the element potentials are solved together with them.

At the supplement's conditions (no dots yet), TOPO fills the open Pb up to its cap in every reaction, while the Cs-DOPA coverage is partial:

| reactions | $\theta_\mathrm{X}$ |
|---|---|
| TOPO series 1:5 → 1:20 | 0.28 → 0.49 |
| dilution series, 66 µM → 0.47 mM Cs-DOPA | 0.31 → 0.56 |
| PbBr₂ series 0.5 → 2 mM (Pb:Cs 4 → 16) | 0.52 → 0.34 |
| Pb:Cs 2:1 and 320:1 (Fig. S2) | 0.70 and 0.06 |
| reference reaction (TOPO 1:10) | 0.40 |

In the reference reaction, we moved 0–90 % of the Cs into CsBr-terminated cubes of 1.8, 3.0 or 4.2 nm. The shells then hold up to 20–31 % of all DOPA, yet $\theta_\mathrm{X}$ falls only from 0.40 to 0.35–0.38, because the Cs leaving the pool frees DOPA onto Pb (as PbBrX). At the more concentrated test values used during development (1–10 mM Cs-DOPA, 0.1–0.5 M TOPO) the coverage was 0.57–0.88. In the real flask the Cs-DOPA shell is closer to half full than to full. The margin is small: $g_\mathrm{X} - \Delta\mu_\mathrm{X}$ is within 0.03 eV of zero in the reference reaction.

## 8. Solvation

- **Method.** xtb 6.8.0, GFN2-xTB with ALPB (analytical linearized Poisson–Boltzmann) for hexane, solvation state "gsolv" (1 M gas to 1 M solution), as a **vertical single point on the MACE geometry**:

   $$G_\mathrm{solv} = E^{\mathrm{GFN2}}_{\mathrm{hexane}}[\mathbf R_{\mathrm{MACE}}] - E^{\mathrm{GFN2}}_{\mathrm{gas}}[\mathbf R_{\mathrm{MACE}}].$$

   GFN2 is used only for this difference: relaxing with GFN2 moves the MACE minima by 1–2 Å and 0.8–3 eV, so GFN2 energies and geometries are never mixed into the map.
- **Free species.** One ALPB value each (for example CsBr −0.50, PbBr₂ −0.40, CsX −0.75, Et₃PO −0.41, Cs₄PbBr₆ −1.38 eV).
- **Dots.** A surface law,

   $$W_s = w_A\,S_s,\qquad w_A \approx -3.1\ \mathrm{meV\,\AA^{-2}},$$

   with $S$ the van der Waals surface area of the relaxed state (Shrake–Rupley, zero probe radius; radii Cs 3.43, Pb 2.02, Br 1.85 Å) and $w_A$ fitted through the origin on 12 bare map states of 14–704 atoms (ALPB values −1.6 to −37.9 eV). The areas of all map states are being computed now.
- **Model spread.** Among six GFN2 implicit models (ALPB, GBSA, ddCOSMO, ddCPCM, ddPCM, CPCM-X), absolute solvation free energies differ by a factor of 2–3, because the non-polar (surface) term, fitted on organic molecules, is about as large as the electrostatic term in hexane. The solvation cost of association, which is what the map uses, agrees within about ±25 % (4 CsBr + PbBr₂ → Cs₄PbBr₆: +0.74 to +0.98 eV). Native COSMO is an outlier (+2.2 eV).
- **Failures.** CPCM-X (the most complete model) collapses in its conductor-limit SCF on clusters of 40 and 64 atoms; ddCPCM and CPCM-X were also tried on large map states and failed there. ALPB failed on the densest ligand shells (2 of 22 coverage states, 2 of 4 real-chain bound poses).
- **Ligand shells.** Per ligand on the dot: −0.16 eV (Cs-DOPA) and −0.34 eV (TOPO); the free species lose more on binding (+0.25 and +0.41 eV), so solvation weakens both shells slightly (section 7.3).
- **No explicit solvent.** Hexane enters only through the implicit model.

## 9. Growth simulator

The simulator is a port of the network growth code of our earlier CdSe map. It keeps the CdSe engine and adds the perovskite's precursor pool, ligand shells and rules. It has run its first tests (section 9.1). Its design was fixed on 9 December 2026:

1. **States.** The 3,237 states of the two connected parts of the growth graph, each with $\Omega_i$ of section 4.
2. **Carrier.** Every edge is taken in the direction that adds material. The arriving material is drawn from the **total of the added element in solution**: all Cs in pool species for CsBr edges; all Pb for PbBr₂ and swap edges; the scarcer of the two for edges that add both. Its free-energy cost is

   $$w_c = -k_BT\ln\frac{C_c}{c^\circ}.$$

   The rest of the step's free energy is in the child's $\Omega$ (as in our earlier CdSe model, the flux is on the total).
3. **Rates.** For an edge $a \to b$:

   $$\Omega_{\mathrm{top}} = \max(\Omega_a + w_c,\ \Omega_b),$$

   $$k_{a\to b} = \nu\,e^{-(\Omega_\mathrm{top}-\Omega_a)/k_BT},\qquad k_{b\to a} = \nu\,e^{-(\Omega_\mathrm{top}-\Omega_b)/k_BT}.$$

   The pair obeys detailed balance, $k_{a\to b}/k_{b\to a} = e^{-(\Omega_b-\Omega_a)/k_BT}$, so at a fixed pool every state relaxes to $N_i = c^\circ e^{-\Omega_i/k_BT}$. Iso edges have $w_c = 0$.
4. **No island barrier.** There is no separate two-dimensional nucleation barrier on a facet: the layer-step states are the intermediates and their $\Omega$ carries the cost of a partial layer.
5. **Cs-centred entry.** The smallest Cs-centred dots (8 Pb) are entered directly from the pool by one carrier arrival, from a pool reference $\Omega = 0$ at $c^\circ$, with the same rule ($\Omega_\mathrm{top} = \max(w_c, \Omega_e)$).
6. **Cs₄PbBr₆ is the pool species and the root.** The Pb-centred family starts from the free Cs₄PbBr₆ of the pool (both isomers); its population is the pool's, never counted again as a dot.
7. **All precursors at t = 0.** Cs-DOPA, PbBr₂ and TOPO are present from the start, at the concentrations of a supplement reaction (section 1; any other values can be set); there is no precursor conversion kinetics, because the paper shows the monomer forms within 100 ms.
8. **Prefactors.** Collisions of the carrier with the dot surface in series with diffusion:

   $$\nu_\mathrm{coll} = c^\circ N_A\,S\sqrt{\frac{k_BT}{2\pi m_c}},\qquad k_D = 4\pi c^\circ N_A\,(D_d + D_c)(R_d + R_c),\qquad D = \frac{k_BT}{6\pi\eta R},$$

   $$\nu = s_\nu\left(\frac{1}{\nu_\mathrm{coll}} + \frac{1}{k_D}\right)^{-1},\qquad \nu_\mathrm{iso} = s_\mathrm{iso}\,\frac{k_BT}{h},$$

   with $R_d = \sqrt{S/4\pi}$, a carrier of 400 amu and 5 Å, η = 0.3 mPa s (hexane), and tunable scales $s_\nu = 1$ and $s_\mathrm{iso} = 1$.
9. **Solver: the CdSe engine.** The populations form a Markov chain over the relaxed states, integrated by backward Euler with a sparse LU factorisation. The pool is solved inside every implicit step, by Newton iteration on the four element potentials (Cs, Pb, DOPA, TOPO; gauge $\lambda_\mathrm{Br} = 0$) with the exact Jacobian, including the ligands held in the shells. Step control is that of the CdSe code: the largest change of the potentials and of the logarithm of the number of dots per step, and of the mean size once dots exist. Detailed balance is checked numerically to $10^{-13}$.
10. **Outputs.** Fractions of Cs and Pb in dots, number of dots, Pb-weighted mean size, share of Pb in the Cs-centred family and in cubes, ligand coverages, and the most populated states, against time.

### 9.1 Preliminary results

Two first runs at the reference reaction (0.13 mM Cs-DOPA, 0.52 mM PbBr₂, 5.2 mM TOPO), to 10 s, with the parameters above:

1. **With the Cs-centred entry from the pool.** Cs-centred clusters with 8 Pb (Cs₁₉Pb₈) form within about 10 ps, take up all the Cs, and stay at 8 Pb up to 10 s.
2. **Without that entry** (Pb-centred family only, rooted at Cs₄PbBr₆). Step states of the Cs₄Pb₂ type take up all the Cs within about 1 µs, then grow slowly, to a Pb-weighted mean of about 5 Pb at 10 s.

In both runs the scarce Cs is locked in small Cs-rich clusters, and nothing comes near the experimental size of 4.4 nm. We report this as a preliminary finding, not as a prediction; the candidate causes are listed in section 11.

## 10. Where the calculations run, and what they cost

| cluster | hardware | used for |
|---|---|---|
| Snellius (SURF, Netherlands) | NVIDIA A100 GPU nodes | all MACE work: relaxations, Hessians, molecular dynamics, ligand states |
| Snellius | AMD Genoa CPU nodes | xtb 6.8.0 solvation single points, surface areas |
| Hyperion (DIPC, Spain) | CPU nodes | Wulff scan and lineage; building the layer-step states |
| LUMI (EuroHPC, Finland), NHR (Germany) | GPU and CPU | used for our earlier CdSe map; not used for the CsPbBr₃ calculations to date |
| laptop | — | analysis, fits, the pool solver and the simulator |

Costs reported so far: the Wulff scan took 15 minutes on 32 CPU cores; the 463 Wulff-dot relaxations 11 A100 GPU-hours; the 3,840 layer-step relaxations 17.9 GPU-hours; the coverage series about 6 GPU-hours (about 200 relaxations). An xtb single point takes seconds up to 89 atoms. A full map with all layer steps up to 2,000 Pb is estimated at about 6,000 GPU-hours (steps from parents up to 600 Pb: about 340 GPU-hours), against an available allocation of roughly 960 A100 GPU-hours, which is why the map is built in stages around the states the simulator populates.

## 11. Known weaknesses and open questions

We list what we already know; we would like the auditor's view on how much each matters and how to fix it.

1. **Flagged contacts.** 169 of the 3,840 step states (4.4 %) and 6 of the 463 dots relax into contacts the lattice does not have: Br–Br below 2.9 Å (down to 2.43 Å; 93 states, mostly PbBr₂-terminated) or Pb–Pb below 3.6 Å (down to 3.02 Å; 81 states, mostly CsBr-terminated, 65 on {111}). Nearly all were built with a Pb holding only three Br. They are kept with their energies and flagged. We suspect MACE overbinding; the structures otherwise change little.
2. **Accuracy of MACE-MH-1 for these clusters.** No direct DFT benchmark of MACE-MH-1 on CsPbBr₃ clusters, PbBr₂·TOPO binding or the phosphinate exchange is reported in this plan yet. The free-species reaction energies, the ligand binding and the surface energies all rest on it.
3. **Single relaxation from a cubic start.** One relaxation per state, no global search. PbBr₂-terminated references land in different minima for different random rattles (spread 0.6–3.3 eV in a pilot of 4 dots), and the anneal check (section 5.4) finds minima up to 11.8 eV lower. The map energies are therefore noisy, most for PbBr₂-terminated and large states.
4. **Ethyl ligand models and conformer sampling.** Ethyl chains miss steric crowding and the conformational entropy of real chains. The real-chain correction (+0.10 eV) rests on one site and 4 placements, ±0.1 eV; the TOPO cap $\theta_{\max,\mathrm L}$ = 0.85 comes from ethyl placement. No real-chain TOPO calculation has been done.
5. **xtb failures on dense or large states.** CPCM-X fails on mid-size clusters, ddCPCM and CPCM-X on large states, and ALPB on the densest ligand shells; so ALPB has no independent cross-check on the large states.
6. **Solvation fit scatter.** $W = w_A S$ has one parameter, fitted through the origin on 12 states. On those states $W/N_{\mathrm{atoms}}^{2/3}$ is −0.26 to −0.32 eV for the 11 states up to 303 atoms but −0.48 eV for the 704-atom state, which dominates a through-origin fit. The absolute scale of ALPB for ionic clusters in hexane has no experimental or explicit-solvent anchor.
7. **No explicit solvent.** Hexane and the excess TOPO enter only through the implicit model and the ligand shells; specific solvent structure at the surface and ligand–solvent mixing are absent.
8. **Room-temperature kinetics.** At 298 K, barriers of a few tenths of an eV decide the outcome, while the uncertainties in sections 5–8 are of that size. The kinetic model has no intrinsic barriers ($\Omega_\mathrm{top}$ is set by the carrier cost or the product), the prefactors are estimated, and $s_\mathrm{iso}$ is a guess.
9. **Missing Cs-centred intermediates below 8 Pb.** The Cs-centred family is entered directly at 8 Pb; there is no computed path from the pool to it, so its nucleation rate depends on the entry rule alone.
10. **Concentrations and what the pool leaves out.** The concentrations now come from the supplement's tables (section 1), but three points remain:
    - the stock concentrations are the nominal ones;
    - one dilution label (34 µM) does not match the tabulated volumes (66 µM);
    - the free DOPA acid of the Cs-DOPA stock (roughly 4–5 per Cs, and 10–15 times more in two control reactions) is not a species in the pool.

    At these dilute conditions the Cs-DOPA coverage sits close to its midpoint, so it is sensitive to every term of $g_\mathrm{X}$.
11. **Cs locked in small Cs-rich clusters.** In the first simulator runs (section 9.1), all the Cs ends up in small Cs-rich clusters within a microsecond at most, and the dots do not grow towards the experimental size. We have not established the cause. Candidates, as open questions:
    - the direct-entry rule for the Cs-centred family (entry at 8 Pb, with no computed path below it);
    - Cs stabilisation in solution that the pool lacks, such as Cs-DOPA aggregates with the excess DOPA acid of the stock (item 10);
    - the accuracy of the smallest map states: MACE-MH-1 on few-atom clusters, the constant of the $F^{\mathrm{vib}}$ fit, and the surface law $w_A S$ for solvation, all of which weigh most on tiny clusters.
12. **Smaller points.** $F^{\mathrm{vib}}$ is a three-parameter linear fit (rms 0.09 eV) extrapolated to 4,458 atoms; rotational symmetry numbers are 1 for most species (for $T_d$ Cs₄PbBr₆ this omits $k_BT\ln 12 \approx$ 0.06 eV); a single filling order is used per layer step; the Pb-centred family depends on Cs₄PbBr₆ as its only root.

## 12. Questions for the auditor

### 12.1 Chemistry and physics

- Is a reference map of bare, Br-only CsPbBr₃ plus Langmuir ligand shells a sound description of the TOPO/Cs-DOPA synthesis? Are the two surface rules (Cs-DOPA only on outer CsBr layers; TOPO only on open Pb) chemically right?
- Are the charge rules (remove outer Cs only; otherwise add Br on open Pb) and the neutral-unit growth steps chemically reasonable for a polar perovskite surface?
- Is the precursor pool complete? Are there species (for example PbBr₃⁻ ion pairs, larger Cs-DOPA aggregates, protonated species, Pb(DOPA)₂ adducts) whose omission would change the chemical potentials?
- Is the grand-canonical bookkeeping (element potentials, gauge, mass balance with shells) correct and complete?
- Is $\Omega_\mathrm{top} = \max(\Omega_a + w_c, \Omega_b)$, with the total element as carrier and no island barrier, a defensible kinetic model for monomer incorporation, which the paper identifies as rate limiting?

### 12.2 Strengths and weaknesses

- Which parts of the approach do you consider strong and worth keeping?
- Rank the weaknesses of section 11, and any others you find, by how much they could change the predicted trends.

### 12.3 Improvements

- For each important weakness, what would you do instead, and at what cost in compute and effort? We are particularly interested in: a DFT benchmark set for MACE-MH-1 on these clusters; a better solvation anchor (DFT with SMD, or explicit hexane); real-chain ligands and their crowding; and how to handle relaxation noise without relaxing every state many times.

### 12.4 Validation against experiment

Which observations should the model reproduce first, and which would falsify it? Candidates:

- cubes in most syntheses against spheroids (rhombicuboctahedra) under TOPO/Cs-DOPA;
- size against TOPO (TOPO:Pb 5 → 20: 3.5 → 8.7 nm, 15× fewer dots) and against dilution (8.2 → 3.4 nm over a sevenfold dilution), with the concentrations of section 1;
- size against PbBr₂ at fixed Cs-DOPA (0.5 → 2 mM: 4.4 → 7.0 nm), against the Pb:Cs ratio (tunable from 2 to 8, no effect above 8), and Cs₄PbBr₆ at Pb:Cs = 1;
- excess DOPA having no effect on size;
- growth times of minutes, and separated nucleation and growth.

### 12.5 Form of the reply

A written report with: an overall verdict on the approach; findings ranked as critical, important or minor, each with its reason and a suggested remedy and cost; and the validation steps in priority order. We can provide the structures, the data files of every term and the code (Python: builder settings, relaxation, Hessians, pool solver, shell model, simulator) on request.

## 13. Where the data and files are

Nothing here is public yet; files are shared with the auditor on request. The working folders are not yet under version control.

### 13.1 On the local computer

The root is `~/Documents/University/escience/qd-workflows/.claude/worktrees/cspbbr3-pilot/docs/plans/cspbbr3_pilot/` (branch `claude/cspbbr3-pilot` of the qd-workflows repository); folders below are relative to it.

| what | where | contents |
|---|---|---|
| paper and supplement | `~/Downloads/science.abq3616.pdf`, `science.abq3616_sm.pdf` | Akkerman et al. 2022; Tables S1–S3 give the reactions |
| supplement concentrations | `audit/si_conditions/` | `si_cov.py` (read-only pool solve), `si_cov.json` (concentrations, potentials, coverages) |
| builder | `~/Documents/University/escience/QD_builder` (main, 3cee96a) | ABX₃ code; `examples/library/cifs/CsPbBr3_cubic.cif`; perovskite recipes `examples/library/cspbbr3_cubic*.yaml`; phosphinate ligand on branch `feat/phosphinate-anion` (not yet committed) |
| free monomers (m = 1) | `m1/` | starts and minima, `out/choice.json`; octahedral starts (Cs₄PbBr₆, Cs₃PbBr₅) in `oct/` |
| pilots | `pilot/`, `pilot2/` | first builds and 5 ps molecular dynamics |
| Wulff scan and lineage | `p2/` | `scan_pvk.py`, `lineage_pvk.py`, results in `res/` |
| layer-step generation | `p4steps/` | `steps_pvk.py`, `tasks.json` |
| Wulff-dot relaxations | `p4relax/` | `relax_map.py`; `out/rows_*.jsonl` (energies), `out/xyz/` (relaxed), `xyz_in/` (as built), `out/check.json` (contacts, contraction) |
| layer-step relaxations | `p4relax_steps/` | same layout; `states.json` (labels and steps per key) |
| Cs-DOPA single-site pilot | `p3x/` | builds, `analysis.json` |
| relaxed map | `p5map/` | `pack_map.py`, `free_ref.json` (monomer references, bulk); `page/data/states.json` (one record per state: key, kind, counts, energy, translational and rotational free energy, $\Omega^0$, flags); structures in `page/data/s00–s42.json` |
| family tree | `tree/` | `steps_page.json`, `structs.json` |
| calibration, ligands, solvation, simulator | `p6cal/` | see below |

Inside `p6cal/`:

- **Calibration:** `calset.json` lists the 25 states. `cal_results.json` holds the free species, reaction free energies, the vibrational free energy of each calibration state, the anneal energies and the ligand single sites. Structures are in `out/tight/`, `out/anneal/` and `out/prec/`.
- **Ligands:** single sites in `lig/` and `lig.json`; the coverage series in `cov/`, `cov.json` and `cov_fit.json`; the shell parameters in `coverage.json`; the real chain in `chain/`, `chain.json` and `out/chain/`; site counts per state in `sites.json`.
- **Solvation:** `W_ALPB.json`, `W_ddCPCM.json` and `W_CPCM-X.json` for the free species; `W_dots.json` for the 12 bare states; raw xtb output in `out/free_gsolv.json`, `out/chain_gsolv.json` and `out/xtb_cov/`.
- **Growth graph:** `graph.json`.
- **Code:** `hess.py` (calculator, relaxation, Hessians), `cal.py`, `precursors.py`, `analyse_cal.py`, `build_lig.py`, `build_cov.py`, `fit_cov.py`, `coverage.py`, `build_chain.py`, `relax_chain.py`, `sites.py`, `pool.py`, `shell.py`, `surface.py`, `graph.py`, `network_growth_pvk.py` (the growth simulator, ported from the CdSe network growth code).
- **Still to come from Snellius:** `surface.json`, the surface areas of all states.

The xtb solvation test (scripts, per-species results for every model, reaction terms) is in `~/Library/Application Support/Claude/side-session-notes/local_006015ba-1ba3-4365-8d47-dc29e122bfae/xtb_test_files/`.

### 13.2 On the clusters

| cluster | where | contents |
|---|---|---|
| Snellius | `~/cspbbr3/pilot/`, `~/cspbbr3/pilot2/` | pilot runs |
| Snellius | `~/cspbbr3/p3x/` | Cs-DOPA single-site pilot |
| Snellius | `~/cspbbr3/p4relax/`, `~/cspbbr3/p4relax_steps/` | map relaxations: inputs, task lists, `out/` (copied to the laptop) |
| Snellius | `~/cspbbr3/p5map/` | free-monomer references (`free_ref.py`) |
| Snellius | `~/cspbbr3/p6cal/` | calibration Hessians, anneal, ligand states, coverage series, real chain, surface areas (running) |
| Snellius | `~/software/mace-env`, `~/software/mace_models/macemh1model`, `~/software/mlip-bench` | MACE environment, MACE-MH-1 model, compiled MACE (symmetrix) |
| Snellius | `/scratch-shared/iinfante/xtb/6.8.0`, `/scratch-shared/iinfante/xtb/tests` | xtb 6.8.0 and the solvation tests (this area is purged after a few weeks; results are copied to the laptop) |
| Hyperion | `/scratch/iinfante/cspbbr3_p2/` | Wulff scan; `steps/` with `tasks.json`, `res/rows`, `res/xyz`, `steps_states.json` (all built layer-step states, including those not yet relaxed) |
| Hyperion | `/scratch/iinfante/escience/qdw-test/QD_Builder` | the builder copy used for the scan and steps (3cee96a) |

### 13.3 Companion pages (private, shared on request)

- Plan and decisions: https://claude.ai/artifact/2wrrsgWJY66WbhwE9PnEiC
- Relaxed map with structures: https://claude.ai/artifact/N3iDcKMVo6NHZCA9KE3k4c
- Family tree of the Wulff dots: https://claude.ai/artifact/XXiN5tenCNMfgHTzysvAR5
- Dot shapes: https://claude.ai/artifact/3ymHukZ6dAnwHgrHaB44LE
- System and nomenclature: https://claude.ai/artifact/49Qx7SWFmyvEnSg5pKLk9i
- xtb solvation test: https://claude.ai/artifact/3hUd59QvousMFwYcebNVmx

## Appendix A. Numbers at a glance

| quantity | value |
|---|---|
| unique Wulff dots in the scan | 1,412 (1–1,984 Pb), from 1,762 cuts |
| relaxed map states | 4,303 (463 Wulff dots, 3,840 layer steps) |
| largest relaxed state | 4,458 atoms (1,000 Pb) |
| growth graph | 3,239 states, 3,330 edges; Pb-centred 1,866, Cs-centred 1,371 |
| flagged states | 175 (169 steps, 6 dots) |
| $F^{\mathrm{vib}}$ fit | a = −0.132, b = −0.183, c = +0.21 eV; rms 0.09 eV (24 states) |
| anneal energy gain (not used) | 0 to −11.8 eV on 25 states |
| solvation of dots | $w_A \approx$ −3.1 meV/Å², 12 states, 14–704 atoms |
| Cs-DOPA per ligand | g = +0.16 eV (with +0.10 eV real-chain correction) |
| TOPO per ligand | g = −0.47 eV; $\theta_{\max}$ = 0.85 |
| ligand interaction | w ≈ 0 (±0.05 eV per ligand) |
| temperature, standard state | 298.15 K, 1 mol/L |
| reference reaction (supplement) | 0.52 mM PbBr₂, 0.13 mM Cs-DOPA, 5.2 mM TOPO → 4.4 nm |
| Cs-DOPA coverage, reference reaction | $\theta_\mathrm{X} \approx$ 0.40 (0.06–0.70 over the supplement's reactions) |

## Appendix B. Abbreviations

| abbreviation | meaning |
|---|---|
| ALPB | analytical linearized Poisson–Boltzmann implicit solvation |
| CPCM-X | extended conductor-like polarizable continuum model (COSMO-RS type) |
| Cs-DOPA | caesium diisooctylphosphinate |
| D3(BJ) | Grimme's D3 dispersion correction with Becke–Johnson damping |
| ddCPCM | domain-decomposition conductor-like polarizable continuum model |
| DFT | density functional theory |
| FIRE, LBFGS | fast inertial relaxation engine; limited-memory BFGS optimiser |
| GFN2-xTB | geometry, frequency, non-covalent extended tight-binding, version 2 |
| MACE-MH-1 | Multi-Atomic Cluster Expansion foundation model, MH-1 release |
| OMat, PBE | Open Materials training data computed with the PBE functional |
| PHVA | partial Hessian vibrational analysis |
| qRRHO | quasi-rigid-rotor harmonic-oscillator free energy |
| TOPO | trioctylphosphine oxide (modelled as Et₃PO) |
| vdW | van der Waals |
