# Theory: self-trapped excitons and photoluminescence from ΔSCF

This document is the theoretical background shared by all projects in this folder:

- `Cs2AgBiBr6-delta-scf/`
- `delta-scf-qe/`
- `delta-scf-cp2k/`
- `delta-scf-vasp/`
- `Rb2HfCl6-delta-scf-qe/`

It explains what a self-trapped exciton (STE) is and how ΔSCF describes it, then derives every quantity that the analysis scripts (`analyze_*.py`) print: the four transition energies, the relaxation energies, ΔQ, ħΩ, the Huang–Rhys factor S, the PL line shape L(E, T) and FWHM(T). It closes with how to compare these with experiment, and where the model stops being valid.

For how to *run* the projects, see [GUIDE.md](GUIDE.md).

---

## Contents

1. [Excitons in solids](#1-excitons-in-solids)
2. [Self-trapping: why an exciton localises](#2-self-trapping-why-an-exciton-localises)
3. [Adiabatic potential energy surfaces and the Franck–Condon principle](#3-adiabatic-potential-energy-surfaces-and-the-franckcondon-principle)
4. [ΔSCF: excited states from constrained-occupation DFT](#4-δscf-excited-states-from-constrained-occupation-dft)
5. [The functional: why hybrids are needed for STEs](#5-the-functional-why-hybrids-are-needed-for-stes)
6. [Periodic supercells, Γ-point sampling and band folding](#6-periodic-supercells-γ-point-sampling-and-band-folding)
7. [The four-point scheme](#7-the-four-point-scheme)
8. [The one-dimensional configuration-coordinate model](#8-the-one-dimensional-configuration-coordinate-model)
9. [Theory of the luminescence line shape](#9-theory-of-the-luminescence-line-shape)
10. [Temperature dependence: width, peak shift, quenching](#10-temperature-dependence-width-peak-shift-quenching)
11. [Spin–orbit coupling](#11-spinorbit-coupling)
12. [Comparing with experiment](#12-comparing-with-experiment)
13. [Accuracy and limitations](#13-accuracy-and-limitations)
14. [Symbols and units](#14-symbols-and-units)
15. [References](#15-references)

---

## 1. Excitons in solids

Absorbing a photon above the band gap promotes an electron from the valence band to the conduction band. The electron (charge −e) and the hole left behind (+e) attract each other through the Coulomb interaction screened by the crystal. Their bound state is an **exciton**.

Two limiting pictures:

| | Wannier–Mott exciton | Frenkel exciton |
|---|---|---|
| size | many lattice constants | one site / one molecular unit |
| typical materials | covalent semiconductors (GaAs, Si), 3D lead-halide perovskites | molecular crystals, alkali halides, 0D metal halides |
| binding energy | meV – tens of meV | 0.1 – 1 eV and more |
| description | hydrogen-like, effective mass + dielectric screening | localised electron–hole pair on one unit |

In the hydrogenic (Wannier) limit, with reduced mass μ* = (1/m_e* + 1/m_h*)⁻¹ and dielectric constant ε:

```
E_b = (μ*/m₀) / ε² · 13.606 eV          (exciton Rydberg)
a_X = ε / (μ*/m₀) · 0.529 Å             (exciton Bohr radius)
```

Heavy carriers and weak screening give small, strongly bound excitons. That is the situation in most halide double perovskites and in 0D hexahalides such as Rb₂HfCl₆. Their bands are flat because the metal–halide units are weakly connected (low "electronic dimensionality"), so the effective masses are large.

An exciton described so far is still a **free exciton (FE)**: a Bloch-like state that moves through a rigid lattice. The next section adds the lattice.

---

## 2. Self-trapping: why an exciton localises

### 2.1 Competition between kinetic and lattice energy

A carrier that localises within a radius *a* pays **kinetic energy** of order ħ²/(2m*a²), relative to the bottom of the band. In exchange, it can **distort the lattice** around itself and gain a relaxation (polarisation, deformation) energy. In the continuum model with a short-range (deformation-potential) coupling in 3D, the energy is

```
E(a) ≈ ħ²/(2m* a²) − C / a³
```

- small *a*: the attractive term wins, so the energy can drop into a collapsed, strongly localised state;
- large *a*: kinetic energy wins, so the carrier stays free.

**Small polaron / self-trapped state.** In 3D the two regimes are separated by an **energy barrier**. Free and self-trapped states can coexist: the free state is metastable, or the STE is. This is the Rashba–Toyozawa picture. On a lattice the collapse is stopped at one site or one bond. The result is a **small polaron** for a single carrier, and a **self-trapped exciton** when an electron–hole pair traps together.

### 2.2 When does self-trapping win?

Compare the lattice relaxation energy at full localisation, E_LR, with the **half bandwidth** B of the band involved (B ≈ the kinetic energy given up by localising on one site):

```
g = E_LR / B          g ≳ 1 : self-trapped state is the ground state of the exciton
                      g ≪ 1 : free exciton is stable
```

What favours self-trapping:

- **Flat bands** (small B): heavy holes in halide p bands, isolated octahedra in 0D compounds (Rb₂HfCl₆, Cs₂HfCl₆), weakly coupled octahedra in double perovskites (Cs₂AgBiBr₆, Cs₂AgInCl₆).
- **Soft, ionic lattices** (large E_LR): halides, with low-frequency, strongly coupled metal–halide modes.
- **Orbital degeneracy**, which gives a **Jahn–Teller** distortion. A d⁹ hole on Ag⁺ (formally Ag²⁺) or an electron in a degenerate t₂g level of a d⁰ ion (Hf⁴⁺, Zr⁴⁺) gains first-order energy from symmetry-lowering distortions.

Electronic dimensionality matters as much as structural dimensionality. In 0D compounds the barrier to self-trapping is small or absent, so STE formation is fast and efficient. This is why 0D metal halides are efficient broadband emitters.

### 2.3 Common STE structures in halides

| type | hole | electron | lattice signature | example materials |
|---|---|---|---|---|
| V_k + electron | X₂⁻ dimer between two halide ions (bond shortens to ~2.6–2.8 Å for Cl) | diffuse, around the V_k centre | two halides move toward each other | alkali halides (classic STE) |
| on-site Jahn–Teller | on the ligands of one [MX₆] octahedron | on the metal d (or s/p) orbital | axial elongation or compression of one octahedron | Cs₂AgInCl₆, Cs₂AgBiBr₆ (AgBr₆), A₂MCl₆ (M = Zr, Hf) |
| metal-centred (s² ions) | metal s² → sp | metal p | distortion of one Sb³⁺/Bi³⁺/Pb²⁺ unit | Sb³⁺/Bi³⁺-based 0D halides, dopants |

The candidate geometries differ, so the ΔSCF relaxation must start from a seed that breaks the symmetry toward one of them (Section 4.5). Each project's README lists the seeds for its material. **Always try more than one and keep the lowest E_e(R_e).**

### 2.4 Consequences for luminescence

Once trapped, the exciton sits in a deep minimum of the excited-state energy surface, far from the ground-state geometry. Emission from there gives:

- a **large Stokes shift** (hundreds of meV to > 1 eV);
- a **broad band** (FWHM of a few hundred meV) that **broadens with temperature**;
- often **long lifetimes** (µs), because the lowest STE is triplet-like.

Sections 7–10 turn this picture into numbers.

---

## 3. Adiabatic potential energy surfaces and the Franck–Condon principle

### 3.1 Born–Oppenheimer surfaces

Electrons are much lighter than nuclei, so for every nuclear configuration **R** = (R₁ … R_N) the electrons sit in an eigenstate of the electronic Hamiltonian. Its energy, plus the nuclear repulsion, defines a **potential energy surface (PES)**:

```
ground state:   E_g(R)
excited state:  E_e(R)          (the lowest exciton)
```

The nuclei move on these surfaces. The minima are the equilibrium geometries **R_g** (ground state) and **R_e** (relaxed exciton = STE).

### 3.2 Franck–Condon principle

An optical transition takes ~fs, much faster than nuclear motion (~100 fs). Transitions are therefore **vertical**: the electronic state changes at fixed nuclear geometry.

- **Absorption** starts at R_g, from the bottom of E_g, and lands high on E_e. The lattice then relaxes down E_e to R_e (self-trapping, ps).
- **Emission** starts at R_e, from the bottom of E_e, and lands on E_g at R_e, i.e. on the repulsive side of the ground-state surface. The ground state then relaxes back to R_g.

The asymmetry between these two paths is the Stokes shift. All of this needs only **four points** on the two surfaces (Section 7). The vibrational structure around those points gives the line shape (Section 9).

---

## 4. ΔSCF: excited states from constrained-occupation DFT

### 4.1 Idea

Kohn–Sham DFT normally fills the lowest N orbitals (aufbau). **ΔSCF** fills them differently: one electron is removed from the highest occupied level (**hole**, h) and placed in the lowest unoccupied level (**electron**, e). The density is then made self-consistent **with these occupations**:

```
ρ(r) = Σ_i f_i |ψ_i(r)|²,     f_h = 0,  f_e = 1   (all other f_i as in the ground state)
E_exc = E[ρ_excited] − E[ρ_ground]
```

Because the orbitals relax around the hole and the electron, ΔSCF includes:

- **orbital relaxation**, i.e. screening of the electron–hole pair by all other electrons;
- **electron–hole attraction**, through the Hartree and exchange–correlation terms, at the level of the chosen functional.

A ΔSCF state is a stationary point of the energy functional, so **Hellmann–Feynman forces** are available. The geometry can be relaxed *on the excited-state surface*. That is what makes ΔSCF practical for STEs: an excited-state geometry optimisation of a 70–300-atom supercell is routine with ΔSCF, but out of reach for GW-BSE.

### 4.2 Formal justification and its limits

Hohenberg–Kohn DFT is a ground-state theory. Gunnarsson and Lundqvist showed that it extends to the **lowest state of each symmetry**, in particular each spin symmetry. Two consequences:

- The **lowest triplet** (S_z = 1) is the ground state of the S_z = 1 sector. A ΔSCF triplet exciton is therefore on the firmest footing. This is the default `exciton_spin: "triplet"` in all projects.
- Other ΔSCF states (singlets, higher excitations) are **non-aufbau** solutions. They are physically very useful and usually accurate to a few tenths of an eV, but they are saddle points of the functional, not minima. The SCF can **collapse** back to the ground state (variational collapse). Projects guard against it in two ways: by fixing occupations by band index (QE `from_input`, VASP `FERWE`/`FERDO`), or with the maximum-overlap method (CP2K `&MOM`, which follows the orbitals that overlap most with the previous step).

### 4.3 Triplet and singlet: the spin purification

With one hole (h) and one electron (e) in different spatial orbitals, there are four spin states: one singlet (S) and three triplets (T, S_z = −1, 0, +1). ΔSCF with single determinants gives:

| scheme | determinant | S_z | spin character | energy |
|---|---|---|---|---|
| `triplet` | h↓ removed, e↑ added | +1 | pure triplet | E_T |
| `mixed` | h↑ removed, e↑ added (same spin) | 0 | ½ singlet + ½ triplet (S_z = 0) | E_M = ½(E_S + E_T) |

The mixed determinant is not a spin eigenstate. With the S_z = 0 triplet degenerate with the S_z = 1 triplet, its energy is the average, which gives the **Ziegler–Rauk–Baerends sum rule**:

```
E_S ≈ 2 E_M − E_T            (same geometry)
E_S − E_T = 2 (E_M − E_T) = 2K     K = exchange integral of h and e
```

For strongly localised STEs the singlet–triplet splitting 2K can reach 0.1–0.3 eV. Without SOC, emission from the triplet is spin-forbidden, which explains long PL lifetimes. With heavy elements, SOC mixes singlet and triplet (Section 11).

### 4.4 Implementation in the codes

| code | triplet | mixed / singlet-like |
|---|---|---|
| QE (`pw.x`) | `nspin=2`, `occupations='from_input'`, explicit OCCUPATIONS per spin | same, different OCCUPATIONS |
| CP2K | `UKS`, `MULTIPLICITY 3` (ordinary SCF, OT) | `&MOM` `DEOCC_ALPHA N`, `OCC_ALPHA N+1` |
| VASP | `ISPIN=2`, `NUPDOWN=2` (or `ISMEAR=-2` + `FERWE`/`FERDO`) | `ISMEAR=-2`, `FERWE`/`FERDO` |

With full noncollinear SOC (`soc: "full"`, QE and VASP), S_z is no longer a good quantum number. A single list over spinors is used instead: spinor N emptied, spinor N+1 filled.

### 4.5 Breaking the symmetry

In a perfect crystal every equivalent site is identical. A ΔSCF relaxation started from the ideal structure can stay delocalised: the forces that would localise the exciton vanish by symmetry. The workflows therefore start step 02 from a **seed**:

| seed mode | distortion |
|---|---|
| `jt` | Jahn–Teller: two axial neighbours out, four equatorial neighbours in |
| `breathing` | radial expansion or contraction of one coordination shell |
| `local_rattle` | random displacements of one site and its neighbours |

All three add a small global random rattle. The relaxation then finds the nearest local minimum. **Different seeds can give different STEs** (on-site Jahn–Teller versus X₂⁻ dimer, metal- or ligand-centred). Compare their E_e(R_e): the lowest is the predicted STE. Others may be metastable and can also emit (multi-band PL).

---

## 5. The functional: why hybrids are needed for STEs

Semilocal functionals (LDA, PBE) suffer from **self-interaction / delocalisation error**: the energy is a convex function of fractional charge instead of piecewise linear. A delocalised charge is artificially stabilised, which has two consequences:

- band gaps are underestimated;
- **polarons and STEs are often not obtained at all**: the hole spreads over the whole supercell and λ_e ≈ 0.

**Hybrid functionals** mix a fraction α of exact (Fock) exchange into the GGA exchange:

```
E_xc^hyb = α E_x^HF + (1 − α) E_x^PBE + E_c^PBE                 (PBE0: α = 0.25)
HSE: the Fock part is short-range only (screening μ ≈ 0.2 Å⁻¹ ≈ 0.106 bohr⁻¹)
```

They reduce the delocalisation error roughly in proportion to α. Localisation, λ_e, ΔQ and S all **depend on α**. How to choose it:

1. **Gap matching** (practical, used here). Tune α so that the computed gap (+ SOC correction) matches the experimental optical/fundamental gap. Do this in the primitive cell (step 00) or the supercell ground state.
2. **Koopmans' condition** (more rigorous). For a localised hole, the occupied hole-level energy in the (N−1) system should equal the unoccupied one in the N system at the same geometry. The total energy is then linear in the occupation of that level. An α that satisfies it is free of delocalisation error *for that state*.

In practice: compute with a PBE0/HSE α tuned to the gap, then check the robustness of the STE with ±0.05 in α. If localisation disappears when α decreases slightly, report this.

---

## 6. Periodic supercells, Γ-point sampling and band folding

### 6.1 Why a supercell and why Γ only

The STE breaks translational symmetry, so it must be modelled in a **supercell**: a periodic repetition of the primitive cell, defined by an integer matrix M with A_i = Σ_j M_ij a_j. A localised object only needs the **Γ point** of the supercell. This is also where ΔSCF occupations are easy to define: one set of bands, no k-dependent occupations.

### 6.2 Band folding: the band edges must be at Γ

A k-point **k** of the primitive Brillouin zone (reduced coordinates) appears at Γ of the supercell if and only if

```
M · k ∈ ℤ³
```

If the VBM or CBM does not fold onto Γ, the Γ-only calculation misses the true band edges. The exciton energy is then wrong by the corresponding band offset. Examples:

- **Cs₂AgBiBr₆:** VBM at X, CBM at L. A 2×2×2 supercell of the primitive FCC cell folds both onto Γ.
- **Conventional cubic cell** of an FCC lattice: folds X but not L.

This is why step 00 of every workflow computes the band edges of the primitive cell, and why the automatic supercell search requires that both edges fold.

### 6.3 Finite-size effects

- **The STE itself** is localised (a few Å) and neutral. Its interaction with periodic images is dipolar or quadrupolar and decays quickly; 12 Å between images is usually enough, but check one larger cell.
- **The free exciton at R_g** (step 03) is *not* small. In the supercell it is artificially confined, so E_e(R_g) is "the exciton in a box of this size". Two consequences:
  - E_abs from ΔSCF approximates the lowest absorption only roughly; it converges slowly with cell size.
  - λ_e = E_e(R_g) − E_e(R_e) contains part of this confinement energy, so the true self-trapping energy relative to the free exciton is somewhat smaller.

  E_em, λ_g, ΔQ, ħΩ_g and S_em all refer to the localised STE and converge much faster. **The emission side is the reliable side.**
- **No charge correction** is needed: the excitation is neutral.

---

## 7. The four-point scheme

Four total energies give the whole optical cycle. Subscripts: g = ground state, e = ΔSCF exciton. Geometries: R_g, R_e = their relaxed structures.

| energy | step | how |
|---|---|---|
| E_g(R_g) | 01 | ground state, relaxed |
| E_e(R_e) | 02 | exciton, relaxed on the excited surface (the STE) |
| E_e(R_g) | 03 | exciton, single point at R_g |
| E_g(R_e) | 04 | ground state, single point at R_e |

```
vertical absorption   E_abs  = E_e(R_g) − E_g(R_g)
vertical emission     E_em   = E_e(R_e) − E_g(R_e)          ≈ PL peak
zero-phonon line      E_ZPL  = E_e(R_e) − E_g(R_g)
excited-state relaxation (self-trapping energy)
                      λ_e    = E_e(R_g) − E_e(R_e)   ≥ 0
ground-state (Franck–Condon) relaxation
                      λ_g    = E_g(R_e) − E_g(R_g)   ≥ 0
Stokes shift          E_abs − E_em = λ_e + λ_g
identities            E_abs = E_ZPL + λ_e,    E_em = E_ZPL − λ_g
```

These relations are exact for the four computed energies and hold whatever the shape of the surfaces. Harmonicity is assumed only in the next section, when the four points are interpolated with parabolas.

The four points and the optical cycle (numbers in brackets = workflow step):

```
 energy
   │
   │  E_e(R_g) ●  [03]
   │           │ ╲
   │           │   ╲  λ_e  (self-trapping, on the excited surface)
   │     E_abs │     ╲
   │           │       ●  E_e(R_e)  [02]   ← the STE
   │           │       │
   │           │       │ E_em   (PL)
   │           │       ▼
   │           │       ●  E_g(R_e)  [04]
   │           │     ╱
   │           │   ╱  λ_g  (relaxation on the ground surface)
   │  E_g(R_g) ●╱  [01]
   └───────────┴───────┴─────────── Q
             Q = 0    Q = ΔQ
            (R_g)     (R_e)
```

`analyze_*.py` draws the same diagram to scale from your numbers (`results/fig_cc_diagram.png`).

---

## 8. The one-dimensional configuration-coordinate model

### 8.1 Mass-weighted configuration coordinate

The displacement from R_g to R_e involves many atoms. It is projected onto **one** collective coordinate along the straight line between the two geometries, weighted by the atomic masses m_i:

```
ΔQ² = Σ_i m_i |R_e,i − R_g,i|²             (amu Å²)
ΔR² = Σ_i |R_e,i − R_g,i|²                 (Å²)
R(Q) = R_g + (Q/ΔQ)(R_e − R_g)
```

The rigid translation is removed and minimum-image differences are used. The **participation ratio** of the squared displacements (≈ number of atoms that move appreciably) is printed as a localisation measure:

```
PR = (Σ_i d_i²)² / Σ_i d_i⁴,      d_i = |R_e,i − R_g,i|
```

Mass weighting makes Q the natural coordinate for a harmonic oscillator, with kinetic energy ½ Q̇².

### 8.2 Harmonic surfaces and effective phonon energies

Both surfaces are approximated by parabolas along Q:

```
E_g(Q) = ½ Ω_g² Q²
E_e(Q) = E_ZPL + ½ Ω_e² (Q − ΔQ)²
```

Evaluate them at the other state's minimum:

```
λ_g = E_g(ΔQ) − E_g(0) = ½ Ω_g² ΔQ²
λ_e = E_e(0) − E_e(ΔQ) = ½ Ω_e² ΔQ²
```

This gives the **effective phonon energies**:

```
ħΩ_g = ħ √(2 λ_g) / ΔQ          ħΩ_e = ħ √(2 λ_e) / ΔQ
```

With λ in eV and ΔQ in amu^½ Å, ħ√(eV/(amu Å²)) = 64.654 meV:

```
ħΩ [meV] = 64.654 · √(2 λ[eV]) / ΔQ[amu^½ Å]
```

ħΩ is an *effective* frequency: the curvature of the surface along the specific STE distortion. It is not a particular phonon of the crystal, but it is usually close to the dominant metal–halide stretching and bending frequencies (a few to ~30 meV in halides).

### 8.3 Huang–Rhys factor

The **Huang–Rhys factor** is the relaxation energy in units of the vibrational quantum:

```
S_em  = λ_g / ħΩ_g          (emission)
S_abs = λ_e / ħΩ_e          (absorption)
```

S is the average number of phonons emitted during the transition. The coupling regimes:

| S | regime | spectrum |
|---|---|---|
| S < 1 | weak coupling | sharp ZPL dominates |
| 1 ≲ S ≲ 5 | intermediate | resolved phonon sidebands |
| S ≳ 10 | strong coupling, typical STE | broad Gaussian band, invisible ZPL |

STEs in halide perovskites and hexahalides typically have S ≈ 10–50 and ħΩ ≈ 10–30 meV.

### 8.4 Validity of the harmonic approximation

The four-point energies are exact (Section 7). The 1D-CC model adds two assumptions: a single effective mode, and harmonic surfaces. A cheap check is the ratio ħΩ_e/ħΩ_g:

- **ratio ≈ 1** (equal curvature): the standard displaced-oscillator model applies.
- **ratio far from 1** (e.g. < 0.7 or > 1.4): anharmonicity, or a change in the character of the distortion. The two line-shape models in the scripts (Section 9) then differ. Calculate a few points along Q (interpolated geometries, ΔSCF single points) to map the surface if needed.

---

## 9. Theory of the luminescence line shape

### 9.1 Fermi's golden rule for spontaneous emission

The rate of spontaneous photon emission at energy E = ħω from the thermally populated excited state:

```
L(E, T) ∝ n_r E³ |μ_eg|² · A(E, T)

A(E, T) = Σ_m p_m(T) Σ_n |⟨χ_g,n | χ_e,m⟩|² δ(E_ZPL + ε_e,m − ε_g,n − E)
```

| symbol | meaning |
|---|---|
| E³ | photon density of states × energy (Einstein A coefficient; spontaneous emission ∝ ω³) |
| μ_eg | electronic transition dipole, assumed independent of Q (**Condon approximation**) |
| χ | vibrational wavefunctions of the two surfaces |
| p_m | Boltzmann occupation of the initial vibrational state m (energy ε_e,m) |
| A(E, T) | **normalised spectral function**, which contains all the vibronic physics |

The prefactor E³ is applied by the scripts (`--no-cubic` switches it off). For **absorption**, the prefactor is E¹ instead, and the sign of the phonon progression is reversed.

### 9.2 Generating function: displaced harmonic oscillators

For one mode of the same frequency Ω in both states, displaced by ΔQ, the Fourier transform of A has a closed form (Lax; Kubo–Toyozawa):

```
G(t) = exp{ S [ (n̄+1) e^{−iΩt} + n̄ e^{iΩt} − (2n̄+1) ] },     n̄ = 1/(e^{ħΩ/kT} − 1)
A(E) = (1/2πħ) ∫ dt e^{i(E − E_ZPL)t/ħ} G(t)
```

Expanding the exponential with the generating function of the modified Bessel functions gives a sum of lines at E_ZPL − pħΩ. Here p is the net number of phonons created (p < 0 means phonons absorbed, possible at T > 0):

```
A(E) = Σ_p W_p δ(E − E_ZPL + pħΩ)
W_p(T) = exp[−S(2n̄+1)] · ((n̄+1)/n̄)^{p/2} · I_p( 2S √(n̄(n̄+1)) )
```

At T = 0 (n̄ = 0) this becomes the **Poisson distribution**:

```
W_p(0) = e^{−S} S^p / p!          p = 0, 1, 2, …
```

- The **ZPL weight** is e^{−S}, which is negligible for S ≳ 10.
- The **centre of mass** of the band is at E_ZPL − SħΩ = E_ZPL − λ_g = E_em, i.e. the vertical emission energy.

Each line is broadened by a Gaussian of width σ_inh (`--sigma`, default 20 meV). It represents inhomogeneous broadening and all the modes outside the effective one. This is the **"quantum 1D Huang–Rhys"** model in the scripts. It uses ħΩ_g and S_em, and the Bessel weights are evaluated in log space for numerical stability at large S.

### 9.3 Semiclassical limit: Gaussian band and the "coth law"

For S ≫ 1 the progression merges into a Gaussian. The result can be derived directly, and allowing **different curvatures** Ω_e ≠ Ω_g:

1. **Initial distribution.** Before emission, Q fluctuates around ΔQ in the excited state with the quantum-thermal variance of a harmonic oscillator:

   ```
   ⟨δQ²⟩ = (ħ / 2Ω_e) coth(ħΩ_e / 2kT),       δQ = Q − ΔQ
   ```

2. **Transition energy** at Q = ΔQ + δQ (vertical, Franck–Condon):

   ```
   ΔE(Q) = E_e(Q) − E_g(Q) = E_em − Ω_g² ΔQ · δQ + ½ (Ω_e² − Ω_g²) δQ²
   ```

3. **Variance** from the linear term, using Ω_g²ΔQ² = 2λ_g = 2S_em ħΩ_g:

   ```
   σ²(T) = Ω_g⁴ ΔQ² ⟨δQ²⟩ = S_em (ħΩ_g)² (Ω_g/Ω_e) coth(ħΩ_e / 2kT)
   ```

4. **Centre** from the mean of the quadratic term:

   ```
   E_peak(T) = E_em + ¼ (ħΩ_e − (ħΩ_g)²/ħΩ_e) coth(ħΩ_e / 2kT)
   ```

5. **Width**, with inhomogeneous broadening added in quadrature:

   ```
   FWHM(T) = 2√(2 ln 2) · √(σ²(T) + σ_inh²) = 2.355 · √(σ² + σ_inh²)
   ```

For Ω_e = Ω_g = Ω this is the classic **coth law** used to fit experimental PL widths:

```
FWHM(T) = 2.355 √S ħΩ √coth(ħΩ / 2kT)
```

Its limits:

- **T → 0:** FWHM₀ = 2.355 √S ħΩ, a zero-point width, already a few hundred meV for STEs.
- **kT ≫ ħΩ:** coth(x) ≈ 1/x, so σ² ≈ 2SħΩ·kT = 2λkT and FWHM ≈ 2.355 √(2λkT) ∝ √T.

This is the **"semiclassical (Gaussian, coth law)"** model. Its numbers are the ones quoted in `summary.txt`. The two models agree when Ω_e ≈ Ω_g; their difference indicates the sensitivity to the curvature mismatch.

### 9.4 From the spectral function to what is measured

- **Photon energy versus wavelength.** I(λ) dλ = I(E) dE gives I(E) = I(λ) · λ² / (hc). The scripts apply this Jacobian when an experimental spectrum is given in nm (`--exp-units nm`). Converting the abscissa without the Jacobian distorts band shapes and shifts peaks for broad bands.
- **Normalisation.** Computed spectra are normalised to the maximum; only the shape and position are predicted, not absolute intensities.

### 9.5 Beyond one mode

The 1D model puts all coupling into one mode. A full treatment uses the phonons of the supercell (Alkauskas et al.): the partial Huang–Rhys factors S_k = ω_k ΔQ_k²/(2ħ) and the spectral density S(ħω) = Σ_k S_k δ(ħω − ħω_k). This yields the fine structure of the phonon sideband. For broad STE bands with S ≫ 1, the band shape is dominated by its first two moments, which the 1D model captures well. Multi-mode treatments matter when ZPL or sidebands are resolved (S ≲ 5).

---

## 10. Temperature dependence: width, peak shift, quenching

**Width.** Section 9.3 gives FWHM(T). Fitting measured FWHM(T) with the coth law gives an **experimental** S and ħΩ; comparing them with the computed values is one of the strongest tests of the STE assignment.

**Peak position.** In the 1D model the peak shifts with T only through the curvature mismatch: ¼(ħΩ_e − ħΩ_g²/ħΩ_e)·coth(…). Real materials also have:

- lattice thermal expansion, which changes the gap;
- band-gap renormalisation by electron–phonon coupling.

Measured peak shifts are therefore usually larger than this term. Use the computed shift only as a trend.

**Thermal quenching (estimate).** With equal curvatures, the two parabolas cross at an energy above the STE minimum of

```
E_cross = (E_ZPL − λ)² / (4λ),          λ = λ_g (= λ_e for equal curvature)
```

This is the same form as the Marcus barrier. It is the classical activation energy for non-radiative return to the ground state by thermal activation to the crossing point, and the classic **Mott–Seitz** quenching behaviour:

```
I(T) = I₀ / (1 + C · exp(−E_a / kT))
```

For STEs with E_ZPL of a few eV and λ ≈ 0.3–0.6 eV, E_cross is several eV, so this channel is negligible. Observed quenching then comes from other paths: thermally activated detrapping to free excitons (barrier ~λ_e), migration to defects, or crossings with other excited states. The 1D model does not capture these. Compare the computed λ_e with fitted E_a.

**Radiative lifetime (not computed).** For an allowed transition with dipole μ, 1/τ_rad = n_r E³ |μ|² / (3π ε₀ ħ⁴ c³). Triplet STEs are spin-forbidden and become weakly allowed only via SOC, which gives the long (µs) lifetimes typical of STE emission. Lifetimes are outside the four-point scheme.

---

## 11. Spin–orbit coupling

Heavy elements (Bi, Pb, Sb, I, Hf, …) split and shift bands through SOC. For Bi³⁺- and Pb²⁺-based compounds, the conduction band is lowered by up to ~1 eV. SOC enters the calculation at three levels:

1. **Band gap** (and therefore E_abs, E_em, E_ZPL). The rigid correction `soc: "correction"` adds

   ```
   Δ_SOC = E_gap(SOC) − E_gap(scalar-relativistic)        (primitive cell)
   ```

   to all three transition energies, which assumes that SOC shifts both surfaces rigidly. λ_e, λ_g, ΔQ, ħΩ and S come from the scalar-relativistic surfaces.

2. **Shape of the surfaces.** If SOC changes the orbital character of the band edges (e.g. Bi-6p₁/₂ versus 6p₃/₂), the STE geometry can change. Only `soc: "full"` (noncollinear ΔSCF, QE and VASP) captures this, at roughly 4–8× the cost.

3. **Spin selection rules.** SOC mixes triplet and singlet character, making triplet emission partially allowed. ΔSCF energies are almost unaffected; lifetimes are strongly affected (not computed here).

The recommended practice:

1. Use `correction` for production.
2. Check one geometry (or the whole cycle, if affordable) with `full` when heavy atoms sit on the STE site.

CP2K offers no self-consistent SOC in ground-state DFT, so the CP2K project only supports a rigid `shift`, e.g. one obtained from QE.

---

## 12. Comparing with experiment

| computed | measured counterpart | remarks |
|---|---|---|
| E_em (+ T-dependent centre) | PL peak | The most direct comparison. Expect ±0.2–0.3 eV from functional and SOC uncertainty. |
| E_abs | PLE / absorption onset of the STE band | Only approximate (free-exciton confinement, Section 6.3); excitonic absorption may lie below. |
| Stokes shift λ_e + λ_g | PLE peak − PL peak | Large (≳ 0.5 eV) for STEs. A small Stokes shift points to free-exciton or band-edge emission. |
| FWHM(T), S, ħΩ | coth-law fit of measured FWHM(T) | Strong test of the STE assignment. ħΩ also comparable with Raman modes. |
| E_S − E_T (from `mixed` and `triplet`) | fast/slow PL components, magnetic-field / T-dependent lifetimes | Sign and size of the exchange splitting. |
| λ_e | activation energy of quenching or of FE ↔ STE conversion | Order-of-magnitude comparison only. |
| localisation (cube / PARCHG files, distorted shells) | EPR of trapped holes, defect-free vs doped samples | Identifies the STE type (Section 2.3). |

**Ruling out alternatives.** A broad, Stokes-shifted band can also come from defects or dopants. ΔSCF of the intrinsic STE predicts whether an intrinsic STE emits where the band is observed. If E_em or S is far off, a defect or impurity origin becomes more likely.

---

## 13. Accuracy and limitations

| source of error | effect | what to do |
|---|---|---|
| exchange fraction α | shifts E_em/E_abs; changes λ, ΔQ, S; can switch localisation on or off | tune to the gap; report the trend for α ± 0.05 |
| SOC treatment | rigid shift error when edge character changes | `soc: "full"` check |
| supercell size | E_abs and λ_e (free exciton confined); weak effect on E_em | one larger cell |
| local minima | wrong STE type | several seeds; keep the lowest E_e(R_e) |
| ΔSCF collapse or wrong state | λ ≈ 0, wrong magnetisation | check occupations, magnetisation, hole/electron densities |
| 1D harmonic model | line shape for ħΩ_e ≠ ħΩ_g, anharmonic surfaces | compare both line-shape models; map E(Q) if needed |
| lattice constant | strain shifts all energies | relaxed (same functional) or experimental lattice |
| plane-wave / basis cutoff | absolute energies | converge energy *differences* |

**Not included:**

- full absorption spectra and higher excitons (use GW-BSE or TDDFT);
- dynamics of trapping (barrier between free and self-trapped excitons);
- radiative and non-radiative rates;
- dopant or defect emission, unless the supercell contains the dopant;
- the zero-point and thermal renormalisation of the gap itself.

---

## 14. Symbols and units

| symbol | meaning | unit used |
|---|---|---|
| R_g, R_e | relaxed ground-state / exciton geometries | Å |
| E_g(R), E_e(R) | total energies of ground state / ΔSCF exciton | eV |
| E_abs, E_em, E_ZPL | vertical absorption, vertical emission, zero-phonon line | eV |
| λ_e, λ_g | excited-state (self-trapping) and ground-state relaxation energies | eV |
| ΔQ | mass-weighted displacement | amu^½ Å |
| ΔR | plain displacement | Å |
| ħΩ_g, ħΩ_e | effective phonon energies | meV |
| S_em, S_abs | Huang–Rhys factors | – |
| n̄ | Bose–Einstein occupation | – |
| σ_inh | extra Gaussian broadening (`--sigma`) | eV |
| N | index of the highest occupied band (HOMO) | – |

**Useful constants:**

- ħ·√(eV/(amu·Å²)) = 64.654 meV
- hc = 1239.84 eV·nm
- k_B = 0.08617 meV/K
- 1 Ry = 13.6057 eV; 1 Ha = 27.2114 eV
- FWHM = 2√(2 ln 2) σ = 2.3548 σ

---

## 15. References

**Excitons and self-trapping**

- Y. Toyozawa, *Optical Processes in Solids* (Cambridge University Press, 2003).
- K. S. Song, R. T. Williams, *Self-Trapped Excitons* (Springer, 2nd ed. 1996).
- R. T. Williams, K. S. Song, J. Phys. Chem. Solids **51**, 679 (1990). *Self-trapped exciton in the alkali halides and related materials.*
- E. I. Rashba, in *Excitons*, eds. E. I. Rashba, M. D. Sturge (North-Holland, 1982). *Self-trapping of excitons.*
- J. Luo *et al.*, Nature **563**, 541 (2018). *Efficient and stable emission of warm-white light from lead-free halide double perovskites (STEs in Cs₂AgInCl₆).*

**ΔSCF and excited-state DFT**

- O. Gunnarsson, B. I. Lundqvist, Phys. Rev. B **13**, 4274 (1976). *DFT for the lowest state of each symmetry.*
- T. Ziegler, A. Rauk, E. J. Baerends, Theor. Chim. Acta **43**, 261 (1977). *Multiplet sum rule.*
- A. T. B. Gilbert, N. A. Besley, P. M. W. Gill, J. Phys. Chem. A **112**, 13164 (2008). *Maximum overlap method.*
- G. M. J. Barca, A. T. B. Gilbert, P. M. W. Gill, J. Chem. Theory Comput. **14**, 1501 (2018). *Initial maximum overlap method.*

**Functionals and localisation**

- J. P. Perdew, M. Ernzerhof, K. Burke, J. Chem. Phys. **105**, 9982 (1996); C. Adamo, V. Barone, J. Chem. Phys. **110**, 6158 (1999). *PBE0.*
- J. Heyd, G. E. Scuseria, M. Ernzerhof, J. Chem. Phys. **118**, 8207 (2003); A. V. Krukau *et al.*, J. Chem. Phys. **125**, 224106 (2006). *HSE06.*
- S. Lany, A. Zunger, Phys. Rev. B **80**, 085202 (2009). *Polaronic hole localisation and Koopmans' condition.*
- G. Miceli, W. Chen, I. Reshetnyak, A. Pasquarello, Phys. Rev. B **97**, 121112(R) (2018). *Nonempirical hybrid functionals for band gaps and polaronic distortions.*

**Line shapes**

- K. Huang, A. Rhys, Proc. R. Soc. A **204**, 406 (1950).
- M. Lax, J. Chem. Phys. **20**, 1752 (1952). *The Franck–Condon principle and its application to crystals.*
- R. Kubo, Y. Toyozawa, Prog. Theor. Phys. **13**, 160 (1955). *Generating-function theory of optical line shapes.*
- A. M. Stoneham, *Theory of Defects in Solids* (Oxford, 1975).
- A. Alkauskas, J. L. Lyons, D. Steiauf, C. G. Van de Walle, Phys. Rev. Lett. **109**, 267401 (2012). *First-principles luminescence line shapes of defects.*
- A. Alkauskas, B. B. Buckley, D. D. Awschalom, C. G. Van de Walle, New J. Phys. **16**, 073026 (2014). *ΔSCF + multi-mode line shape (NV centre).*

Material-specific references are in each project's README.
