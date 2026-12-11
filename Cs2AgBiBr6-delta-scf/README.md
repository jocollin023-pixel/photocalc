# Self-trapped exciton and photoluminescence of Cs₂AgBiBr₆ with ΔSCF in Quantum ESPRESSO

> **New here?** [GUIDE.md, Section 4.1](../GUIDE.md#41-cs2agbibr6-delta-scf--quantum-espresso-cs₂agbibr₆-only) gives the short version of how to run this project. The full theory of STEs and PL line shapes, with derivations, is in [THEORY.md](../THEORY.md).

This folder contains a complete workflow for computing the self-trapped exciton (STE) of the double perovskite Cs₂AgBiBr₆ and its photoluminescence (PL) spectrum. It uses the ΔSCF (constrained-occupation) method in Quantum ESPRESSO (`pw.x`, `pp.x`), plus a one-dimensional configuration-coordinate (1D-CC) model for the line shape.

The workflow produces:

| quantity | symbol |
|---|---|
| vertical absorption energy | E_abs |
| vertical emission (PL peak) energy | E_em |
| zero-phonon line | E_ZPL |
| Stokes shift | E_abs − E_em |
| excited-state relaxation (self-trapping) energy | λ_e |
| ground-state (Franck–Condon) relaxation energy | λ_g |
| mass-weighted distortion | ΔQ |
| effective phonon energies | ħΩ_g, ħΩ_e |
| Huang–Rhys factor | S |
| PL spectrum and FWHM vs temperature | L(E, T), FWHM(T) |
| real-space hole, electron and spin densities of the STE | cube files |

---

## Contents

1. [Files](#1-files)
2. [Physical background](#2-physical-background)
3. [Computational model and why each choice was made](#3-computational-model-and-why-each-choice-was-made)
4. [How the ΔSCF constraint is written in pw.x](#4-how-the-δscf-constraint-is-written-in-pwx)
5. [Step-by-step instructions](#5-step-by-step-instructions)
6. [Post-processing: what `analyze_ste.py` does](#6-post-processing-what-analyze_stepy-does)
7. [Checking that the exciton really self-trapped](#7-checking-that-the-exciton-really-self-trapped)
8. [Convergence tests and a validation checklist](#8-convergence-tests-and-a-validation-checklist)
9. [Troubleshooting](#9-troubleshooting)
10. [Limitations of the model](#10-limitations-of-the-model)
11. [References](#11-references)

---

## 1. Files

| file | purpose |
|---|---|
| `make_inputs.py` | Generates every `pw.x` / `pp.x` input. Default settings are in the `CONFIG` block at the top; override them with `--config FILE`. Standard library only, so it runs on any login node. |
| `config_example.cfg` | Example settings file listing every key, with comments, set to the defaults. Copy it, edit it, and pass it with `--config` (or `CONFIG_FILE=` for `run_workflow.sh`). |
| `qeio.py` | Shared helpers: structure builder, supercells, `pw.x` input writer, `pw.x` output parser, UPF valence reader. |
| `analyze_ste.py` | Post-processing: four-point energies, ΔQ, phonon energies, Huang–Rhys factors, PL spectra, FWHM(T), localisation analysis and figures. Needs `numpy` and `matplotlib`; `scipy` is optional and only used for the finite-temperature quantum line shape. |
| `run_workflow.sh` | Driver (SLURM header included) that runs steps 00 → 06 in order and regenerates each input from the previous output. |
| `00_prim_vcrelax.in` | (optional) lattice-constant check, 10-atom primitive cell |
| `00_prim_scf_sr.in`, `00_prim_scf_soc.in` | scalar-relativistic and spin–orbit gaps of the primitive cell, used for a rigid SOC correction |
| `01_gs_relax.in` | ground-state relaxation in the 80-atom supercell → E_g(R_g), R_g |
| `02_es_relax.in` | ΔSCF excited-state relaxation → E_e(R_e), R_e (the STE) |
| `03_es_scf_at_gs.in` | ΔSCF single point at R_g → E_e(R_g) |
| `04_gs_scf_at_es.in` | ground-state single point at R_e → E_g(R_e). Created only after step 02. |
| `05_pp_hole.in`, `05_pp_electron.in`, `05_pp_spin.in` | `pp.x`: \|ψ\|² of the hole and electron, and the spin density of the STE (Gaussian cube files) |

**The `.in` files in this folder are templates built from the ideal structure.** `02`/`03` must be regenerated from the relaxed ground state after step 01 finishes, and `04` from the relaxed STE after step 02 finishes. `run_workflow.sh` does both automatically. To do it by hand:

```bash
python make_inputs.py es       --gs-out 01_gs_relax.out    # -> 02, 03, 05
python make_inputs.py gs-at-es --es-out 02_es_relax.out    # -> 04
```

---

## 2. Physical background

### 2.1 Cs₂AgBiBr₆ and its emission

Cs₂AgBiBr₆ is a lead-free halide double perovskite. It crystallises in the rock-salt-ordered *Fm*-3*m* structure: corner-sharing AgBr₆ and BiBr₆ octahedra alternate in three dimensions, and Cs sits in the cuboctahedral cavities. Its room-temperature cubic lattice constant is about 11.25–11.27 Å.

- The band gap is **indirect**, reported at roughly 1.9–2.2 eV depending on the measurement and its analysis (Slavney 2016; McClure 2016).
- In the primitive FCC Brillouin zone, the valence-band maximum (VBM) is at **X** and is built mainly from Ag-4d / Br-4p antibonding states.
- The conduction-band minimum (CBM) is at **L** and is built mainly from Bi-6p / Br-4p states. Spin–orbit coupling on Bi lowers it substantially.

The room-temperature PL is a **broad band** (FWHM of a few hundred meV) near 1.9–2.0 eV, with a long decay time. It is often assigned, at least in part, to strongly lattice-coupled (self-trapped or defect-bound) excitons. **Compare against your own data or the original papers**; this workflow is a tool to test that assignment quantitatively.

### 2.2 What a self-trapped exciton is

In a soft, ionic lattice, a photo-generated electron–hole pair can lower its energy by distorting the lattice around itself. If the elastic energy cost is smaller than the electronic energy gained by localising, the exciton becomes trapped in its own distortion field. That is a **self-trapped exciton** (STE): a small polaron-like object involving one or a few octahedra.

In Cs₂AgBiBr₆, the natural candidate is a hole localised on one [AgBr₆] unit (formally Ag⁺ → Ag²⁺, a d⁹ Jahn–Teller ion) bound to an electron on neighbouring Bi-6p states. That is why the default symmetry-breaking seed (Section 3.7) is a Jahn–Teller-like distortion of one AgBr₆ octahedron. A Bi-centred seed is also provided (`--seed-site Bi`). **Try both, and keep the lower-energy result.**

### 2.3 ΔSCF

ΔSCF computes an excited state as a self-consistent DFT calculation with **constrained occupations**: one electron is removed from the VBM and placed in the CBM. The orbitals then relax self-consistently in the presence of the hole and the electron, and Hellmann–Feynman forces are available, so the atoms can be relaxed **on the excited-state potential energy surface**. This is what makes ΔSCF practical for STEs: a self-consistent excited-state geometry optimisation in an 80-atom supercell is out of reach for many-body methods such as GW-BSE, but routine for ΔSCF.

ΔSCF gives the lowest excited state of a given occupation pattern, i.e. the lowest exciton. It includes electron–hole attraction at the level of the functional. It does **not** give the full absorption spectrum.

### 2.4 The four-point scheme and the configuration-coordinate diagram

Four total energies are needed (g = ground state, e = ΔSCF exciton; R_g, R_e = their relaxed geometries):

| energy | calculation | file |
|---|---|---|
| E_g(R_g) | ground state, relaxed | `01_gs_relax` |
| E_e(R_e) | exciton, relaxed on the excited surface | `02_es_relax` |
| E_e(R_g) | exciton at the ground-state geometry | `03_es_scf_at_gs` |
| E_g(R_e) | ground state at the STE geometry | `04_gs_scf_at_es` |

From these:

```
E_abs   = E_e(R_g) − E_g(R_g)          vertical absorption  (free-exciton energy in the supercell)
E_em    = E_e(R_e) − E_g(R_e)          vertical emission    (≈ PL peak)
E_ZPL   = E_e(R_e) − E_g(R_g)          zero-phonon line
Stokes  = E_abs − E_em = λ_e + λ_g
λ_e     = E_e(R_g) − E_e(R_e)          excited-state relaxation = self-trapping energy E_ST
λ_g     = E_g(R_e) − E_g(R_g)          ground-state relaxation (Franck–Condon shift of the emission)
```

`E_ST = λ_e` is measured from the unrelaxed (free) exciton at R_g. In a finite supercell, E_e(R_g) is a reasonable estimate of the free-exciton energy (see Section 10).

**1D configuration coordinate.** All atomic displacements are projected onto a single mass-weighted coordinate:

```
ΔQ² = Σ_i  m_i |R_e,i − R_g,i|²        (amu Å²)
```

Both potential energy surfaces are approximated as parabolas along Q:

```
E_g(Q) = ½ Ω_g² Q²
E_e(Q) = E_ZPL + ½ Ω_e² (Q − ΔQ)²
```

Inserting λ_g = ½Ω_g²ΔQ² and λ_e = ½Ω_e²ΔQ² gives the effective phonon energies and the Huang–Rhys factors:

```
ħΩ_g = ħ √(2 λ_g) / ΔQ          S_em  = λ_g / ħΩ_g
ħΩ_e = ħ √(2 λ_e) / ΔQ          S_abs = λ_e / ħΩ_e
```

With Q in amu^½ Å and λ in eV, the conversion constant is ħ·√(eV / (amu Å²)) = 64.654 meV.

S is the mean number of phonons emitted during the optical transition. For STEs in halide perovskites, S is typically large (≳10) and ħΩ is small (around 10–20 meV, i.e. soft Br-dominated modes). That combination is what produces the broad, strongly Stokes-shifted bands.

```
 E                     E_e(Q)
 │      ╲             ╱
 │       ╲    abs   ╱
 │        ╲   ↑   ╱
 │         ╲  │ ╱ ‾‾‾╲___╱‾‾  ← E_e(R_e)
 │          ╲ │╱      │
 │           ╲│       │ em
 │            │╲      ↓
 │            │ ╲___  •     E_g(Q)
 │            │      ‾‾╲___
 └────────────┴────────┴───── Q
              0        ΔQ
```

`analyze_ste.py` draws this diagram to scale from your numbers (`results/fig_cc_diagram.png`).

### 2.5 PL line shape

The emission rate at photon energy E is

```
L(E, T) ∝ E³ · A(E, T)
```

The E³ factor comes from the photon density of states in spontaneous emission. Use `--no-cubic` to switch it off. `A(E, T)` is computed with two models; both are written out.

**(a) Quantum 1D Huang–Rhys progression.** One effective mode with the same frequency in both states, ħΩ = ħΩ_g. The thermal phonon occupation is n̄ = 1/(e^{ħΩ/kT} − 1). The weight of the line with p net emitted phonons, at energy E_ZPL − pħΩ, is

```
W_p(T) = exp[−S(2n̄+1)] · ((n̄+1)/n̄)^{p/2} · I_p( 2S√(n̄(n̄+1)) )
```

where I_p is a modified Bessel function. At T = 0 this reduces to the Poisson distribution e^{−S} S^p / p!. The script evaluates it in log space with exponentially scaled Bessel functions (`scipy.special.ive`), so it is stable even for S ~ 50. Each line is broadened by a Gaussian of width `--sigma` (default 20 meV), which represents inhomogeneous broadening and all the modes not captured by the single effective mode.

**(b) Semiclassical (Gaussian, "coth law").** The thermal distribution of the excited-state mode is projected onto the ground-state parabola. This keeps Ω_e ≠ Ω_g:

```
σ²(T)     = S_em (ħΩ_g)² (Ω_g/Ω_e) coth(ħΩ_e / 2kT)
centre(T) = E_ZPL − S_em ħΩ_g + ¼ (ħΩ_e − (ħΩ_g)²/ħΩ_e) coth(ħΩ_e / 2kT)
FWHM(T)   = 2√(2 ln2) · √(σ²(T) + σ_inh²)
```

When Ω_e = Ω_g this is the familiar FWHM(T) = 2.355 √S ħΩ √coth(ħΩ/2kT) used to fit experimental PL widths.

Model (b) is the one quoted in `summary.txt`. The two models agree closely when Ω_e ≈ Ω_g. The difference between them shows how sensitive the result is to the different curvatures of the two surfaces.

**Fitting experiment.** Fitting measured FWHM(T) data with the coth law gives an experimental S and ħΩ. Comparing those with the computed values is a strong test of the STE assignment.

---

## 3. Computational model and why each choice was made

### 3.1 Structure

The 10-atom FCC primitive cell is built from the *Fm*-3*m* Wyckoff positions:

| atom | site | position |
|---|---|---|
| Bi | 4a | (0, 0, 0) |
| Ag | 4b | (½, ½, ½) ≡ (½, 0, 0) |
| Cs | 8c | (¼, ¼, ¼) |
| Br | 24e | (x, 0, 0), x ≈ 0.251 |

This gives d(Bi–Br) = x·a and d(Ag–Br) = (½ − x)·a. Br *x* is the only free internal parameter, and step 01 optimises it.

**Lattice constant.** Production runs keep the **experimental a = 11.25 Å** fixed (`CONFIG['a_ang']`). Semilocal functionals overestimate *a*, which would bias the soft-mode energetics, and hybrid `vc-relax` in an 80-atom cell is very expensive. `00_prim_vcrelax.in` is provided only as a sanity check.

### 3.2 Supercell and why Γ-only works: band folding

`occupations = 'from_input'` (the ΔSCF constraint) is **restricted to a single k-point** in `pw.x`. The exciton must therefore be described at Γ of a supercell. The supercell must be chosen so that **both the VBM (X) and the CBM (L) of the primitive cell fold onto Γ**:

- **2×2×2 primitive supercell (`p222`, 80 atoms, default).** Its reciprocal lattice vectors are b_i/2. Every k-point of the form ½(n₁b₁ + n₂b₂ + n₃b₃) folds to Γ. X and L are both of this form, so the supercell Γ-point gap is the true **indirect X→L gap**. ✔
- **Conventional cubic cell (`c111`, 40 atoms).** X folds to Γ, but L = (π/a)(1,1,1) folds to the R point of the cubic zone. At Γ the CBM is therefore missing, and the exciton would be built from the wrong conduction states. ✘ Not recommended.
- **`c222` (320 atoms) and `p333` (270 atoms)** are available for supercell-size convergence. `c222` keeps both X and L at Γ. **`p333` does not**: L = ½b folds only for supercell sizes divisible by 2. Use it only to check the size of the distortion, not the band edges.

`01_gs_relax.in` uses `nbnd = N_occ + 8`, so `pw.x` prints `highest occupied, lowest unoccupied level`. That is the folded indirect gap. Check it against the primitive-cell gap from `00_prim_scf_sr`.

### 3.3 Pseudopotentials and cut-off

Use **norm-conserving** pseudopotentials (e.g. PseudoDojo ONCVPSP, "standard" accuracy, PBE). Exact exchange in `pw.x` is fastest and best tested with NC potentials, and it is fully supported for relaxations with them.

Put the files in `./pseudo` and set the names in `CONFIG['pseudos']`. The number of valence electrons is read **automatically from the UPF files** (`z_valence`). The fallback values used when no UPF is present are Cs 9, Ag 19, Bi 15, Br 7. With those values:

- the primitive cell has 94 electrons;
- the 80-atom cell has **752 electrons**, so N_occ = 376 and nbnd = 384.

If your Br pseudopotential includes 3d semicore states (17 e), all band indices change automatically.

`ecutwfc = 70 Ry` is a placeholder. **Converge it** (Section 8) against the hints of your pseudopotential table. `ecutrho = 4 × ecutwfc` (NC).

For the SOC correction, `CONFIG['pseudos_fr']` must point to **fully relativistic** versions of the same family.

### 3.4 Exchange–correlation functional (the most important choice)

**Semilocal PBE tends to delocalise the hole.** Its self-interaction error spuriously favours spreading the hole over many sites, which suppresses self-trapping. With PBE you often find λ_e ≈ 0, i.e. no STE, or a much too shallow one. A hybrid functional is therefore the default:

| `--functional` | what it is | use |
|---|---|---|
| `pbe` | PBE | cheap pre-relaxation, workflow test |
| `pbe0` (default) | PBE0, α = `exx_fraction` | production |
| `hse` | HSE06, ω = 0.106 bohr⁻¹ | production; similar in a large Γ-only cell |

**Tuning α.** The fraction of exact exchange controls both the gap and the localisation. A standard procedure:

1. Compute the SR hybrid gap from `01_gs_relax.out` (`highest occupied, lowest unoccupied level`).
2. Add Δ_SOC from step 00.
3. Adjust `exx_fraction` until gap + Δ_SOC matches the experimental gap. Then keep α fixed for all four energies.

The settings `nqx1 = nqx2 = nqx3 = 1` are appropriate for a Γ-only supercell. The Gygi–Baldereschi treatment of the Coulomb singularity is the `pw.x` default. Setting `ecutfock = 2 × ecutwfc` (`CONFIG['ecutfock']`) is a common speed-up, but check it against the default.

**Recommended route to save time:**

1. Run the whole workflow with `FUNC=pbe` in a separate directory.
2. Run the hybrid workflow, starting the 02 relaxation from the PBE STE geometry (if PBE localised at all):

   ```bash
   python make_inputs.py es --gs-out 01_gs_relax.out --start-from ../pbe/02_es_relax.out
   ```

### 3.5 Spin–orbit coupling

SOC on Bi lowers the CBM substantially. The fully consistent approach is non-collinear ΔSCF with SOC and a hybrid functional, but that is very expensive at 80 atoms. This workflow treats SOC as a **rigid correction**:

```
Δ_SOC = E_g(SOC) − E_g(SR)        (primitive cell, PBE, 6×6×6 Γ-centred mesh containing X and L)
```

`analyze_ste.py --soc-sr 00_prim_scf_sr.out --soc-fr 00_prim_scf_soc.out` adds Δ_SOC (a negative number) to E_abs, E_em and E_ZPL. Relaxation energies, ΔQ, S and ħΩ are unchanged.

This assumes SOC mainly shifts the Bi-6p conduction band and changes the STE geometry little. That is reasonable for a hole-dominated (Ag/Br) distortion, but it is an approximation. You can add any other rigid correction with `--shift`.

### 3.6 Spin state of the exciton: triplet vs. "mixed"

Two occupation patterns are available (`--spin`):

| scheme | spin-up | spin-down | S_z | meaning |
|---|---|---|---|---|
| `triplet` (default) | bands 1…N+1 | bands 1…N−1 | 1 | pure triplet; aufbau within each spin channel, so SCF is robust |
| `mixed` | bands 1…N−1, N+1 | bands 1…N | 0 | open-shell determinant = 50 % singlet + 50 % triplet |

The singlet energy can be estimated with the Ziegler–Rauk–Baerends sum rule, at the same geometry:

```
E_singlet ≈ 2 E_mixed − E_triplet
```

In extended systems the singlet–triplet splitting of an STE is usually small compared with the Stokes shift, so the triplet surface is a good proxy for the STE geometry. To quantify the splitting, rerun 03/02 with `--spin mixed`, or as single points at the triplet geometries.

### 3.7 Breaking the symmetry: the seed

In a perfect crystal, the ΔSCF hole and electron in a periodic supercell start out **delocalised**, and every atom sits on a symmetric site where all forces vanish. A relaxation started there can never self-trap. Two measures break the symmetry:

1. **`nosym = .true.`** in steps 02 and 03.
2. **An initial distortion** of one octahedron, applied by `make_inputs.py es`:
   - the Ag (or Bi) atom closest to the cell centre is chosen;
   - its two axial (z) Br atoms move **+0.15 Å** along the bond (elongation);
   - its four equatorial Br atoms move **−0.05 Å** (contraction);
   - every atom gets a ±0.01 Å random rattle (fixed RNG seed, so the result is reproducible).

The parameters are config keys (`seed_site`, `seed_axial`, `seed_equatorial`, `noise`, `rng_seed`; see `config_example.cfg`).

**Explore several seeds**: Ag- vs. Bi-centred, elongation vs. contraction, larger amplitudes. Different seeds can lead to different local minima. The **lowest E_e(R_e)** is the STE; others are metastable states. If all seeds relax back to the undistorted structure (λ_e ≈ 0), there is no STE at that level of theory.

### 3.8 Numerical settings

| setting | value | comment |
|---|---|---|
| `conv_thr` | 1e-9 Ry | total for the whole cell; tight because energy *differences* of ~0.1 eV matter |
| `mixing_beta` | 0.4 (GS) / 0.2 (ΔSCF) | ΔSCF needs gentler mixing |
| `forc_conv_thr` | 1e-3 Ry/bohr (≈ 0.026 eV/Å) | |
| `etot_conv_thr` | 1e-5 Ry | |
| `nbnd` | N_occ + 8 | `from_input` requires `nbnd` to be set explicitly |
| `starting_magnetization(Ag)` | 0.1 | harmless with `from_input`; avoids spin-symmetric starting guesses |
| `verbosity` | `'high'` | prints eigenvalues *and occupations*, so you can verify the constraint |

---

## 4. How the ΔSCF constraint is written in pw.x

```fortran
&SYSTEM
  occupations = 'from_input'
  nspin       = 2
  nbnd        = 384
  nosym       = .true.
/
...
OCCUPATIONS
  1.0 1.0 1.0 ...   ! spin-up:   384 numbers
  1.0 1.0 1.0 ...   ! spin-down: 384 numbers
```

With N_occ = 376 and nbnd = 384:

| channel | `triplet` | `mixed` |
|---|---|---|
| spin-up | bands 1–377 = 1.0, bands 378–384 = 0.0 | bands 1–375 = 1, band 376 = 0, band 377 = 1 |
| spin-down | bands 1–375 = 1.0, bands 376–384 = 0.0 | bands 1–376 = 1 |

Two rules apply:

- `pw.x` counts **whitespace-separated fields per line** when it reads this card. The Fortran repeat form `375*1.0` is therefore **not** safe, and the generator writes every value explicitly (10 per line).
- The spin-down block must start on a new line.

The total must equal the number of electrons: (N+1) + (N−1) = 2N.

**Occupations follow the band index** (eigenvalue ordering), not the character of a state. If the "hole" orbital crosses another level during the SCF or the relaxation, the constraint follows the index, not the state. See Section 9.

---

## 5. Step-by-step instructions

### 5.0 Prerequisites

- Quantum ESPRESSO **7.x** (`pw.x`, `pp.x`) compiled with MPI. ScaLAPACK/ELPA is strongly recommended for ~400 bands.
- Python ≥ 3.8. `numpy` and `matplotlib` are needed for the analysis; `scipy` is recommended.
- NC pseudopotentials in `./pseudo` (and FR ones for step 00 SOC).

Set your pseudopotential file names, `ecutwfc`, `functional`, `exx_fraction` and `outdir` in a config file:

```bash
cp config_example.cfg my.cfg          # edit my.cfg
python make_inputs.py all --config my.cfg
```

Settings are applied in this order, each overriding the previous one:

1. the `CONFIG` block in `make_inputs.py` (defaults);
2. the `--config` file;
3. command-line options such as `--functional` or `--spin`.

Keys missing from the file keep their defaults. For `pseudos` and `pseudos_fr` you may list only the elements you change. An unknown key (for example a typo) stops the script with the list of valid keys. The file is a Python dict literal read with `ast.literal_eval`, so comments are allowed and nothing in it is executed.

Keep one config file per calculation series (e.g. `pbe.cfg`, `pbe0_a025.cfg`, `pbe0_a030.cfg`) so that every run can be reproduced.

### 5.1 Automated

```bash
chmod +x run_workflow.sh
export CONFIG_FILE=my.cfg              # settings (empty = built-in CONFIG)
export PW="mpirun -np 64 pw.x -nk 1"   # with nspin=2, -nk 2 puts the two spins in separate pools
export PP="mpirun -np 16 pp.x"
export DO_SOC=1                        # run the 00 SOC correction
# optional one-off overrides of the config file: FUNC=pbe|pbe0|hse  EXX=0.25  SPIN=triplet|mixed
sbatch run_workflow.sh                 # or ./run_workflow.sh
```

### 5.2 Manual, step by step

```bash
# 00  SOC correction of the gap (primitive cell)
python make_inputs.py prim
mpirun pw.x -in 00_prim_scf_sr.in  > 00_prim_scf_sr.out
mpirun pw.x -in 00_prim_scf_soc.in > 00_prim_scf_soc.out

# 01  ground state: E_g(R_g), R_g
python make_inputs.py gs
mpirun pw.x -in 01_gs_relax.in > 01_gs_relax.out
grep "highest occupied" 01_gs_relax.out        # supercell (indirect) gap -> tune exx_fraction

# 02, 03  excited state built on the relaxed ground state
python make_inputs.py es --gs-out 01_gs_relax.out
mpirun pw.x -in 03_es_scf_at_gs.in > 03_es_scf_at_gs.out   # E_e(R_g)
mpirun pw.x -in 02_es_relax.in     > 02_es_relax.out       # E_e(R_e)  (the expensive step)

# 04  ground state at the STE geometry
python make_inputs.py gs-at-es --es-out 02_es_relax.out
mpirun pw.x -in 04_gs_scf_at_es.in > 04_gs_scf_at_es.out   # E_g(R_e)

# 05  real-space hole / electron / spin densities (VESTA, XCrySDen, ...)
mpirun pp.x -in 05_pp_hole.in     > 05_pp_hole.out       # -> hole.cube
mpirun pp.x -in 05_pp_electron.in > 05_pp_electron.out   # -> electron.cube
mpirun pp.x -in 05_pp_spin.in     > 05_pp_spin.out       # -> spin.cube

# 06  analysis
python analyze_ste.py --soc-sr 00_prim_scf_sr.out --soc-fr 00_prim_scf_soc.out \
                      --temps 10 80 150 220 300 --exp my_pl.dat --exp-units nm
```

Steps 03 and 02 are independent and can run at the same time.

### 5.3 Cost

The 80-atom cell has a volume of about 2850 Å³ and 384 bands per spin. PBE relaxations take node-hours. Hybrid ΔSCF relaxations are one to two orders of magnitude more expensive. The PBE pre-relaxation route (Section 3.4) and `ecutfock` reduction help most.

---

## 6. Post-processing: what `analyze_ste.py` does

1. **Parses** the four outputs: final total energy (the `!!` line for hybrid runs, otherwise the last `!` line), final relaxed coordinates (`Begin/End final coordinates`), cell, total magnetization, and gaps. It warns about missing `JOB DONE`, unconverged SCF cycles and unconverged BFGS.
2. **Computes** E_abs, E_em, E_ZPL, the Stokes shift, λ_e and λ_g. It adds the rigid SOC or extra shift to the transition energies only.
3. **Analyses the geometry change** R_g → R_e:
   - minimum-image displacements, with the rigid translation removed;
   - ΔQ and ΔR;
   - the participation ratio PR = (Σ|ΔR_i|²)² / Σ|ΔR_i|⁴, an estimate of how many atoms carry the distortion;
   - for every Ag and Bi site, the six B–Br bond lengths before and after, ranked by distortion. This tells you **where** the exciton self-trapped and **what shape** the distortion has.
4. **Computes** ħΩ_g, ħΩ_e, S_em and S_abs.
5. **Computes** PL spectra at the requested temperatures (both models of Section 2.5), FWHM(T) from 0 to 400 K, and the PL peak position.
6. **Writes** to `results/`:

| file | contents |
|---|---|
| `summary.txt`, `summary.json` | all numbers above |
| `pl_spectra.csv` | E (eV), λ (nm), semiclassical and quantum spectra for each T |
| `fwhm_vs_T.csv` | FWHM(T) for both models |
| `displacements.csv` | per-atom ΔR |
| `cc_diagram.csv` | 1D-CC parabolas of the CC figure (Q in amu^½·Å, E_ground, E_excited, E_vertical in eV, relative to E_g(R_g)); not written if the exciton is not self-trapped |
| `cc_points.csv` | the four ΔSCF points (01–04) on the same axes |
| `fig_cc_diagram.png` | configuration-coordinate diagram |
| `fig_pl_spectra.png` | PL spectra vs T (eV bottom axis, nm top axis), optional experimental overlay |
| `fig_fwhm_vs_T.png` | line width vs temperature |

Useful options:

| option | effect |
|---|---|
| `--temps 10 80 300` | temperatures to plot |
| `--sigma 0.02` | extra Gaussian broadening, eV |
| `--shift 0.1` | additional rigid shift, eV |
| `--no-cubic` | drop the E³ factor |
| `--exp file --exp-units nm` | overlay experimental PL; the λ→E Jacobian is applied |
| `--emin/--emax` | energy window |
| `--outdir` | output folder |

### Reading the summary

```
vertical emission    E_em  = E_e(R_e)-E_g(R_e)     x.xxx  (nnn nm)
Stokes shift         E_abs - E_em                  x.xxx
excited state  lambda_e ...                         (self-trapping depth)
hbar*Omega_g = .. meV   hbar*Omega_e = .. meV
Huang-Rhys S_em = ..
Most distorted BBr6 octahedra
  Ag #18  sum|dd| = 0.7 A ...
      2.80->3.00  2.80->3.00  2.80->2.72 ...
```

The numbers to compare with experiment are:

- **E_em**, the PL peak. With the E³ factor, the computed maximum sits slightly above E_em.
- the **Stokes shift**, the absorption-edge-to-PL distance;
- **FWHM(300 K)** and the shape of FWHM(T);
- **S and ħΩ**, against a coth-law fit of measured widths.

---

## 7. Checking that the exciton really self-trapped

A ΔSCF calculation always converges to *something*. Before trusting the numbers, confirm that it is a localised STE:

1. **Energetics.** λ_e > 0 by a clear margin (tens to hundreds of meV), and E_e(R_e) < E_e(R_g).
2. **Geometry.** `summary.txt` should show one (or a few) strongly distorted octahedra with bond changes of ~0.1–0.3 Å, decaying away from the centre. PR should be small (a few to ~10 atoms), not ~N_atoms.
3. **Densities.** Open `hole.cube`, `electron.cube` and `spin.cube` in VESTA with the supercell outline. A self-trapped hole is concentrated on one [AgBr₆] (Ag-d / Br-p σ*) unit; the electron is more diffuse, on nearby Bi-p states. A uniform density over the whole cell means the state is delocalised (a free exciton).
4. **Occupations.** With `verbosity='high'` the eigenvalues are printed per spin. The emptied level (spin-down band N for the triplet) should lie **in the gap**, clearly separated from the valence band. If it is degenerate with or below other occupied levels, see Section 9.
5. **Magnetisation.** `total magnetization = 2.00` for the triplet, `0.00` for mixed.
6. **Supercell convergence.** Repeat with a larger cell (`--supercell c222`) at least at the PBE level. E_em and λ should change by only a few tens of meV.

---

## 8. Convergence tests and a validation checklist

- [ ] `ecutwfc`: total-energy *differences* (e.g. E_e(R_g) − E_g(R_g)) converged to < 10 meV; forces to ~1e-3 Ry/bohr.
- [ ] Ground-state Br *x* and Ag–Br / Bi–Br bond lengths are reasonable (≈ 2.8 Å each at a = 11.25 Å).
- [ ] The supercell Γ gap (01) equals the primitive X→L gap (00_sr) at the same functional. This confirms the folding argument.
- [ ] `exx_fraction` tuned to the experimental gap (with Δ_SOC), and kept fixed afterwards.
- [ ] Several seeds tried; the lowest E_e(R_e) kept.
- [ ] Localisation checks of Section 7 passed.
- [ ] Supercell size checked (80 vs 320 atoms) at least at a cheaper level.
- [ ] Optional: singlet–triplet estimate (`--spin mixed`).

---

## 9. Troubleshooting

**`from_input` error about k-points.**
`from_input` works only with a single k-point. Keep `K_POINTS gamma` for steps 02 and 03.

**ΔSCF SCF does not converge or oscillates.**
- Lower `mixing_beta` (0.1) and/or use `mixing_mode = 'local-TF'`. Increase `electron_maxstep`.
- At the *symmetric* geometry (step 03), the VBM and CBM are degenerate in the folded supercell: three X valleys and four L valleys fold to Γ, and the d/p orbitals add further degeneracy. Constraining one member of a degenerate set can oscillate. The energy is still well defined; tighter mixing usually helps. A tiny random rattle (e.g. 0.002 Å) also lifts the degeneracy, but it changes E_e(R_g) only negligibly.
- Restart from the converged ground-state charge density (`startingpot = 'file'` with the same `prefix` and `outdir`).

**"Variational collapse": the hole jumps to a different orbital, or the energy drops suddenly.**
Occupations are attached to eigenvalue order. If a localised state moves below a delocalised one, the hole can swap orbitals. Inspect the eigenvalues printed around the gap after each ionic step. Larger supercells, the triplet scheme (aufbau within each spin) and a clear localised seed make this rare.

**Relaxation returns to the symmetric structure (λ_e ≈ 0).**
- Typical for PBE. Use a hybrid functional or a larger α.
- Use a bigger seed (`seed_axial = 0.25`) or another seed type (`--seed-site Bi`, or contraction instead of elongation).
- Make sure 02 really started from the seeded geometry: the header comment states the seed.

**Relaxation timed out.** Restart from the last geometry without losing progress:

```bash
mv 02_es_relax.out 02_es_relax.part1.out
python make_inputs.py es --gs-out 01_gs_relax.out --start-from 02_es_relax.part1.out
mpirun pw.x -in 02_es_relax.in > 02_es_relax.out
```

`run_workflow.sh` will not overwrite an input made with `--start-from`.

**`Z_val` warnings from `make_inputs.py`.**
The UPF files were not found in `pseudo_dir`, so the default valences were assumed. Put the pseudopotentials in place and regenerate, otherwise `nbnd` and the occupations will be wrong.

**Different pseudopotential families for SR and FR.**
Use the same family and accuracy (e.g. PseudoDojo SR and FR "standard"). Otherwise Δ_SOC also contains pseudopotential differences.

---

## 10. Limitations of the model

- **ΔSCF** describes the lowest exciton at the level of the functional. Electron–hole binding and screening are only as good as the (hybrid) functional; there is no explicit BSE. The physical singlet is approximated (Section 3.6).
- **Finite supercell.** E_e(R_g) is a supercell-confined, delocalised exciton. It approximates the free exciton only when the cell is larger than the exciton radius. The weakly bound Wannier-type free exciton is under-bound or confined in 80 atoms. This affects λ_e (the self-trapping depth) more than E_em, which is dominated by the localised STE.
- **SOC as a rigid shift** (Section 3.5).
- **1D-CC model.** The many phonon modes are replaced by one effective mode, with harmonic surfaces. That is excellent for the overall band position and width when S ≫ 1, which is typical for STEs. It cannot describe fine vibronic structure or anharmonicity, nor multi-mode effects on the low-T line shape. A fully multi-mode treatment needs the phonon modes of the supercell (e.g. `ph.x` at Γ, or finite differences), projected onto ΔR (Alkauskas *et al.* 2014).
- **No temperature-dependent geometry or lattice constant.** Thermal expansion and anharmonic peak shifts are missing; only the coth broadening and the Ω_e ≠ Ω_g shift are included.
- **Intrinsic vs. extrinsic emission.** Defects such as Ag or Bi vacancies and antisites can also produce broad, Stokes-shifted emission in Cs₂AgBiBr₆. A good match with this intrinsic-STE model supports, but does not prove, the STE assignment.

---

## 11. References

- P. Giannozzi *et al.*, J. Phys.: Condens. Matter **21**, 395502 (2009); **29**, 465901 (2017). *Quantum ESPRESSO.*
- A. H. Slavney, T. Hu, A. M. Lindenberg, H. I. Karunadasa, J. Am. Chem. Soc. **138**, 2138 (2016). *Cs₂AgBiBr₆ synthesis, indirect gap, long-lived PL.*
- E. T. McClure, M. R. Ball, W. Windl, P. M. Woodward, Chem. Mater. **28**, 1348 (2016). *Cs₂AgBiX₆ structure and optical properties.*
- J. Luo *et al.*, Nature **563**, 541 (2018). *Self-trapped excitons in the double perovskite Cs₂(Ag,Na)InCl₆.*
- K. Huang, A. Rhys, Proc. R. Soc. A **204**, 406 (1950). *Huang–Rhys theory of optical line shapes.*
- A. Alkauskas, B. B. Buckley, D. D. Awschalom, C. G. Van de Walle, New J. Phys. **16**, 073026 (2014). *First-principles luminescence line shapes; 1D-CC and multi-mode models.*
- T. Ziegler, A. Rauk, E. J. Baerends, Theor. Chim. Acta **43**, 261 (1977). *Multiplet (sum-rule) energies from ΔSCF.*
- J. P. Perdew, M. Ernzerhof, K. Burke, J. Chem. Phys. **105**, 9982 (1996). *PBE0.*
- J. Heyd, G. E. Scuseria, M. Ernzerhof, J. Chem. Phys. **118**, 8207 (2003). *HSE.*
- F. Gygi, A. Baldereschi, Phys. Rev. B **34**, 4405 (1986). *Coulomb singularity in exact exchange.*
- D. R. Hamann, Phys. Rev. B **88**, 085117 (2013). *ONCV pseudopotentials.*
- M. J. van Setten *et al.*, Comput. Phys. Commun. **226**, 39 (2018). *PseudoDojo.*
