# Rb₂HfCl₆: self-trapped exciton and photoluminescence by ΔSCF (Quantum ESPRESSO)

> **New here?** [GUIDE.md, Section 4.5](../GUIDE.md#45-rb2hfcl6-delta-scf-qe--quantum-espresso-rb₂hfcl₆) gives the short version of how to run this project. The full theory of STEs and PL line shapes, with derivations, is in [THEORY.md](../THEORY.md).

This folder sets up the ΔSCF self-trapped-exciton (STE) and photoluminescence (PL) calculation for **Rb₂HfCl₆**. It uses the general QE workflow in `../delta-scf-qe`. Only the material-specific parts live here: the structure, the settings and the reasoning behind them. The theory (four-point ΔSCF scheme, 1D configuration coordinate, Huang–Rhys line shapes) is in `../Cs2AgBiBr6-delta-scf/README.md`, Section 2. All workflow options are in `../delta-scf-qe/README.md`.

---

## 1. Files

| file | purpose |
|---|---|
| `Rb2HfCl6_conventional.vasp` | Conventional cubic cell (36 atoms, Fm-3m). **The lattice constant is an estimate**; see Section 3. |
| `Rb2HfCl6.cfg` | Settings for this material, with comments. |
| `run.sh` | Runs the whole workflow in `./run/` (optionally after a lattice relaxation). |
| `00_*.in` … `05_*.in`, `structure_*.vasp`, `supercell.json` | Inputs generated from the config, for inspection. `02`/`03` are templates on the ideal lattice. `run.sh` regenerates everything in `./run/` from the real outputs. |
| `pseudo/` (you create it) | Pseudopotentials for Rb, Hf, Cl: scalar-relativistic, plus fully relativistic for the SOC correction. |

---

## 2. The material and what to expect

Rb₂HfCl₆ is a **vacancy-ordered double perovskite** of the K₂PtCl₆ type, space group Fm-3m:

- Hf⁴⁺ at 4a (0,0,0), Rb⁺ at 8c (¼,¼,¼), Cl⁻ at 24e (x,0,0).
- Isolated [HfCl₆]²⁻ octahedra, separated by Rb⁺: every second B site of the perovskite is empty.

What this means for the calculation:

- **The bands are flat, nearly molecular.** The valence-band top is Cl-3p (non-bonding ligand orbitals of the octahedra). The conduction-band bottom is Hf-5d (t₂g-like), and Hf⁴⁺ is d⁰. The exciton is essentially a ligand-to-metal charge-transfer excitation inside one [HfCl₆]²⁻ unit. It localises strongly, which is why this family shows broad, strongly Stokes-shifted STE emission.
- **Expected distortion.** The STE is expected on one octahedron, with a Jahn–Teller-like distortion: the electron in a degenerate Hf-5d t₂g level and the hole in Cl-3p. The default seed is therefore `jt` on Hf with the six Cl around it. A V_k-like Cl₂⁻ hole between two neighbouring octahedra is the alternative (Section 5).
- **Experiment.** Undoped and alloyed Rb₂HfCl₆ show blue, broad STE emission. One study reports near-unity PL quantum yield for Rb₂HfCl₆ microparticles [1]. Another describes the pure compound as weakly emissive, with strong deep-blue emission (~466 nm) after Cs alloying or Bi doping [2]. **Take the emission peak, Stokes shift and FWHM(T) you compare against from the paper that matches your samples.**
- **Spin–orbit coupling.** The band edges are Cl-3p and Hf-5d, so SOC acts mainly as a modest shift of the Hf-5d conduction band. The config uses `soc: "correction"`: a rigid gap(SOC) − gap(SR) from the primitive cell is added to the transition energies. Use `SOC=full` only to check this assumption.

---

## 3. Before you run

### 3.1 Lattice constant: an estimate only

I could not find a reliable published lattice constant for Rb₂HfCl₆. The structure file therefore uses **a = 10.20 Å and x(Cl) = 0.240**:

- a is scaled down from Cs₂HfCl₆ (a ≈ 10.42 Å) for the smaller Rb⁺;
- x(Cl) corresponds to d(Hf–Cl) ≈ 2.45 Å.

The production runs keep the cell fixed, so a wrong lattice constant biases everything. Do one of the following:

- **Best:** put your XRD lattice constant (and Cl x, if refined) into `Rb2HfCl6_conventional.vasp` (line 3–5 and the Cl coordinates), or replace the file with a CIF (`"structure_file": "Rb2HfCl6.cif"`).
- **Otherwise:** `RELAX_LATTICE=1 ./run.sh`. This runs a PBE `vc-relax` of the primitive cell first and continues with the relaxed cell (`run/Rb2HfCl6_relaxed.cfg`). PBE typically overestimates halide lattice constants by 1–2 %.

A review of A₂MX₆ compounds notes that small A cations can lower the cubic symmetry [3]. If your Rb₂HfCl₆ samples are not cubic, start from their actual structure (CIF) instead.

### 3.2 Pseudopotentials

Use **norm-conserving** pseudopotentials: exact exchange in pw.x is cheapest and most robust with them. A good choice is **PseudoDojo** PBE "standard" (`Rb-sp`, `Hf-sp`, `Cl`), together with the matching fully relativistic files for `00_prim_scf_soc`.

1. Put both sets in `./pseudo`.
2. File names are auto-detected (`Rb*.upf`, `Hf*.upf`, `Cl*.upf`). Scalar-relativistic and fully relativistic files are told apart by reading the UPF header.
3. If detection picks the wrong file, set `"pseudos"` / `"pseudos_fr"` in the config explicitly.

The `zval` in the config (Rb 9, Hf 26 with 4f in valence, Cl 7) is only used to write the template inputs. With UPFs present, their own valence charges are used, so a different Hf pseudopotential (e.g. 4f in the core, 12 e) is handled automatically.

### 3.3 Cutoff and functional

- **Cutoff.** `ecutwfc = 80` Ry is a starting point for Hf-sp/Cl. Converge E_abs and λ (70 → 80 → 90 Ry) on a quick PBE run. `ecutfock = 2·ecutwfc` makes exact exchange much cheaper; its small error cancels in the energy differences.
- **Functional.** PBE0 with `exx_fraction = 0.25` is the starting point. PBE underestimates the gap of these wide-gap chlorides and tends to delocalise the carriers. After step 00, compare the gap (+ SOC correction) with the measured optical gap of your samples. If needed, adjust `exx_fraction` (`EXX=0.30 ./run.sh` in a new `RUN_DIR`).

---

## 4. Running

```bash
mkdir pseudo && cp /path/to/{Rb,Hf,Cl}*.upf pseudo/        # SR + FR files
PW="mpirun -np 128 pw.x -nk 1" ./run.sh                      # or: sbatch run.sh
```

| step | what | notes for Rb₂HfCl₆ |
|---|---|---|
| (opt.) `lattice/00_prim_vcrelax` | PBE vc-relax, 9 atoms | only with `RELAX_LATTICE=1` |
| 00 | primitive cell, PBE, 6×6×6 k, SR and FR | gap, band-edge k-points, SOC correction |
| 01 | 2×2×2 supercell (72 atoms, 688 e⁻), PBE0 relaxation | E_g(R_g) |
| 02 | triplet ΔSCF exciton, relaxation from the JT seed | E_e(R_e) |
| 03 | exciton at R_g | E_e(R_g), vertical absorption |
| 04 | ground state at R_e | E_g(R_e), vertical emission |
| 05 | hole / electron / spin densities (cube) | localisation check |
| 06 | `analyze_dscf.py` | `run/results/` |

**Supercell.** The 2×2×2 primitive supercell contains 8 [HfCl₆] octahedra (Hf–Hf ≈ 7.2 Å). Γ, X and L of the primitive cell all fold onto its Γ point, so the band edges are captured whatever k-points step 00 finds. Its minimum width, 2a/√3 ≈ 11.8 Å, is just below the default 12 Å, so the config lowers `supercell_min_length` to 11.5 Å. The exciton is expected to be confined to one octahedron, so 72 atoms should be adequate. For a convergence check, `"supercell": [3, 3, 3]` gives 243 atoms.

**Cost.** Γ-only PBE0 with 72 atoms, 688 electrons and 352 bands per spin channel; the relaxations (01, 02) dominate. `max_seconds` stops pw.x cleanly before a 48 h limit. Resubmit `run.sh` to continue; for a timed-out 02, see `../delta-scf-qe/README.md`, Section 8.

**Overrides** (environment variables): `RUN_DIR`, `RELAX_LATTICE`, `FUNC`, `EXX`, `SPIN`, `SOC`, `TEMPS`, `PW`, `PP`, `PY`, `QE_WORKFLOW`. `run.sh` copies `Rb2HfCl6.cfg` into the run directory **only if it is not there yet**. To change settings for an existing series, edit `run/Rb2HfCl6.cfg`.

---

## 5. Two seeds: try both

A ΔSCF relaxation finds the nearest local minimum, so the starting distortion decides which STE you get. Run both candidate seeds and keep the one with the **lower E_e(R_e)**:

| series | seed | config change |
|---|---|---|
| `run/` (default) | JT distortion of one [HfCl₆]²⁻ octahedron | none |
| `run_cl/` | Cl₂⁻-like hole between neighbouring octahedra | `"seed_mode": "local_rattle", "seed_center": "Cl", "seed_neighbor_species": "Cl"` |

```bash
mkdir run_cl && cp Rb2HfCl6.cfg Rb2HfCl6_conventional.vasp run_cl/
# edit run_cl/Rb2HfCl6.cfg: the three seed keys above
RUN_DIR=run_cl ./run.sh
```

Steps 00/01 are identical in both series. To save time, copy `run/00_*` and `run/01_gs_relax.*` (with `run/tmp/gs*`) into `run_cl/` before starting; finished steps are skipped.

The singlet-like (`SPIN=mixed`) series in another `RUN_DIR` gives the singlet estimate E_S ≈ 2E_mixed − E_T at the same geometry.

---

## 6. Reading the results

`run/results/summary.txt` gives E_abs, E_em, E_ZPL, the Stokes shift, the self-trapping energy λ_e, λ_g, ΔQ, ħΩ, the Huang–Rhys factor S, and the PL peak and FWHM at each temperature. Figures: `fig_cc_diagram.png`, `fig_pl_spectra.png`, `fig_fwhm_vs_T.png`; the CC diagram data are in `cc_diagram.csv` and `cc_points.csv`. To overlay a measured spectrum:

```bash
cd run && python ../../delta-scf-qe/analyze_dscf.py --soc-sr 00_prim_scf.out --soc-fr 00_prim_scf_soc.out \
         --exp ../my_PL.dat --exp-units nm --name "Rb2HfCl6" --outdir results
```

**What a genuine STE looks like:**

1. λ_e and λ_g clearly positive (several hundred meV for this family). ΔQ and the bond changes are concentrated on **one** [HfCl₆] unit: "Most distorted coordination shells" should list one Hf with large Hf–Cl changes.
2. `hole.cube` on the Cl ligands of that octahedron (or on a Cl₂ pair), and `electron.cube` on its Hf-5d orbital.
3. Total magnetisation 2 μ_B (triplet), and all runs converged.
4. Then compare E_em, the Stokes shift and FWHM(T) with experiment.

**If λ ≈ 0** (the exciton stayed delocalised): use the other seed, a larger seed amplitude, or a larger `exx_fraction`. Check also that 02 started from the seeded geometry; the header of `02_es_relax.in` says which.

---

## 7. Limitations

- **Lattice constant:** an estimate until replaced by XRD or vc-relax (Section 3.1).
- **Single supercell size (72 atoms):** check with 3×3×3 if the result matters quantitatively.
- **Rigid SOC correction** (Section 2); **1D configuration-coordinate line shape** (one effective mode, harmonic).
- **Lowest exciton only.** Dopant emission (Te⁴⁺, Bi³⁺) needs a doped supercell, which this setup does not cover.

---

## 8. References

1. Blue STE emission and Te⁴⁺ doping in Rb₂HfCl₆ (cubic Fm-3m), *Inorg. Chem. Front.* (2024): [doi:10.1039/d4qi00109e](https://pubs.rsc.org/en/content/articlehtml/2024/qi/d4qi00109e).
2. Bi-doped / Cs-alloyed Rb₂HfCl₆ emission, *Chem. Mater.*: [acs.chemmater.2c02673](https://light.utoronto.ca/wp-content/uploads/2023/02/acs.chemmater.2c02673.pdf).
3. A₂MX₆ halide scintillators review: [arXiv:2409.10814](https://arxiv.org/pdf/2409.10814).
4. Cs₂HfCl₆ structure (cubic Fm-3m, XRD), *Dalton Trans.* (2022): [d2dt00223j](https://pubs.rsc.org/en/content/articlehtml/2022/dt/d2dt00223j).
5. Method: A. Alkauskas *et al.*, New J. Phys. **16**, 073026 (2014); K. Huang, A. Rhys, Proc. R. Soc. A **204**, 406 (1950).
