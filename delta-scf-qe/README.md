# General ΔSCF exciton / self-trapped exciton / photoluminescence workflow (Quantum ESPRESSO)

> **New here?** [GUIDE.md, Section 4.2](../GUIDE.md#42-delta-scf-qe--quantum-espresso-any-material) gives the short version of how to run this project, and Section 5 how to start a new material. The full theory of STEs and PL line shapes, with derivations, is in [THEORY.md](../THEORY.md).

This workflow computes the lowest exciton of **any non-magnetic semiconductor or insulator** with the ΔSCF (constrained-occupation) method in `pw.x`. It also relaxes the exciton, so a self-trapped exciton (STE) can form, and computes the photoluminescence (PL) spectrum with a one-dimensional configuration-coordinate (1D-CC) model.

**What you supply:** a structure file and the pseudopotentials. Everything else has defaults:

- the band-edge k-points are found automatically;
- a supercell is chosen in which both band edges fold onto Γ;
- every input is generated;
- the analysis produces the absorption, emission and zero-phonon-line energies, the Stokes shift, the self-trapping energy, the Huang–Rhys factor, PL(E, T) and FWHM(T), and shows where the exciton localised.

**Spin–orbit coupling** is controlled by one option, `soc`:

| `soc` | meaning |
|---|---|
| `"none"` | scalar-relativistic everywhere |
| `"correction"` | scalar-relativistic supercell, plus a rigid SOC gap correction from the primitive cell |
| `"full"` | noncollinear + SOC in every calculation |

A material-specific, fully worked version for Cs₂AgBiBr₆ is in `../Cs2AgBiBr6-delta-scf/`. Its README explains the physics in more depth.

---

## Contents

1. [Files](#1-files)
2. [Quick start](#2-quick-start)
3. [The workflow step by step](#3-the-workflow-step-by-step)
4. [Physics in brief](#4-physics-in-brief)
5. [Choices for a new material](#5-choices-for-a-new-material)
6. [Spin–orbit coupling options](#6-spinorbit-coupling-options)
7. [Results and how to check them](#7-results-and-how-to-check-them)
8. [Troubleshooting](#8-troubleshooting)
9. [Scope and limitations](#9-scope-and-limitations)
10. [References](#10-references)

---

## 1. Files

| file | purpose |
|---|---|
| `make_inputs.py` | Generates all `pw.x`/`pp.x` inputs. Steps: `info`, `prim`, `gs`, `es`, `gs-at-es`, `all`. Standard library only. |
| `analyze_dscf.py` | Post-processing: energies, ΔQ, ħΩ, Huang–Rhys S, PL spectra, FWHM(T), localisation analysis, figures. Needs `numpy` and `matplotlib`; `scipy` is optional. |
| `qeio.py` | Periodic table, structure and supercell tools, band-folding test, `pw.x` input writer, `pw.x` output parser (energies, geometries, eigenvalues). |
| `structio.py` | Structure readers: POSCAR, CIF (with symmetry operations), `pw.x` input (ibrav = 0), `pw.x` output, and anything ASE reads. Primitive-cell reduction via spglib. |
| `run_workflow.sh` | Driver: runs every step, regenerates each input from the previous output, skips finished steps. Has a SLURM header. |
| `config_example.cfg` | Every setting, with comments and defaults. Copy it and edit it. |
| `examples/Cs2AgBiBr6_primitive.vasp` | Example structure |
| `examples/Cs2AgBiBr6/` | Worked example: `example.cfg` plus all generated inputs (templates for 02/03) |

**Optional Python packages:**

- `spglib`: reduces conventional cells to primitive cells and reports the space group (recommended).
- `ase`: reads any other structure format.
- `scipy`: finite-temperature quantum line shape.

---

## 2. Quick start

```bash
mkdir run_MyMaterial && cd run_MyMaterial
cp /path/to/general-delta-scf/config_example.cfg my.cfg
mkdir pseudo && cp /path/to/*.upf pseudo/          # NC pseudopotentials (FR too if soc != "none")
# edit my.cfg: "structure_file": "MyMaterial.cif", "soc": ..., "ecutwfc": ...

python /path/to/general-delta-scf/make_inputs.py info --config my.cfg    # check before running
CONFIG_FILE=my.cfg PW="mpirun -np 128 pw.x" /path/to/general-delta-scf/run_workflow.sh
```

The only required key is `structure_file`. With `"pseudos": {}`, the pseudopotentials are found automatically in `pseudo_dir`:

- For each element, the first `*.upf` whose name starts with the symbol followed by `.`, `_` or `-` is used, e.g. `Cs.upf`, `Cs_ONCV_PBE-1.2.upf`, `cs_pbe_v1.uspp.F.UPF`. `B` will not match `Br.upf`.
- Scalar-relativistic and fully relativistic files are told apart by the UPF header.
- The valence charge is read from each file (`z_valence`).

`info` prints:

- formula, number of atoms and space group;
- the pseudopotentials found and the electron count;
- after step 00 (with `--prim-out`), the gap and the band-edge k-points;
- the supercell that will be used.

**Run `info` before spending CPU time.**

---

## 3. The workflow step by step

| step | file | calculation | gives |
|---|---|---|---|
| 00 | `00_prim_scf.in` | primitive cell, full k-mesh (`nosym`), PBE | gap, VBM/CBM k-points |
| 00 | `00_prim_scf_soc.in` | same with SOC (only `soc = "correction"`) | Δ_SOC = E_g(SOC) − E_g(SR) |
| 00 | `00_prim_vcrelax.in` | optional lattice relaxation | lattice check |
| 01 | `01_gs_relax.in` | supercell ground state, relax | E_g(R_g), R_g |
| 02 | `02_es_relax.in` | ΔSCF exciton, relax (from a seeded geometry) | E_e(R_e), R_e |
| 03 | `03_es_scf_at_gs.in` | ΔSCF exciton at R_g | E_e(R_g) |
| 04 | `04_gs_scf_at_es.in` | ground state at R_e | E_g(R_e) |
| 05 | `05_pp_{hole,electron,spin}.in` | `pp.x` | `hole.cube`, `electron.cube`, `spin.cube` |
| 06 | `analyze_dscf.py` | analysis | `results/` |

The commands, which `run_workflow.sh` runs for you:

```bash
python make_inputs.py prim     --config my.cfg
pw.x -in 00_prim_scf.in > 00_prim_scf.out            # (+ 00_prim_scf_soc for soc="correction")
python make_inputs.py gs       --config my.cfg --prim-out 00_prim_scf.out
pw.x -in 01_gs_relax.in > 01_gs_relax.out
python make_inputs.py es       --config my.cfg --gs-out 01_gs_relax.out
pw.x -in 03_es_scf_at_gs.in > 03_es_scf_at_gs.out     # 02 and 03 are independent
pw.x -in 02_es_relax.in     > 02_es_relax.out
python make_inputs.py gs-at-es --config my.cfg --es-out 02_es_relax.out
pw.x -in 04_gs_scf_at_es.in > 04_gs_scf_at_es.out
pp.x -in 05_pp_hole.in; pp.x -in 05_pp_electron.in; pp.x -in 05_pp_spin.in
python analyze_dscf.py --soc-sr 00_prim_scf.out --soc-fr 00_prim_scf_soc.out   # soc="correction"
python analyze_dscf.py                                                          # soc="none"/"full"
```

`make_inputs.py all` writes 00, 01 and template 02/03 from the ideal structure, for inspection (see `examples/Cs2AgBiBr6/`). Regenerate 02/03 after 01 has finished.

Settings are applied in this order, each overriding the previous one:

1. built-in defaults in `make_inputs.py`;
2. the `--config` file;
3. command-line options: `--soc`, `--functional`, `--exx-fraction`, `--spin`, `--ecutwfc`, `--structure`.

In `run_workflow.sh` the same overrides are the environment variables `SOC`, `FUNC`, `EXX` and `SPIN`.

---

## 4. Physics in brief

**ΔSCF** solves the Kohn–Sham equations with one electron moved from the VBM to the CBM (`occupations = 'from_input'`). The orbitals relax self-consistently around the electron–hole pair, and the forces let the lattice relax **on the excited-state surface**. If the lattice distortion lowers the energy enough, the exciton localises: a self-trapped exciton.

**Four-point scheme.** E_g/E_e are the ground and excited state; R_g/R_e are their relaxed geometries.

```
E_abs  = E_e(R_g) − E_g(R_g)        vertical absorption
E_em   = E_e(R_e) − E_g(R_e)        vertical emission  (~ PL peak)
E_ZPL  = E_e(R_e) − E_g(R_g)        zero-phonon line
λ_e    = E_e(R_g) − E_e(R_e)        excited-state relaxation (self-trapping energy)
λ_g    = E_g(R_e) − E_g(R_g)        ground-state relaxation
Stokes = E_abs − E_em = λ_e + λ_g
```

**1D configuration coordinate:**

```
ΔQ² = Σ_i m_i |ΔR_i|²
ħΩ_g = ħ √(2λ_g)/ΔQ,   ħΩ_e = ħ √(2λ_e)/ΔQ,   S = λ_g / ħΩ_g
```

ħ·√(eV/(amu Å²)) = 64.654 meV.

**PL line shape**, L(E) ∝ E³ · A(E, T), with two models for A:

1. **Quantum Huang–Rhys progression** for one effective mode at finite T (Bessel-function weights), Gaussian-broadened by `--sigma`.
2. **Semiclassical Gaussian** that keeps Ω_e ≠ Ω_g:

   ```
   σ² = S (ħΩ_g)² (Ω_g/Ω_e) coth(ħΩ_e / 2kT)
   FWHM(T) = 2.355 · √(σ² + σ_inh²)
   ```

   This reduces to the familiar 2.355 √S ħΩ √coth law when Ω_e = Ω_g.

The derivations are in `../Cs2AgBiBr6-delta-scf/README.md`, Section 2.

---

## 5. Choices for a new material

### 5.1 Structure and primitive cell

- **Start from a well-relaxed or experimental structure.** Production runs normally keep the lattice fixed. `00_prim_vcrelax.in` is a sanity check.
- With `"primitive": True` and spglib installed, conventional CIF cells are reduced to the primitive cell. The supercell search and the fold test work in **the basis of the cell actually used**.
- Disordered CIFs (partial occupancies) are rejected. Build an ordered model first.

### 5.2 Supercell: band folding (done automatically)

`occupations = 'from_input'` works only with **one k-point**. The exciton is therefore described at Γ of a supercell, and **the VBM and CBM must both fold onto Γ**, otherwise the exciton is built from the wrong states.

Step 00 runs the primitive cell on an even Γ-centred mesh with `nosym = .true.`. The mesh is generated from `prim_kspacing` and contains the zone-boundary points. `make_inputs.py` then reads every eigenvalue and collects all k-points within 5 meV of the VBM and of the CBM.

A k-point (reduced coordinates **k**) folds onto Γ of the supercell **M** (A_i = Σ_j M_ij a_j) if and only if **M·k is an integer vector**. With `"supercell": "auto"`, the diagonal supercells n₁×n₂×n₃ are searched and the chosen one:

1. folds at least one VBM and one CBM k-point onto Γ;
2. has a minimum perpendicular width ≥ `supercell_min_length` (default 12 Å);
3. has the fewest atoms, with ties broken by the larger width;
4. stays within `supercell_max_atoms`.

The choice is printed and stored in `supercell.json`, and the supercell is written to `structure_supercell.vasp`.

Examples:

- edges at Γ (direct gap at Γ): any supercell works;
- edges at zone-boundary points (k = ½) need even multiples;
- k = ⅓ needs multiples of 3.

A supercell matrix you give yourself (`"supercell": [2,2,2]` or a 3×3 matrix) is checked, and you are warned if it does not fold the edges. If no diagonal supercell works within the limits, raise `supercell_max_atoms` or give a non-diagonal matrix.

If the true band extremum lies off the mesh, e.g. at a low-symmetry point, use a denser `prim_kpts`, or determine it from a band structure and set the supercell by hand.

### 5.3 Pseudopotentials and cut-offs

- Use **norm-conserving** pseudopotentials (PseudoDojo, SG15) for hybrid functionals. EXX with US or PAW works in `pw.x` but is much slower.
- `ecutrho` defaults to 4 × `ecutwfc` for NC, or 8 × when any US/PAW file is detected.
- **Converge `ecutwfc`** on the energy *differences* (E_abs), not only total energies.
- For `soc = "correction"` or `"full"`, provide a fully relativistic set of the same family. It is detected from the UPF header, or set it with `pseudos_fr`.

### 5.4 Functional

Semilocal PBE suffers from self-interaction error, which usually **delocalises** polarons and STEs. Use PBE for cheap pre-relaxation, and **PBE0/HSE for production** (`functional`, `exx_fraction`).

Tune `exx_fraction` so that the supercell gap from `01_gs_relax.out` (`highest occupied, lowest unoccupied level`), plus Δ_SOC, matches experiment. Then keep it fixed.

**Cheaper route:**

1. Run the whole series with `FUNC=pbe`.
2. Start the hybrid 02 from the PBE exciton geometry:

   ```bash
   python make_inputs.py es --config my.cfg --gs-out 01_gs_relax.out --start-from ../pbe/02_es_relax.out
   ```

Other options:

- `"hubbard"` writes a `HUBBARD` card (QE ≥ 7.1) for DFT+U, which can also be used instead of, or on top of, a hybrid.
- Any other `pw.x` keyword can be added through `extra_control`, `extra_system` or `extra_electrons` (e.g. `{"vdw_corr": "grimme-d3"}`).

### 5.5 Exciton spin (`soc = "none"` or `"correction"`)

| `exciton_spin` | occupations (N = VBM band) | S_z |
|---|---|---|
| `triplet` (default) | up: 1…N+1, down: 1…N−1 | 1, pure spin state, robust SCF |
| `mixed` | up: 1…N−1, N+1; down: 1…N | 0, ½ singlet + ½ triplet |

To estimate the singlet, run both schemes at the same geometry:

```
E_singlet ≈ 2 E_mixed − E_triplet
```

### 5.6 Where the exciton localises: the seed

In a perfect crystal every atom sits on a symmetric site, so the excited-state relaxation needs a symmetry-breaking start. `nosym = .true.` is set in 02/03, and `make_inputs.py es` distorts the geometry around a centre atom:

| `seed_mode` | distortion of the centre's first shell |
|---|---|
| `local_rattle` (default) | random displacements of size `seed_amplitude` (unbiased) |
| `breathing` | radial; `+` expands, `−` contracts (`seed_amplitude`) |
| `jt` | Jahn–Teller-like: 2 neighbours along `seed_axis` by `seed_axial`, others by `seed_equatorial` |
| `none` | only the global rattle `noise` |

**Choose the centre with chemistry.** Typical choices:

- the cation whose d/s states form the VBM, where the hole sits (e.g. Ag in Cs₂AgBiBr₆, Cu in Cu(I) halides);
- for halides, the halogen pair (V_k-centre-like hole);
- for oxides, an oxygen (O⁻ hole polaron).

Set `seed_center` to a species (the atom nearest the cell centre is used) or to a 1-based atom index. Use `seed_neighbor_species` to restrict the shell, e.g. to `"Br"`.

**Try several seeds** and keep the lowest E_e(R_e). If every seed relaxes back (λ_e ≈ 0), the exciton is free (delocalised) at this level of theory.

---

## 6. Spin–orbit coupling options

| `soc` | what is run | when to use | cost |
|---|---|---|---|
| `"none"` | scalar-relativistic everywhere (nspin = 2 for the exciton) | light elements (up to about 4th row) where SOC changes the gap by ≲ 0.05 eV | 1× |
| `"correction"` | as `"none"`, plus `00_prim_scf_soc.in` (primitive cell, noncollinear + SOC). `analyze_dscf.py` adds Δ_SOC = E_g(SOC) − E_g(SR) to E_abs, E_em and E_ZPL. | heavy elements (Pb, Bi, Sn, I, …) when SOC mainly shifts a band rigidly; good default for heavy elements | 1× + a small primitive-cell run |
| `"full"` | every run noncollinear with `lspinorb` and FR pseudopotentials | SOC changes the character or ordering of the edge states, or you need SOC-consistent geometries and λ | ~4–8× per run (spinors, no Γ tricks); hybrid + SOC at 100+ atoms is very expensive |

**Details of `soc = "full"`:**

- The ΔSCF constraint is a **single** `OCCUPATIONS` block of `nbnd` spinor bands. Band N (= number of electrons) is emptied and band N+1 is filled. S_z is not a good quantum number, so `exciton_spin` is ignored. The state is the lowest spin–orbit exciton of that occupation pattern.
- `starting_magnetization(1)` is set in 02/03 so that the excited state may develop magnetisation (`domag`). Ground-state runs are non-magnetic.
- Γ tricks (`K_POINTS gamma`) do not exist for noncollinear calculations, so all supercell runs use `K_POINTS automatic 1 1 1 0 0 0` (still one k-point).
- The band edges in step 00 come from the noncollinear primitive run itself. `nbnd` doubles (`nbnd_extra` × 2).
- No `05_pp_spin.in` is written. `pp.x` writes the noncollinear magnetisation with different options; the hole and electron densities are still produced.
- Some recent `pw.x` versions derive SOC from the FR pseudopotentials and may warn about, or reject, `lspinorb`. If yours rejects it, delete that line from the inputs.

Checking `"correction"` against `"full"` on a smaller supercell or with PBE is a good test of the rigid-shift assumption.

---

## 7. Results and how to check them

`analyze_dscf.py` writes to `results/`:

| file | contents |
|---|---|
| `summary.txt`, `summary.json` | energies, ΔQ, ħΩ, S, PL peak and FWHM at each T, most distorted coordination shells |
| `pl_spectra.csv`, `fwhm_vs_T.csv`, `displacements.csv` | data |
| `cc_diagram.csv`, `cc_points.csv` | configuration-coordinate diagram data: the two parabolas (Q, E_ground, E_excited) and the four ΔSCF points, for replotting |
| `fig_cc_diagram.png`, `fig_pl_spectra.png`, `fig_fwhm_vs_T.png` | figures |

Useful options:

| option | effect |
|---|---|
| `--temps` | temperatures to plot |
| `--sigma` | extra Gaussian broadening (eV) |
| `--shift` | additional rigid shift (eV) |
| `--exp file --exp-units nm` | overlay experimental PL |
| `--mass H=2.014` | override a mass, e.g. for isotopes |
| `--shell-tol` | width of the coordination shell |
| `--name` | material name in titles |
| `--no-cubic` | drop the E³ factor |

**Localisation analysis.** For every atom, its first coordination shell in R_g (neighbours within (1 + `shell-tol`) × the nearest-neighbour distance) is compared with the same bonds in R_e, and the atoms are ranked by Σ|Δd|. The top entries show **where** the exciton trapped and **how** (elongation, contraction, dimerisation). The participation ratio of the displacements estimates how many atoms are involved.

**Before trusting the numbers, check:**

1. λ_e and λ_g are clearly positive, and the PR is a few to ~10 atoms, not ~all atoms.
2. `hole.cube` / `electron.cube` (VESTA) are localised, not spread over the whole cell.
3. In the 02 output (`verbosity='high'`), the emptied level lies **in the gap**, separated from the valence band.
4. `total magnetization` = 2.00 for the triplet, 0.00 for mixed.
5. The supercell gap (01) equals the primitive gap (00) at the same functional. This confirms the folding.
6. E_em and λ change by only a few tens of meV in a larger supercell (`supercell_min_length` ↑).

---

## 8. Troubleshooting

| symptom | what to do |
|---|---|
| `odd number of electrons` | The structure is open-shell or magnetic in its ground state. This workflow needs a closed-shell insulator; see Section 9. |
| `cannot read …upf and no 'zval'` | The pseudopotentials are not in `pseudo_dir`. Copy them, or set `pseudos`. `zval` only lets you generate inputs early. |
| ΔSCF SCF oscillates | `mixing_beta_es` 0.1, `extra_electrons: {"mixing_mode": "local-TF"}`, more `electron_maxstep`. Degenerate edge states at the symmetric geometry (step 03) are the usual cause; a tiny `noise` also helps. |
| hole jumps to another orbital / sudden energy drop | Occupations follow the band **index**. Inspect the eigenvalues near the gap; use the triplet scheme, a clearer seed or a larger cell. |
| relaxes back to the symmetric structure | Use a hybrid (or larger α), another `seed_mode`/`seed_center`, or a larger amplitude. |
| 02 timed out | `mv 02_es_relax.out 02_part1.out; python make_inputs.py es --config my.cfg --gs-out 01_gs_relax.out --start-from 02_part1.out`, then resubmit. `run_workflow.sh` will not overwrite that input. |
| "no diagonal supercell … folds both band edges" | Raise `supercell_max_atoms` / `supercell_max_mult`, or give a 3×3 `supercell` matrix. |
| structure format not recognised | `pip install ase`, or convert to POSCAR/CIF. |

---

## 9. Scope and limitations

- **Closed-shell, non-magnetic insulators only.** The ground state is computed with `nspin = 1` (or non-magnetic noncollinear). Magnetic hosts need an extension: a fixed magnetic ground state with spin-resolved occupations.
- **One exciton, lowest occupation pattern.** Band N → N+1 at Γ of the supercell. Other excited states (e.g. a hole deeper in the valence band) require editing `OCCUPATIONS`.
- **Finite supercell.** E_e(R_g) is a confined, delocalised exciton. Weakly bound Wannier excitons are larger than any affordable cell, so λ_e is a lower bound on how strongly a free exciton would self-trap. Check the cell-size dependence.
- **Functional-dependent localisation.** The result depends on α (or U). Report it, and test its influence.
- **1D-CC model.** One effective mode, harmonic surfaces. This is good for broad STE bands (S ≫ 1). Resolving vibronic fine structure needs a multi-mode treatment with supercell phonons (Alkauskas *et al.* 2014).
- **SOC** as a rigid shift (`"correction"`) assumes SOC does not change the geometry or the character of the edge states. Use `"full"` to verify.
- The `auto` supercell search tries **diagonal** multiples only. Give a matrix for non-diagonal choices.

---

## 10. References

- P. Giannozzi *et al.*, J. Phys.: Condens. Matter **21**, 395502 (2009); **29**, 465901 (2017). *Quantum ESPRESSO.*
- K. Huang, A. Rhys, Proc. R. Soc. A **204**, 406 (1950). *Huang–Rhys theory.*
- A. Alkauskas, B. B. Buckley, D. D. Awschalom, C. G. Van de Walle, New J. Phys. **16**, 073026 (2014). *1D-CC and multi-mode luminescence line shapes.*
- T. Ziegler, A. Rauk, E. J. Baerends, Theor. Chim. Acta **43**, 261 (1977). *Multiplet energies from ΔSCF.*
- J. P. Perdew, M. Ernzerhof, K. Burke, J. Chem. Phys. **105**, 9982 (1996). *PBE0.*
- J. Heyd, G. E. Scuseria, M. Ernzerhof, J. Chem. Phys. **118**, 8207 (2003). *HSE.*
- D. R. Hamann, Phys. Rev. B **88**, 085117 (2013). *ONCV pseudopotentials.*
- M. J. van Setten *et al.*, Comput. Phys. Commun. **226**, 39 (2018). *PseudoDojo.*
- A. Togo, I. Tanaka, *spglib*, arXiv:1808.01590 (2018).
- J. Luo *et al.*, Nature **563**, 541 (2018). *Self-trapped excitons in a halide double perovskite.*
