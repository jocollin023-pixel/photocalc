# ΔSCF exciton / self-trapped exciton / photoluminescence workflow for CP2K

> **New here?** [GUIDE.md, Section 4.3](../GUIDE.md#43-delta-scf-cp2k--cp2k-any-material) gives the short version of how to run this project. The full theory of STEs and PL line shapes, with derivations, is in [THEORY.md](../THEORY.md).

This is the CP2K version of `../delta-scf-qe`. From a **structure file** and the **CP2K basis-set / GTH-potential library**, it:

- finds the band-edge k-points;
- builds a supercell in which both band edges fold onto Γ;
- writes every CP2K input;
- computes the lowest exciton with ΔSCF, relaxes it (self-trapping), and builds the photoluminescence spectrum with a 1D configuration-coordinate model.

CP2K is a good engine for this:

- It works at the Γ point, which is exactly what a ΔSCF supercell calculation needs.
- With ADMM, hybrid functionals for 100–1000-atom cells are affordable.

**What is different from the QE version:**

| | QE (`delta-scf-qe`) | CP2K (this project) |
|---|---|---|
| basis / potentials | plane waves + UPF | Gaussian (MOLOPT) + GTH; auto-selected from the CP2K data files |
| triplet exciton | `occupations='from_input'` | `UKS` + `MULTIPLICITY 3` (ordinary SCF, OT minimiser) |
| singlet-like exciton | `from_input` | `UKS` + Maximum Overlap Method (`&MOM`), diagonalisation |
| hybrids | ACE exact exchange | PBE0 with truncated Coulomb + LR correction, or HSE06, with **ADMM** |
| spin–orbit coupling | `none` / `correction` / `full` | `none` / `shift` (CP2K has no self-consistent SOC in ground-state DFT) |
| band edges (step 00) | eigenvalues on the full mesh | `&BAND_STRUCTURE` on the full mesh, or a QE run, or k-points you give |

The physics and the analysis are identical. The derivations are in `../Cs2AgBiBr6-delta-scf/README.md`, Section 2.

---

## Contents

1. [Files](#1-files)
2. [Quick start](#2-quick-start)
3. [Workflow](#3-workflow)
4. [How the exciton is constrained in CP2K](#4-how-the-exciton-is-constrained-in-cp2k)
5. [Basis sets, potentials and hybrids](#5-basis-sets-potentials-and-hybrids)
6. [Band edges and the supercell](#6-band-edges-and-the-supercell)
7. [Spin–orbit coupling](#7-spinorbit-coupling)
8. [Seed, analysis and checks](#8-seed-analysis-and-checks)
9. [Troubleshooting](#9-troubleshooting)
10. [Limitations and version notes](#10-limitations-and-version-notes)
11. [References](#11-references)

---

## 1. Files

| file | purpose |
|---|---|
| `make_inputs.py` | Writes all CP2K inputs. Steps: `info`, `prim`, `gs`, `es`, `gs-at-es`, `all`. Standard library only. |
| `analyze_cp2k.py` | Four-point energies, ΔQ, ħΩ, Huang–Rhys S, PL(E, T), FWHM(T), localisation analysis, figures. Needs `numpy` and `matplotlib`; `scipy` is optional. |
| `cp2k_io.py` | CP2K library parsing and basis/potential/ADMM selection, input writer, output, trajectory and `.bs` parsers |
| `cryst.py`, `structio.py` | Crystal tools and structure readers (POSCAR, CIF with symmetry, pw.x in/out, ASE), shared with `delta-scf-qe` |
| `run_workflow.sh` | Driver: runs 00 → 06, regenerates each input from the previous output, skips finished steps |
| `config_example.cfg` | Every setting, with comments and defaults |
| `examples/Cs2AgBiBr6/` | Worked example: `example.cfg` plus generated inputs (02/03 are templates) |

---

## 2. Quick start

```bash
mkdir run_MyMaterial && cd run_MyMaterial
cp /path/to/delta-scf-cp2k/config_example.cfg my.cfg
# edit my.cfg: "structure_file", "data_dir" (CP2K data folder), "cutoff", "functional", ...

python /path/to/delta-scf-cp2k/make_inputs.py info --config my.cfg   # check first
CONFIG_FILE=my.cfg CP2K="mpirun -np 128 cp2k.psmp" /path/to/delta-scf-cp2k/run_workflow.sh
```

`info` prints:

- formula, space group and cell widths;
- for every element, the selected basis set, GTH potential, valence q and ADMM basis;
- the electron count;
- after step 00, the gap and the band-edge k-points;
- the supercell that will be used.

**CP2K must find its data files at run time.** That means the `BASIS_*` files, `GTH_POTENTIALS`, `BASIS_ADMM_UZH`, and `t_c_g.dat` for truncated PBE0. Set `CP2K_DATA_DIR` or copy the files into the run directory.

---

## 3. Workflow

| step | input | CP2K run | gives |
|---|---|---|---|
| 00 | `00_prim_bands.inp` | primitive cell, k-point SCF (PBE), `BAND_STRUCTURE` on the full mesh | `prim_bands.bs`: gap, VBM/CBM k-points |
| 01 | `01_gs_geo.inp` | supercell, RKS, `GEO_OPT` | E_g(R_g), R_g, `gs-RESTART.wfn` |
| 02 | `02_es_geo.inp` | UKS exciton, `GEO_OPT`, from the seeded geometry | E_e(R_e), R_e (`es-pos-1.xyz`) |
| 03 | `03_es_at_gs.inp` | UKS exciton, `ENERGY` at R_g | E_e(R_g) |
| 04 | `04_gs_at_es.inp` | RKS, `ENERGY` at R_e | E_g(R_e) |
| 05 | `05_es_cubes.inp` | UKS at R_e, restarted from `es-RESTART.wfn` | hole / electron orbitals, densities (cube) |
| 06 | `analyze_cp2k.py` | analysis | `results/` |

The commands, which `run_workflow.sh` runs for you:

```bash
python make_inputs.py prim     --config my.cfg
cp2k.psmp -i 00_prim_bands.inp -o 00_prim_bands.out
python make_inputs.py gs       --config my.cfg --bands prim_bands.bs
cp2k.psmp -i 01_gs_geo.inp -o 01_gs_geo.out
python make_inputs.py es       --config my.cfg --gs-out 01_gs_geo.out
cp2k.psmp -i 03_es_at_gs.inp -o 03_es_at_gs.out      # 02 and 03 are independent
cp2k.psmp -i 02_es_geo.inp   -o 02_es_geo.out
python make_inputs.py gs-at-es --config my.cfg --es-out 02_es_geo.out
cp2k.psmp -i 04_gs_at_es.inp -o 04_gs_at_es.out
cp2k.psmp -i 05_es_cubes.inp -o 05_es_cubes.out
python analyze_cp2k.py --config my.cfg --temps 10 80 150 220 300
```

**Keep each `.out` next to its `.inp` and the trajectory `PROJECT-pos-1.xyz`.** The final geometry of a `GEO_OPT` is read from the last trajectory frame. The cell and atom order come from the `.inp`.

Settings are applied in this order, each overriding the previous one:

1. built-in defaults;
2. the `--config` file;
3. command-line options: `--functional`, `--exx-fraction`, `--spin`, `--cutoff`, `--structure`.

In `run_workflow.sh` the same overrides are the environment variables `FUNC`, `EXX` and `SPIN`. Further switches: `BANDS=0` skips step 00; `PRIM_OUT=` takes the band edges from a pw.x run.

---

## 4. How the exciton is constrained in CP2K

N = number of electrons / 2 is the HOMO index.

| `exciton_spin` | CP2K settings | occupations | notes |
|---|---|---|---|
| `triplet` (default) | `UKS T`, `MULTIPLICITY 3`, OT | α: 1…N+1, β: 1…N−1 | Lowest state of S_z = 1. Aufbau within each spin channel, so an ordinary variational SCF is enough. No occupation constraint is needed and the OT minimiser is robust. This is the standard ΔSCF triplet exciton. |
| `mixed` | `UKS T`, `MULTIPLICITY 1`, diagonalisation, `ADDED_MOS`, `&MOM` with `DEOCC_ALPHA N`, `OCC_ALPHA N+1` | α: 1…N−1, N+1; β: 1…N | Open-shell determinant, ½ singlet + ½ triplet. MOM keeps the hole and electron in the orbitals that overlap most with the previous step. `MOM_TYPE IMOM` (reference = initial orbitals) is more resistant to variational collapse. |

The singlet can be estimated with the sum rule, at the same geometry:

```
E_singlet ≈ 2 E_mixed − E_triplet
```

The excited-state runs start from the ground-state wavefunction (`WFN_RESTART_FILE_NAME gs-RESTART.wfn`, `SCF_GUESS RESTART`). For MOM this is important: MOM must start from orbitals in which "HOMO" and "LUMO" mean something. If your CP2K version will not start a UKS run from an RKS restart file, set `"restart_from_gs": False`. For `mixed`, then first converge a UKS ground state and restart from it.

**Hole and electron orbitals (step 05).** CP2K writes `es_cubes-WFN_<index>_<spin>-1_0.cube`:

| scheme | hole | electron |
|---|---|---|
| triplet | β MO N (empty), `…_<N>_2-1_0.cube` | α MO N+1, `…_<N+1>_1-1_0.cube` |
| mixed | α MO N | α MO N+1 |

The exact file names are also written in the header of `05_es_cubes.inp`. `E_DENSITY_CUBE` gives the electron density; for UKS, CP2K also writes the spin density (file naming depends on the version).

---

## 5. Basis sets, potentials and hybrids

### 5.1 Automatic selection

For every element, `select_kinds` reads `data_dir/{basis_files, potential_file, admm_basis_file}` and chooses:

1. the first basis whose name, after stripping the `-qN` suffix, matches `basis_preference`. The defaults are `DZVP-MOLOPT-SR-GTH`, then the `DZVP-MOLOPT-PBE-GTH` (UZH) set, then other MOLOPT sets;
2. the potential `GTH-PBE-qN` with the **same q** as that basis;
3. the ADMM auxiliary basis (`admm-dzp-qN`, … or `cFIT3`) at the same q.

The valence charge is read from the potential's electron-count line. Override any element with `basis`, `potential`, `admm_basis` or `zval`. Only the library files that actually provide a chosen basis are written as `BASIS_SET_FILE_NAME`.

MOLOPT-**SR** (short-range) bases are the usual choice for condensed phases. Their diffuse functions are reduced, which keeps the overlap matrix well conditioned.

`cutoff` (default 500 Ry) and `rel_cutoff` (60) must be **converged** on energy differences.

### 5.2 Hybrid functionals

Semilocal PBE usually delocalises polarons and STEs, so a hybrid is the production choice. `exx_fraction` should be tuned so that the gap (+ SOC shift) matches experiment.

**`pbe0`** is PBE0 with a **truncated Coulomb operator** plus the PBE long-range correction (PBE0-TC-LRC):

```
&XC_FUNCTIONAL: PBE (SCALE_X 1−α) + PBE_HOLE_T_C_LR (CUTOFF_RADIUS R, SCALE_X α)
&HF: FRACTION α, POTENTIAL_TYPE TRUNCATED, CUTOFF_RADIUS R, T_C_G_DATA t_c_g.dat
```

R must not exceed half the smallest supercell width (minimum image). The default is R = min(6 Å, ½·w_min − 0.1 Å). Inputs warn when R < 4 Å.

**`hse`** is HSE06: `PBE` (SCALE_X 0) + `XWPBE` (SCALE_X −α, OMEGA 0.11), with `&HF` `SHORTRANGE` OMEGA 0.11.

**ADMM** (`use_admm`) uses `METHOD BASIS_PROJECTION` with `ADMM_PURIFICATION_METHOD NONE`. The same settings are used in all four calculations, so ADMM errors largely cancel in the energy differences. Without ADMM, hybrids at 80+ atoms with DZVP bases are very expensive.

`max_memory` (MB per MPI rank) controls how many HF integrals are stored. If the output reports that integrals are recomputed on the fly, raise it or use more nodes.

---

## 6. Band edges and the supercell

The Γ-only ΔSCF needs a supercell in which **the VBM and the CBM both fold onto Γ**. A k-point **k** (reduced coordinates of the primitive cell) folds if and only if **M·k** is an integer vector, where A_i = Σ_j M_ij a_j. With `"supercell": "auto"`, diagonal n₁×n₂×n₃ supercells are searched. The chosen one:

1. folds both band edges;
2. has a minimum width ≥ `supercell_min_length`;
3. has the fewest atoms;
4. stays within `supercell_max_atoms`.

The band edges come from one of three sources:

1. **Step 00 (CP2K).** A k-point SCF of the primitive cell (PBE, diagonalisation, `FULL_GRID`, no symmetry). `&BAND_STRUCTURE` then lists the whole even Γ-centred mesh as `SPECIAL_POINT`s. `00_prim_kpoints.json` keeps their order, so the `.bs` file is mapped back to reduced coordinates regardless of how CP2K prints them.
2. **A pw.x run** (`--prim-out`, or `PRIM_OUT=` in the driver), e.g. `00_prim_scf.out` from `../delta-scf-qe`. The k-points refer to that run's cell, so use the same primitive cell.
3. **Known edges** in the config: `"k_vbm": [[0.5, 0, 0.5]]`, `"k_cbm": [[0.5, 0.5, 0.5]]`.

Without any of these, the supercell is chosen by size only, with a warning.

`supercell.json` records the matrix, the atom count, the HOMO index, the selected kinds and the band edges. The supercell itself is written to `structure_supercell.vasp`.

---

## 7. Spin–orbit coupling

CP2K does not offer self-consistent (noncollinear) spin–orbit coupling for ground-state DFT and forces, so a fully SOC ΔSCF is not possible here.

| `soc` | effect |
|---|---|
| `"none"` | scalar-relativistic. Fine for light elements. |
| `"shift"` | `analyze_cp2k.py --config my.cfg` adds `soc_shift_eV` to E_abs, E_em and E_ZPL. Relaxation energies, ΔQ, ħΩ and S are not changed. |

Good sources for `soc_shift_eV` = E_g(SOC) − E_g(SR):

- `../delta-scf-qe` with `soc: "correction"`, which runs exactly this primitive-cell difference. Or pass the two pw.x outputs directly: `--soc-sr qe_sr.out --soc-fr qe_soc.out`.
- A published SR vs SOC band structure.

When SOC also changes the character of the band-edge states, or the geometry (strong-SOC p-band edges, e.g. Pb²⁺/Bi³⁺ conduction bands), check the rigid-shift assumption with `../delta-scf-qe` and `soc: "full"`.

---

## 8. Seed, analysis and checks

**Seed.** In a perfect crystal every atom sits on a symmetric site, so 02 starts from a distorted geometry around `seed_center`:

| `seed_mode` | distortion |
|---|---|
| `local_rattle` | random displacements of the centre and its shell |
| `breathing` | radial |
| `jt` | Jahn–Teller-like |

Choose the centre from chemistry (the atom that will host the hole), **try several seeds**, and keep the lowest E_e(R_e). To restart from another geometry, e.g. a PBE exciton geometry before a hybrid run: `make_inputs.py es --start-from other/02_es_geo.out`.

**Analysis** (`results/`) is identical to the QE version:

- `summary.txt` / `.json`: E_abs, E_em, E_ZPL, Stokes shift, λ_e (self-trapping energy), λ_g, ΔQ, ħΩ_g/ħΩ_e, Huang–Rhys S, PL peak and FWHM at each T, and the most distorted coordination shells;
- `pl_spectra.csv`, `fwhm_vs_T.csv`, `displacements.csv`;
- `cc_diagram.csv` (the two CC parabolas: Q, E_ground, E_excited) and `cc_points.csv` (the four ΔSCF points), for replotting the CC diagram;
- `fig_cc_diagram.png`, `fig_pl_spectra.png`, `fig_fwhm_vs_T.png`.

Options: `--temps`, `--sigma`, `--shift`, `--exp file --exp-units nm`, `--mass H=2.014`, `--shell-tol`, `--name`, `--no-cubic`.

**Before trusting the numbers, check:**

1. λ_e and λ_g are clearly positive, and the bond changes are concentrated on a few atoms.
2. The hole and electron cubes (step 05) are localised.
3. The UKS runs report the intended multiplicity, and ⟨S²⟩ ≈ 2 for the triplet.
4. All SCF cycles converged, i.e. no `SCF run NOT converged`; the analysis warns otherwise.
5. Results are stable against `cutoff`, basis (DZVP → TZVP), HF radius and supercell size.

---

## 9. Troubleshooting

| symptom | what to do |
|---|---|
| `element X: no basis/potential found` | Set `data_dir` correctly, check `basis_files` / `potential_file`, or set `basis`/`potential`/`zval` for that element. |
| `no ADMM auxiliary basis` | Your ADMM file lacks the element or q. Set `admm_basis`, use another `admm_basis_file` (e.g. `BASIS_ADMM` with `cFIT3`), or `use_admm: False`. |
| OT SCF slow or not converging | Increase `outer_max_scf`; change the OT `PRECONDITIONER` (e.g. `FULL_KINETIC`) in `scf_section` of `make_inputs.py`; first converge with PBE and restart. |
| MOM: the excitation collapses back to the ground state | Use `mom_type: "IMOM"`, start from a converged ground-state wfn, and use a clearer seed. |
| CP2K refuses `gs-RESTART.wfn` for a UKS run | `"restart_from_gs": False`. |
| `t_c_g.dat` not found | Copy it from the CP2K data directory, or set `"t_c_g_data": None` if your version computes the table internally. |
| 02 timed out | `mv 02_es_geo.out 02_part1.out; mv 02_es_geo.inp 02_part1.inp; python make_inputs.py es --config my.cfg --gs-out 01_gs_geo.out --start-from 02_part1.out`, then resubmit. The trajectory `es-pos-1.xyz` provides the last geometry. |
| "no diagonal supercell … folds both band edges" | Raise `supercell_max_atoms`/`supercell_max_mult`, or give a 3×3 `supercell`. |

---

## 10. Limitations and version notes

- **Closed-shell, non-magnetic insulators.** The electron count must be even and the ground state is RKS.
- **Lowest exciton only:** HOMO → LUMO at Γ of the supercell. Other excitations need different `DEOCC_*`/`OCC_*` indices in `&MOM`.
- **No self-consistent SOC** (Section 7).
- **Finite supercell and functional dependence.** Check the cell size and `exx_fraction`. Weakly bound free excitons are larger than any affordable cell.
- **1D-CC line-shape model.** One effective mode, harmonic surfaces. Fine for broad STE bands; multi-mode fine structure needs phonons.
- **CP2K version.** The inputs use current syntax: `BASIS_SET AUX_FIT` inside `&KIND` (CP2K ≥ 7; older versions use `AUX_FIT_BASIS_SET`), `&SCF/&MOM`, `ADMM_PURIFICATION_METHOD`, `PBE_HOLE_T_C_LR`, and `&BAND_STRUCTURE/&KPOINT_SET` with `UNITS B_VECTOR`. Keyword names occasionally change between releases. If CP2K rejects a keyword, check the input reference of your version (manual.cp2k.org) and adjust `make_inputs.py`, or add raw text via `extra_dft` / `extra_force_eval`.
- The output parser expects the standard `ENERGY| Total FORCE_EVAL ( QS ) energy` line (`[a.u.]` or `[hartree]`), `PROGRAM ENDED AT`, `GEOMETRY OPTIMIZATION COMPLETED` and `SCF run NOT converged`.

---

## 11. References

- T. D. Kühne *et al.*, J. Chem. Phys. **152**, 194103 (2020). *CP2K.*
- J. VandeVondele, J. Hutter, J. Chem. Phys. **127**, 114105 (2007). *MOLOPT basis sets.*
- S. Goedecker, M. Teter, J. Hutter, Phys. Rev. B **54**, 1703 (1996). *GTH pseudopotentials.*
- M. Guidon, J. Hutter, J. VandeVondele, J. Chem. Theory Comput. **6**, 2348 (2010). *ADMM.*
- M. Guidon, J. Hutter, J. VandeVondele, J. Chem. Theory Comput. **5**, 3010 (2009). *Truncated Coulomb PBE0 (PBE0-TC-LRC).*
- A. T. B. Gilbert, N. A. Besley, P. M. W. Gill, J. Phys. Chem. A **112**, 13164 (2008). *Maximum overlap method.*
- G. M. J. Barca, A. T. B. Gilbert, P. M. W. Gill, J. Chem. Theory Comput. **14**, 1501 (2018). *Initial maximum overlap method (IMOM).*
- T. Ziegler, A. Rauk, E. J. Baerends, Theor. Chim. Acta **43**, 261 (1977). *Sum rule for multiplets.*
- K. Huang, A. Rhys, Proc. R. Soc. A **204**, 406 (1950); A. Alkauskas *et al.*, New J. Phys. **16**, 073026 (2014). *Line shapes.*
