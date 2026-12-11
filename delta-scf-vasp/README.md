# ΔSCF exciton / self-trapped exciton / photoluminescence workflow for VASP

> **New here?** [GUIDE.md, Section 4.4](../GUIDE.md#44-delta-scf-vasp--vasp-any-material) gives the short version of how to run this project. The full theory of STEs and PL line shapes, with derivations, is in [THEORY.md](../THEORY.md).

This is the VASP version of `../delta-scf-qe` and `../delta-scf-cp2k`. From a **structure file** and **your PAW POTCAR library**, it:

- finds the band-edge k-points;
- builds a supercell in which both band edges fold onto Γ;
- writes every VASP input, one directory per step;
- computes the lowest exciton with ΔSCF, relaxes it (self-trapping), and builds the photoluminescence spectrum with a 1D configuration-coordinate model.

> **POTCAR files are licensed** by the VASP Software GmbH and are **not** part of this project. Point `potcar_dir` (or `$VASP_POTCAR_DIR`) at your own `potpaw_PBE` folder.

**What is different from the QE and CP2K versions:**

| | QE (`delta-scf-qe`) | CP2K (`delta-scf-cp2k`) | VASP (this project) |
|---|---|---|---|
| basis / potentials | plane waves + UPF | Gaussian + GTH | plane waves + PAW (POTCAR) |
| triplet exciton | `occupations='from_input'` | `MULTIPLICITY 3` | `ISPIN=2`, `NUPDOWN=2` (or `ISMEAR=-2` + `FERWE`/`FERDO`) |
| singlet-like exciton | `from_input` | `&MOM` | `ISMEAR=-2` + `FERWE`/`FERDO` |
| hybrids | ACE | PBE0-TC-LRC / HSE06 with ADMM | `LHFCALC`: HSE06 or PBE0 |
| spin–orbit coupling | `none` / `correction` / `full` | `none` / `shift` | `none` / `correction` / `full` (`vasp_ncl`) |
| Γ-only executable | – | – | `vasp_gam` for every scalar-relativistic supercell run |

The physics and the analysis are identical. The derivations are in `../Cs2AgBiBr6-delta-scf/README.md`, Section 2.

---

## Contents

1. [Files](#1-files)
2. [Quick start](#2-quick-start)
3. [Workflow](#3-workflow)
4. [How the exciton is constrained in VASP](#4-how-the-exciton-is-constrained-in-vasp)
5. [POTCARs, cutoff and hybrids](#5-potcars-cutoff-and-hybrids)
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
| `make_inputs.py` | Writes all VASP inputs. Steps: `info`, `prim`, `gs`, `es`, `gs-at-es`, `all`. Standard library only. |
| `analyze_vasp.py` | Four-point energies, ΔQ, ħΩ, Huang–Rhys S, PL(E, T), FWHM(T), localisation analysis, exciton-state checks, figures. Needs `numpy` and `matplotlib`; `scipy` is optional. |
| `vasp_io.py` | POTCAR selection and assembly, INCAR/KPOINTS writers, OUTCAR/OSZICAR/EIGENVAL parsers |
| `cryst.py`, `structio.py` | Crystal tools and structure readers (POSCAR/CONTCAR, CIF with symmetry, pw.x in/out, ASE), shared with the other two projects |
| `run_workflow.sh` | Driver: runs 00 → 06, regenerates each input from the previous output, skips finished steps, resumes interrupted relaxations |
| `config_example.cfg` | Every setting, with comments and defaults |
| `examples/Cs2AgBiBr6/` | Worked example: `example.cfg` plus generated inputs (02/03 are templates; `POTCAR.spec` instead of POTCAR) |

---

## 2. Quick start

```bash
mkdir run_MyMaterial && cd run_MyMaterial
cp /path/to/delta-scf-vasp/config_example.cfg my.cfg
# edit my.cfg: "structure_file", "potcar_dir", "functional", "nbands_multiple", "extra_incar" (NCORE), ...

python /path/to/delta-scf-vasp/make_inputs.py info --config my.cfg   # check first
CONFIG_FILE=my.cfg \
VASP_GAM="mpirun -np 128 vasp_gam" VASP_STD="mpirun -np 128 vasp_std" VASP_NCL="mpirun -np 128 vasp_ncl" \
  /path/to/delta-scf-vasp/run_workflow.sh
```

`info` prints:

- formula, space group and cell widths;
- for every element, the POTCAR label, ZVAL, ENMAX and TITEL;
- the electron count, ENCUT and LMAXMIX;
- after step 00, the gap and the band-edge k-points;
- the supercell, its NBANDS and the VASP executable that will be used.

---

## 3. Workflow

Each step is a directory with `INCAR`, `KPOINTS`, `POSCAR`, `POTCAR` and `VASP_BINARY` (`gam`, `std` or `ncl`; the driver reads it).

| step | directory | VASP run | gives |
|---|---|---|---|
| 00 | `00_prim/` | primitive cell, PBE, full Γ-centred mesh (`ISYM=0`), `vasp_std` | `EIGENVAL`: gap, VBM/CBM k-points |
| 00 | `00_prim_soc/` | same with `LSORBIT` (`soc: "correction"` only), `vasp_ncl` | gap(SOC) − gap(SR) |
| 01 | `01_gs/` | supercell, `ISPIN=1`, relaxation (`ISIF=2`) | E_g(R_g), R_g (`CONTCAR`) |
| 02 | `02_es/` | ΔSCF exciton, relaxation from the seeded geometry | E_e(R_e), R_e, `WAVECAR`, `CHGCAR` (spin density) |
| 03 | `03_es_at_gs/` | ΔSCF exciton, single point at R_g | E_e(R_g) |
| 04 | `04_gs_at_es/` | ground state, single point at R_e | E_g(R_e) |
| 05 | `05_parchg/` | `LPARD` from `02_es/WAVECAR`: hole and electron bands | `PARCHG.<N>.ALLK`, `PARCHG.<N+1>.ALLK` |
| 06 | `analyze_vasp.py` | analysis | `results/` |

The commands, which `run_workflow.sh` runs for you:

```bash
python make_inputs.py prim     --config my.cfg
(cd 00_prim && vasp_std)                         # + (cd 00_prim_soc && vasp_ncl) for soc = correction
python make_inputs.py gs       --config my.cfg --bands 00_prim
(cd 01_gs && vasp_gam)
python make_inputs.py es       --config my.cfg --gs-out 01_gs
(cd 03_es_at_gs && vasp_gam)                     # 02 and 03 are independent
(cd 02_es && vasp_gam)
python make_inputs.py gs-at-es --config my.cfg --es-out 02_es
(cd 04_gs_at_es && vasp_gam)
cp 02_es/WAVECAR 05_parchg/ && (cd 05_parchg && vasp_gam)
python analyze_vasp.py --config my.cfg --temps 10 80 150 220 300
```

Energies are the last `energy(sigma->0)` of each `OUTCAR`; geometries are read from `CONTCAR`.

**Restarting.** A step whose `OUTCAR` contains `General timing and accounting` is skipped. If a relaxation was interrupted (time limit), the driver moves the old `OUTCAR` to `OUTCAR.partN`, copies `CONTCAR` to `POSCAR` and runs again; the `WAVECAR` in the directory is the starting wavefunction. Inputs are generated only once: **delete a step directory to regenerate it** (e.g. after changing the config). Regenerating a directory removes its stale `CONTCAR` and `WAVECAR`.

Settings are applied in this order, each overriding the previous one:

1. built-in defaults;
2. the `--config` file;
3. command-line options: `--functional`, `--exx-fraction`, `--spin`, `--soc`, `--encut`, `--structure`.

In `run_workflow.sh` the same overrides are the environment variables `FUNC`, `EXX`, `SPIN` and `SOC`. Further switches: `BANDS=0` skips step 00; `PRIM_OUT=` takes the band edges from a pw.x run.

---

## 4. How the exciton is constrained in VASP

N = number of electrons / 2 is the HOMO index (N = number of electrons with SOC).

| `exciton_spin` | INCAR | occupations | notes |
|---|---|---|---|
| `triplet`, `triplet_method: "nupdown"` (default) | `ISPIN=2`, `NUPDOWN=2`, `ISMEAR=0` | up: 1…N+1, down: 1…N−1 | Lowest state with S_z = 1. Aufbau within each spin channel, so an ordinary variational SCF does the job; no occupation constraint is needed. The most robust choice, and the standard ΔSCF triplet exciton. |
| `triplet`, `triplet_method: "ferwe"` | `ISPIN=2`, `ISMEAR=-2`, `FERWE`, `FERDO` | same, fixed by band index | Identical state, but occupations are fixed. Useful if `NUPDOWN` lands on a different triplet. |
| `mixed` | `ISPIN=2`, `ISMEAR=-2`, `FERWE = (N−1)*1 1*0 1*1 …`, `FERDO = N*1 …` | up: 1…N−1, N+1; down: 1…N | Open-shell determinant, ½ singlet + ½ triplet. |

The singlet can be estimated with the sum rule, at the same geometry:

```
E_singlet ≈ 2 E_mixed − E_triplet
```

**`ISMEAR=-2` caveats.**

- `FERWE`/`FERDO` list one occupation per band, so **NBANDS must not change**. VASP rounds NBANDS up to a multiple of the number of band groups (NPAR = cores / NCORE). Set `nbands_multiple` to NPAR (or a multiple of it). `analyze_vasp.py` warns when the NBANDS in the OUTCARs of 02 and 03 differ.
- Occupations follow the **band index**, i.e. the energy ordering. If the empty hole level drops below occupied levels (or the electron level rises above empty ones) during the relaxation, the excitation can be lost (variational collapse). The analysis prints the Kohn–Sham levels and occupations around the gap from `EIGENVAL` and warns when band N+1 is empty.
- `ALGO=All` (with `TIME=0.4`) is used for the fixed-occupation runs (`algo_es`).

**Hole and electron (step 05).** `IBAND = N N+1` with `LSEPB`, read from `02_es/WAVECAR`:

| file | state | contents |
|---|---|---|
| `PARCHG.<N>.ALLK` | hole band | total (up + down) and magnetisation (up − down) |
| `PARCHG.<N+1>.ALLK` | electron band | same |

For the triplet, the hole is the **spin-down** component of band N: ρ_down = (total − magnetisation)/2. The electron is the spin-up component of band N+1. `02_es/CHGCAR` (written by 02) contains the spin density, whose two lobes show both carriers. `LORBIT=11` gives per-atom moments, and the analysis lists the largest ones.

---

## 5. POTCARs, cutoff and hybrids

### 5.1 POTCARs

For each element, `vasp_io.select_potcars` uses the VASP recommended PAW potential, e.g. `Cs_sv`, `Ag`, `Bi_d`, `Br`, `Pb_d`, `Ga_d`, `Sn_d`, `K_sv`. The file is `<potcar_dir>/<label>/POTCAR`. Override a label with `"potcar": {"Pb": "Pb"}`. ZVAL, ENMAX and TITEL are read from the file; a non-PBE `LEXCH` is flagged.

POSCAR species are sorted (all atoms of one element together), and the POTCAR is concatenated in the same order. Without POTCARs (e.g. to prepare inputs on a laptop), give `zval` and `encut`: the inputs are then written with a `POTCAR.spec` listing the labels in POSCAR order, and the driver stops until a POTCAR exists.

### 5.2 Cutoff and other tags

- `ENCUT` = `encut_factor` (1.3) × the largest ENMAX, rounded up to 10 eV, unless `encut` is set. **Converge it** on the energy differences.
- `LASPH = .TRUE.` and `LMAXMIX` = 4 (d elements) or 6 (f elements) are set automatically.
- `LREAL = Auto` is fast for large cells; it is the same in all four runs, so its small error cancels.
- Parallelisation and other tags (`NCORE`, `KPAR`, `IVDW`, DFT+U …) go in `extra_incar` (supercell runs) and `extra_incar_prim` (step 00).

### 5.3 Hybrid functionals

Semilocal PBE usually delocalises polarons and STEs, so a hybrid is the production choice. Tune `exx_fraction` so that the gap (+ SOC correction) matches experiment.

| `functional` | INCAR |
|---|---|
| `hse` (default) | `LHFCALC=.TRUE.`, `AEXX=α`, `HFSCREEN=0.2` (HSE06) |
| `pbe0` | `LHFCALC=.TRUE.`, `AEXX=α`, `HFSCREEN=0` |
| `pbe` | `GGA=PE` |

`PRECFOCK` (`Normal`, or `Fast` for cheaper relaxations) and `ALGO=All` are used for hybrids. Hybrid SCF from scratch is slow. If it struggles, first relax with `FUNC=pbe` in a separate directory, then copy its `WAVECAR` (same `ISPIN`) into the hybrid step directory before running.

---

## 6. Band edges and the supercell

The Γ-only ΔSCF needs a supercell in which **the VBM and the CBM both fold onto Γ**. A k-point **k** (reduced coordinates of the primitive cell) folds if and only if **M·k** is an integer vector, where A_i = Σ_j M_ij a_j. With `"supercell": "auto"`, diagonal n₁×n₂×n₃ supercells are searched. The chosen one:

1. folds both band edges;
2. has a minimum width ≥ `supercell_min_length`;
3. has the fewest atoms;
4. stays within `supercell_max_atoms`.

The band edges come from one of three sources:

1. **Step 00 (VASP).** PBE on the full Γ-centred mesh, `ISYM=0` (only time-reversal reduction). `EIGENVAL` k-points are already in reduced coordinates.
2. **A pw.x run** (`--prim-out`, or `PRIM_OUT=` in the driver), e.g. `00_prim_scf.out` from `../delta-scf-qe`.
3. **Known edges** in the config: `"k_vbm": [[0.5, 0, 0.5]]`, `"k_cbm": [[0.5, 0.5, 0.5]]`.

Without any of these, the supercell is chosen by size only, with a warning. `supercell.json` records the matrix, atom count, HOMO index, NBANDS, ENCUT, the POTCARs and the band edges. The supercell itself is written to `structure_supercell.vasp`.

**Use a relaxed lattice.** The supercell runs keep the cell fixed (`ISIF=2`). Relax the primitive cell first, with the same functional if you can afford it, or use the experimental lattice constant.

---

## 7. Spin–orbit coupling

| `soc` | what happens | cost |
|---|---|---|
| `"none"` | scalar-relativistic; `vasp_gam` | 1× |
| `"correction"` (recommended for heavy elements) | Step 00 also runs `00_prim_soc/` (PBE + `LSORBIT`, `vasp_ncl`). `analyze_vasp.py` adds gap(SOC) − gap(SR) to E_abs, E_em and E_ZPL. Relaxation energies, ΔQ, ħΩ and S come from the scalar-relativistic surfaces. | ≈1× |
| `"full"` | Every supercell run uses `LSORBIT=.TRUE.`, `vasp_ncl`, `MAGMOM = 3·nat*0`, `GGA_COMPAT=.FALSE.`. The ground state uses `ISMEAR=0`. The exciton is one `FERWE` list over spinors: spinor N emptied, spinor N+1 filled. `exciton_spin` is ignored (S_z is not a good quantum number). | 4–8× (and no `vasp_gam`) |

For Bi³⁺/Pb²⁺ compounds SOC lowers the conduction band by roughly 0.4–1 eV; the rigid correction captures most of this for the transition energies. Use `"full"` when SOC changes the character of the band-edge states and you need to check whether it changes the self-trapped geometry.

---

## 8. Seed, analysis and checks

**Seed.** In a perfect crystal every atom sits on a symmetric site, so 02 starts from a distorted geometry around `seed_center`:

| `seed_mode` | distortion |
|---|---|
| `local_rattle` | random displacements of the centre and its shell |
| `breathing` | radial |
| `jt` | Jahn–Teller-like |

The exciton runs use `ISYM=0`, so VASP does not symmetrise the seed away. Choose the centre from chemistry (the atom that will host the hole), **try several seeds**, and keep the lowest E_e(R_e). To restart from another geometry, e.g. a PBE exciton geometry before a hybrid run: `make_inputs.py es --gs-out 01_gs --start-from other/02_es`.

**Analysis** (`results/`) is identical to the QE/CP2K versions, plus VASP exciton checks:

- `summary.txt` / `.json`: E_abs, E_em, E_ZPL, Stokes shift, λ_e (self-trapping energy), λ_g, ΔQ, ħΩ_g/ħΩ_e, Huang–Rhys S, PL peak and FWHM at each T, and the most distorted coordination shells;
- exciton checks for 02 and 03: total magnetisation, Kohn–Sham levels and occupations of bands N−1…N+2 at Γ, and the largest local moments;
- `pl_spectra.csv`, `fwhm_vs_T.csv`, `displacements.csv`;
- `cc_diagram.csv` (the two CC parabolas: Q, E_ground, E_excited) and `cc_points.csv` (the four ΔSCF points), for replotting the CC diagram;
- `fig_cc_diagram.png`, `fig_pl_spectra.png`, `fig_fwhm_vs_T.png`.

Options: `--temps`, `--sigma`, `--shift`, `--soc`, `--soc-sr DIR --soc-fr DIR`, `--exp file --exp-units nm`, `--mass H=2.014`, `--shell-tol`, `--name`, `--no-cubic`. The analysis refuses to continue when NELECT differs between the four runs.

**Before trusting the numbers, check:**

1. λ_e and λ_g are clearly positive, and the bond changes are concentrated on a few atoms.
2. The local moments and the PARCHG files of step 05 are localised.
3. The total magnetisation is 2 μ_B for the triplet, and the occupations around the gap are the intended ones.
4. No SCF hit NELM and the relaxations reached `EDIFFG` (the analysis warns otherwise).
5. Results are stable against `encut`, `exx_fraction`, `PRECFOCK` and supercell size.

---

## 9. Troubleshooting

| symptom | what to do |
|---|---|
| `POTCAR … not found and no 'zval'` | Set `potcar_dir` to the folder that contains `Cs_sv/POTCAR` etc., or fix the label with `potcar`. |
| `ERROR: … POTCAR missing` from the driver | Inputs were generated without POTCARs; set `potcar_dir`, delete the step directories and rerun. |
| VASP changes NBANDS / complains about FERWE | Set `nbands_multiple` to NPAR = cores / NCORE (or a multiple of it), delete 02–05, regenerate. |
| Hybrid SCF very slow or diverging | Lower `time_step` (0.2), try `algo: "Damped"`, or start from a PBE `WAVECAR` (Section 5.3). |
| Excitation collapses (band N+1 empty, magnetisation wrong) | Use the default `triplet_method: "nupdown"` (no fixed occupations), a clearer seed, or a smaller `time_step`. |
| λ ≈ 0, no localisation | Use a hybrid / larger `exx_fraction`, another seed centre or mode, and check that 02 started from the seeded geometry (the INCAR header says which). |
| 02 timed out | Resubmit the driver: it continues from `CONTCAR` (Section 3). |
| "no diagonal supercell … folds both band edges" | Raise `supercell_max_atoms`/`supercell_max_mult`, or give a 3×3 `supercell`. |

---

## 10. Limitations and version notes

- **Closed-shell, non-magnetic insulators.** The electron count must be even and the ground state is `ISPIN=1`.
- **Lowest exciton only:** HOMO → LUMO at Γ of the supercell. Other excitations need edited `FERWE`/`FERDO`.
- **Finite supercell and functional dependence.** Check the cell size and `exx_fraction`. Weakly bound free excitons are larger than any affordable cell.
- **1D-CC line-shape model.** One effective mode, harmonic surfaces. Fine for broad STE bands; multi-mode fine structure needs phonons.
- **VASP version.** Written for VASP 5.4.4 / 6.x. The OUTCAR parser expects `energy(sigma->0) =`, `General timing and accounting`, `reached required accuracy`, `NELECT`, `NBANDS=`, `magnetization (x)` and the `Iteration n(m)` lines. With `LPARD=.TRUE.` and `ISTART=1`, VASP builds the band-decomposed densities from the `WAVECAR` instead of running a new SCF; the 05 INCAR is otherwise identical to 02, so NBANDS and occupations match the `WAVECAR`.
- The analysis does not use `vasprun.xml`; `EIGENVAL` and `OUTCAR` are enough.

---

## 11. References

- G. Kresse, J. Furthmüller, Phys. Rev. B **54**, 11169 (1996). *VASP.*
- G. Kresse, D. Joubert, Phys. Rev. B **59**, 1758 (1999); P. E. Blöchl, Phys. Rev. B **50**, 17953 (1994). *PAW.*
- J. Heyd, G. E. Scuseria, M. Ernzerhof, J. Chem. Phys. **118**, 8207 (2003); A. V. Krukau *et al.*, J. Chem. Phys. **125**, 224106 (2006). *HSE06.*
- J. Paier *et al.*, J. Chem. Phys. **124**, 154709 (2006). *Hybrid functionals in VASP.*
- T. Ziegler, A. Rauk, E. J. Baerends, Theor. Chim. Acta **43**, 261 (1977). *Sum rule for multiplets.*
- K. Huang, A. Rhys, Proc. R. Soc. A **204**, 406 (1950). *Huang–Rhys factor.*
- A. Alkauskas, B. B. Buckley, D. D. Awschalom, C. G. Van de Walle, New J. Phys. **16**, 073026 (2014). *ΔSCF + 1D-CC luminescence line shapes (NV centre, VASP).*
