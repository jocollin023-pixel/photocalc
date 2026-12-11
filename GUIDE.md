# Easy guide: how to use each project

This folder contains five projects that compute **self-trapped excitons (STEs)** and **photoluminescence (PL) spectra** with the ΔSCF method. They all follow the same recipe. This guide explains:

1. which project to use;
2. the one-time setup;
3. the common pattern of every run;
4. step-by-step instructions for each project;
5. how to read the results.

The physics behind every number is in [THEORY.md](THEORY.md). Each project's own `README.md` has the full reference.

---

## Contents

1. [Which project should I use?](#1-which-project-should-i-use)
2. [One-time setup](#2-one-time-setup)
3. [The common pattern](#3-the-common-pattern)
4. [Project guides](#4-project-guides)
   - [4.1 `Cs2AgBiBr6-delta-scf` (QE, Cs₂AgBiBr₆ only)](#41-cs2agbibr6-delta-scf--quantum-espresso-cs₂agbibr₆-only)
   - [4.2 `delta-scf-qe` (QE, any material)](#42-delta-scf-qe--quantum-espresso-any-material)
   - [4.3 `delta-scf-cp2k` (CP2K, any material)](#43-delta-scf-cp2k--cp2k-any-material)
   - [4.4 `delta-scf-vasp` (VASP, any material)](#44-delta-scf-vasp--vasp-any-material)
   - [4.5 `Rb2HfCl6-delta-scf-qe` (QE, Rb₂HfCl₆)](#45-rb2hfcl6-delta-scf-qe--quantum-espresso-rb₂hfcl₆)
5. [Starting a new material](#5-starting-a-new-material)
6. [Reading the results](#6-reading-the-results)
7. [Common problems](#7-common-problems)

---

## 1. Which project should I use?

| your situation | use |
|---|---|
| Cs₂AgBiBr₆, Quantum ESPRESSO | `Cs2AgBiBr6-delta-scf/` (structure built in, every choice explained for this material) or `delta-scf-qe/examples/Cs2AgBiBr6/` |
| Rb₂HfCl₆, Quantum ESPRESSO | `Rb2HfCl6-delta-scf-qe/` |
| any other material, Quantum ESPRESSO | `delta-scf-qe/` |
| any material, CP2K (cheapest hybrids for large cells, thanks to ADMM) | `delta-scf-cp2k/` |
| any material, VASP | `delta-scf-vasp/` |

How the codes differ for this task:

| | QE | CP2K | VASP |
|---|---|---|---|
| hybrid cost for 70–300 atoms | high | **low** (ADMM) | high |
| self-consistent SOC | yes (`soc: "full"`) | no (rigid shift only) | yes (`soc: "full"`) |
| pseudopotentials | free (UPF) | free (GTH, in CP2K's data folder) | licensed POTCARs |
| input generation needs | UPF files or `zval` | CP2K data files or explicit basis names | POTCARs or `zval` + `encut` |

All projects produce the same results (`results/summary.txt`, spectra, figures), so you can cross-check one code with another.

---

## 2. One-time setup

**On the machine that runs the analysis** (login node, laptop):

```bash
python3 -m venv ~/dscf-env && source ~/dscf-env/bin/activate
pip install numpy scipy matplotlib spglib        # spglib: primitive-cell reduction (general projects)
```

- `make_inputs.py` needs only the Python standard library, plus `spglib` for the general projects.
- `analyze_*.py` needs `numpy` and `matplotlib`; `scipy` is optional and only used for the finite-temperature quantum line shape.

**On the cluster:**

- the DFT code: QE 7.x (`pw.x`, `pp.x`), CP2K ≥ 7, or VASP 5.4.4 / 6.x (`vasp_gam`, `vasp_std`, `vasp_ncl`);
- the pseudopotentials for your elements (Section 4 of each project);
- copy or clone this whole folder. The material projects (`Rb2HfCl6-delta-scf-qe`) call `../delta-scf-qe`, so keep the folders side by side.

---

## 3. The common pattern

Every project follows the same five moves.

```
① copy + edit a config file   →   ② check with "info"   →   ③ run the driver
→   ④ check that the exciton localised   →   ⑤ read results/summary.txt and the figures
```

### The steps inside the driver

| step | what it computes | why |
|---|---|---|
| 00 | primitive cell: band gap, band-edge k-points (+ SOC gap) | chooses a supercell whose band edges fold onto Γ; SOC correction |
| 01 | supercell ground state, relaxed | E_g(R_g) and the reference geometry R_g |
| 02 | ΔSCF exciton, relaxed from a symmetry-breaking seed | E_e(R_e): the self-trapped exciton |
| 03 | ΔSCF exciton at R_g | E_e(R_g): vertical absorption |
| 04 | ground state at R_e | E_g(R_e): vertical emission |
| 05 | hole / electron / spin densities | shows where the exciton localised |
| 06 | analysis | energies, ΔQ, ħΩ, S, PL(E, T), FWHM(T), figures |

### Rules that hold in every project

- **Config file.** One Python dict (`{ "key": value, ... }`), comments with `#`. Missing keys keep their defaults; a misspelled key stops the script with the list of valid keys. Command-line options and driver environment variables (`FUNC`, `EXX`, `SPIN`, `SOC`) override the file.
- **One series per directory.** Run the driver in an empty directory per calculation series (functional, α, seed). Keep the config there, so every result can be reproduced.
- **Resubmitting is safe.** Finished steps are skipped (`JOB DONE` / `PROGRAM ENDED AT` / VASP timing line). Just resubmit after a time-out.
- **Templates.** The `02`/`03` inputs written by `make_inputs.py all` are templates on the ideal structure. The driver rewrites them from the relaxed ground state after step 01.
- **Steps 02 and 03 are independent.** On a cluster you can run them at the same time.

---

## 4. Project guides

### 4.1 `Cs2AgBiBr6-delta-scf` — Quantum ESPRESSO, Cs₂AgBiBr₆ only

The structure (a = 11.25 Å, 80-atom 2×2×2 supercell) is built in. Every choice is explained in its README.

**You need:** norm-conserving UPFs for Cs, Ag, Bi, Br in `./pseudo`, plus fully relativistic ones for the SOC correction.

```bash
cd Cs2AgBiBr6-delta-scf
cp config_example.cfg my.cfg
#  edit my.cfg: "pseudos", "pseudos_fr" (your file names), "ecutwfc", "functional", "exx_fraction"
python make_inputs.py all --config my.cfg              # check the inputs are written

export CONFIG_FILE=my.cfg PW="mpirun -np 128 pw.x -nk 1" PP="mpirun -np 16 pp.x"
sbatch run_workflow.sh                                 # or ./run_workflow.sh
```

**Options:**

| how | effect |
|---|---|
| `FUNC=pbe\|pbe0\|hse`, `EXX=0.30`, `SPIN=triplet\|mixed` | overrides for one run |
| `DO_SOC=0` | skip the SOC correction |
| `python make_inputs.py es --gs-out 01_gs_relax.out --seed-site Bi` | Bi-centred seed instead of the default Ag-centred Jahn–Teller seed |

**Results:** `results/summary.txt` and figures. Analysis by hand:

```bash
python analyze_ste.py --soc-sr 00_prim_scf_sr.out --soc-fr 00_prim_scf_soc.out \
                      --temps 10 80 150 220 300 --exp my_pl.dat --exp-units nm
```

**Watch out:** the hybrid relaxation (02) is the expensive step. Pre-relaxing with `FUNC=pbe` first and `ecutfock` help (README Section 3.4).

---

### 4.2 `delta-scf-qe` — Quantum ESPRESSO, any material

Give it a structure file (POSCAR, CIF, pw.x input/output, or any ASE format) and pseudopotentials. It does the rest: primitive cell, band edges, supercell, seed and all inputs.

**You need:** a structure file; UPFs for each element in a folder (SR, plus FR for SOC). File names are recognised automatically: `Cs.upf`, `Cs_ONCV_PBE.upf`, `cs_pbe_v1.UPF`, …

```bash
mkdir run_MyMat && cd run_MyMat
cp ../delta-scf-qe/config_example.cfg my.cfg
#  edit: "structure_file", "pseudo_dir", "ecutwfc", "functional", "exx_fraction",
#        "soc" (none | correction | full), "seed_center" (e.g. "Ag"), "seed_neighbor_species" (e.g. "Br")
python ../delta-scf-qe/make_inputs.py info --config my.cfg     # formula, space group, pseudos, electrons, supercell

CONFIG_FILE=my.cfg PW="mpirun -np 128 pw.x -nk 1" sbatch ../delta-scf-qe/run_workflow.sh
```

**What `info` should show before you run:**

- the expected formula and space group;
- the right pseudopotential for each element (SR and FR);
- an even electron count;
- a supercell of a sensible size (step 00 is not done yet, so it is chosen by size only at this point).

**Choosing SOC:**

| `soc` | when |
|---|---|
| `"none"` | light elements only |
| `"correction"` | heavy elements; cheap; the default choice |
| `"full"` | to check whether SOC changes the STE itself (4–8× cost) |

**Worked example:** `delta-scf-qe/examples/Cs2AgBiBr6/` (`python ../../make_inputs.py all --config example.cfg`).

---

### 4.3 `delta-scf-cp2k` — CP2K, any material

Same interface as the QE project. It uses Gaussian basis sets with GTH potentials, and PBE0/HSE with ADMM, which makes hybrids for 100–300 atoms affordable.

**You need:** a structure file and the CP2K data folder (`BASIS_MOLOPT`, `GTH_POTENTIALS`, `BASIS_ADMM_UZH`, `t_c_g.dat`). Basis sets, potentials and ADMM bases are selected automatically for every element.

```bash
mkdir run_MyMat && cd run_MyMat
cp ../delta-scf-cp2k/config_example.cfg my.cfg
#  edit: "structure_file", "data_dir" (CP2K data folder), "cutoff", "functional", "exx_fraction", seed keys
python ../delta-scf-cp2k/make_inputs.py info --config my.cfg   # shows basis / potential / ADMM per element

export CP2K_DATA_DIR=/path/to/cp2k/data
CONFIG_FILE=my.cfg CP2K="mpirun -np 128 cp2k.psmp" sbatch ../delta-scf-cp2k/run_workflow.sh
```

**Options:**

| how | effect |
|---|---|
| `BANDS=0` | skip step 00; give `"k_vbm"`/`"k_cbm"` in the config if you know them |
| `PRIM_OUT=qe/00_prim_scf.out` | take the band edges from a QE run |
| `"soc": "shift"`, `"soc_shift_eV": -0.45` | SOC as a rigid shift (CP2K has no self-consistent SOC); the value can come from `delta-scf-qe` with `soc: "correction"` |
| `"mom_type": "IMOM"` | for the `mixed` exciton, if MOM collapses back to the ground state |

**Worked example:** `delta-scf-cp2k/examples/Cs2AgBiBr6/`.

---

### 4.4 `delta-scf-vasp` — VASP, any material

Same interface again. Each step is a directory (`00_prim/`, `01_gs/`, `02_es/`, …) with INCAR, KPOINTS, POSCAR and POTCAR.

**You need:** a structure file and your licensed PAW library (`potpaw_PBE`). The recommended POTCAR for every element (e.g. `Cs_sv`, `Bi_d`, `Pb_d`) is chosen and assembled automatically.

```bash
mkdir run_MyMat && cd run_MyMat
cp ../delta-scf-vasp/config_example.cfg my.cfg
#  edit: "structure_file", "potcar_dir", "functional" (hse | pbe0 | pbe), "exx_fraction",
#        "nbands_multiple" (= number of cores / NCORE), "extra_incar": {"NCORE": 8}, seed keys
python ../delta-scf-vasp/make_inputs.py info --config my.cfg   # POTCARs, ZVAL, ENCUT, NBANDS, supercell

CONFIG_FILE=my.cfg VASP_GAM="mpirun -np 128 vasp_gam" VASP_STD="mpirun -np 128 vasp_std" \
VASP_NCL="mpirun -np 128 vasp_ncl" sbatch ../delta-scf-vasp/run_workflow.sh
```

**Watch out:**

- **`nbands_multiple`.** VASP rounds NBANDS to a multiple of NPAR. For the fixed-occupation (`ISMEAR=-2`) runs this must not happen, so set `nbands_multiple` to NPAR (= cores / NCORE).
- **Time-outs.** An interrupted relaxation continues automatically from `CONTCAR`; just resubmit.
- **Regenerating.** Delete a step directory to regenerate it after changing the config.
- **Licence.** Never share directories that contain POTCAR files.

**Worked example:** `delta-scf-vasp/examples/Cs2AgBiBr6/` (written without POTCARs; `POTCAR.spec` lists what to assemble).

---

### 4.5 `Rb2HfCl6-delta-scf-qe` — Quantum ESPRESSO, Rb₂HfCl₆

A ready-made setup on top of `delta-scf-qe`:

- PBE0, rigid SOC correction;
- 72-atom 2×2×2 supercell;
- triplet exciton, with a Jahn–Teller seed on one [HfCl₆]²⁻ octahedron.

**You need:**

1. **The lattice constant.** The file uses an *estimate* (a = 10.20 Å). Put your XRD value into `Rb2HfCl6_conventional.vasp`, or run with `RELAX_LATTICE=1`.
2. Norm-conserving UPFs for Rb, Hf, Cl (SR + FR), e.g. PseudoDojo, in `Rb2HfCl6-delta-scf-qe/pseudo/`.

```bash
cd Rb2HfCl6-delta-scf-qe
mkdir pseudo && cp /path/to/{Rb,Hf,Cl}*.upf pseudo/
PW="mpirun -np 128 pw.x -nk 1" sbatch run.sh             # runs everything in ./run
RELAX_LATTICE=1 PW="..." sbatch run.sh                  # alternative: PBE lattice relaxation first
```

**Second seed** (Cl₂⁻-like hole); keep whichever gives the lower E_e(R_e):

```bash
mkdir run_cl && cp Rb2HfCl6.cfg Rb2HfCl6_conventional.vasp run_cl/
#  in run_cl/Rb2HfCl6.cfg: "seed_mode": "local_rattle", "seed_center": "Cl", "seed_neighbor_species": "Cl"
RUN_DIR=run_cl sbatch run.sh
```

**Results:** `run/results/summary.txt`. The README (Section 6) explains what a genuine STE should look like for this material.

---

## 5. Starting a new material

Use `delta-scf-qe`, `delta-scf-cp2k` or `delta-scf-vasp`:

1. **Structure.** Start from an experimental (or well-relaxed) structure: CIF or POSCAR. The conventional cell is fine; it is reduced to the primitive cell automatically.
2. **Config.** Copy `config_example.cfg` and set the structure file and pseudopotential location. Choose:
   - **functional:** a hybrid (PBE0 or HSE) for production; PBE for quick tests;
   - **SOC:** `correction` if heavy elements (Pb, Bi, Sb, Sn, I, Hf, …) form the band edges;
   - **seed:** `seed_center` = the atom that should host the hole or the distortion (e.g. Ag in Ag-based double perovskites; the B-site metal of an isolated [MX₆] unit), and `seed_neighbor_species` = its ligands (the halide).
3. **`info`.** Check the formula, electron count, pseudopotentials and supercell.
4. **Converge** the cutoff on a quick PBE run of the ground state, and check the gap of step 00.
5. **Tune `exx_fraction`.** Compare the step-00 gap (+ SOC correction) with experiment; a hybrid at that α is the production setting.
6. **Run** the driver, then **check localisation** (Section 6).
7. **Try at least two seeds** (e.g. `jt` on the metal, and `local_rattle` on a halide). Keep the lowest E_e(R_e).
8. **Robustness:** repeat one series with α ± 0.05, and, if affordable, one larger supercell.

---

## 6. Reading the results

`results/summary.txt` is written in the same format by every project:

| line | meaning | typical STE values (halides) |
|---|---|---|
| E_abs | vertical absorption | ≈ gap − exciton binding |
| E_em | vertical emission ≈ **PL peak** | well below E_abs |
| Stokes shift | E_abs − E_em = λ_e + λ_g | 0.5 – 1.5 eV |
| λ_e | self-trapping energy | 0.1 – 0.8 eV |
| λ_g | ground-state relaxation after emission | 0.2 – 1 eV |
| ΔQ | size of the distortion (mass-weighted) | 1 – 5 amu^½ Å |
| ħΩ_g, ħΩ_e | effective phonon energies | 5 – 30 meV |
| S_em | Huang–Rhys factor | 10 – 50 |
| PL peak / FWHM at each T | from the semiclassical line shape | FWHM 0.2 – 0.6 eV |
| most distorted coordination shells | where the exciton sits and how the bonds changed | one site with large bond changes |

**Figures:**

| file | shows |
|---|---|
| `fig_cc_diagram.png` | the two parabolas with absorption and emission arrows |
| `fig_pl_spectra.png` | PL spectra at each temperature, semiclassical and quantum models, wavelength on the top axis, experiment if given (`--exp file --exp-units nm`) |
| `fig_fwhm_vs_T.png` | line width versus temperature; compare with your measured FWHM(T) |

The data are also written as CSV: `pl_spectra.csv`, `fwhm_vs_T.csv`, `displacements.csv`, and the configuration-coordinate diagram as `cc_diagram.csv` (columns `Q_amu05A`, `Q_over_dQ`, `E_ground_eV`, `E_excited_eV`, `E_vertical_eV`; energies relative to E_g(R_g)) and `cc_points.csv` (the four ΔSCF energies 01–04 at Q = 0 and Q = ΔQ).

If λ_e ≤ 0, λ_g ≤ 0 or ΔQ ≈ 0 the exciton did **not** self-trap: the summary prints a warning, ħΩ and S are reported as n/a (null in `summary.json`), the PL band is only the Gaussian of `--sigma` at E_em, and the CC figure and `cc_diagram.csv` are not written (`cc_points.csv` still is). A negative λ usually means a relaxation (01 or 02) is not converged.

**Checklist: is it really a self-trapped exciton?**

1. λ_e and λ_g are clearly positive (> ~0.1 eV), and ΔQ is not tiny.
2. The distortion is concentrated on one or a few sites: the participation ratio is small, and one coordination shell dominates the list.
3. The hole and electron densities (cube / PARCHG files of step 05) are localised there.
4. The magnetisation is 2 μ_B for the triplet. In VASP, the summary also lists the occupations around the gap.
5. No warnings about unconverged SCF or relaxation at the bottom of `summary.txt`.

If check 1 fails, the exciton stayed delocalised. Try a hybrid / larger `exx_fraction`, another seed, and check that 02 started from the seeded geometry (its header says so).

---

## 7. Common problems

| problem | fix |
|---|---|
| `unknown key(s) in my.cfg` | typo in a key; the message lists the valid keys |
| `odd number of electrons` | wrong pseudopotential valence, or a non-stoichiometric structure |
| `the VBM/CBM does NOT fold onto Gamma` | let step 00 run (or give `k_vbm`/`k_cbm`) and use `"supercell": "auto"`, or raise `supercell_max_atoms` |
| λ ≈ 0 (no self-trapping) | hybrid functional, other seed, larger `seed_amplitude`; see the checklist above |
| SCF of 02 does not converge or collapses | smaller `mixing_beta_es` (QE), `IMOM` (CP2K), `triplet_method: "nupdown"` (VASP); start from the ground-state wavefunction |
| job hit the wall time | resubmit the driver; finished steps are skipped (each project's README explains the 02 restart) |
| results differ between codes | compare at the same functional and α, with converged cutoffs; ADMM (CP2K) and PAW vs NC (VASP vs QE) give differences of ~0.1 eV in absolute gaps, much less in λ and S |
| PL peak far from experiment | check SOC (`correction` vs `full`), `exx_fraction`, lattice constant; consider a defect or dopant origin of the band ([THEORY.md](THEORY.md), Section 12) |
