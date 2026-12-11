To reproduce the configuration coordinate diagram in your image for **Cs₂AgBiBr₆ (cesium silver bismuth bromide) using Quantum ESPRESSO**, you need to calculate the ground-state and excited-state potential energy surfaces at different atomic configurations.

The method is called the **configuration coordinate (CC) diagram method**, and it is commonly used to investigate:

- Self-trapped excitons (STE).
- Exciton relaxation and lattice distortion.
- Vertical absorption energy.
- Vertical emission energy.
- Stokes shift.
- Excited-state relaxation energy.
- Franck–Condon absorption and emission transitions.

For Cs₂AgBiBr₆, I recommend starting with a constrained-occupation ΔSCF approach, followed by structural relaxation and energy calculations along the configuration coordinate.

## **1. What we want to calculate**

Your reference image contains two important potential energy surfaces:


The essential configurations are:

| Configuration | Description                                              |
| ------------- | -------------------------------------------------------- |
| GS            | Ground-state equilibrium structure                       |
| FC            | Franck–Condon configuration immediately after excitation |
| FE            | Fully relaxed excited-state structure                    |
| STE           | Self-trapped exciton configuration                       |

We need two energy functions:

\\[ E\_{\mathrm{GS}}(Q) \\]

\\[ E\_{\mathrm{EX}}(Q) \\]

where \\(Q\\) describes the displacement between the ground-state and excited-state equilibrium structures.

The important quantities are:

\\[ E\_{\mathrm{abs}} = E\_{\mathrm{EX}}(Q\_{\mathrm{GS}}) - E\_{\mathrm{GS}}(Q\_{\mathrm{GS}}) \\]

\\[ E\_{\mathrm{em}} = E\_{\mathrm{EX}}(Q\_{\mathrm{EX}}) - E\_{\mathrm{GS}}(Q\_{\mathrm{EX}}) \\]

\\[ \Delta E\_{\mathrm{Stokes}} = E\_{\mathrm{abs}}-E\_{\mathrm{em}} \\]

We will calculate these directly from Quantum ESPRESSO total energies.

## **2. Important consideration for Cs₂AgBiBr₆**

There is a particularly relevant published study:

**Direct, Indirect, and Self-Trapped Excitons in Cs₂AgBiBr₆**, *The Journal of Physical Chemistry Letters*.

The authors investigated direct excitons, indirect excitons, and singlet/triplet self-trapped excitons. Their configuration coordinate diagram was constructed using TD-PBE0(28%) calculations in a polymorphous cubic supercell.&#x20;

[image](https://www.google.com/s2/favicons?domain=https://pubs.acs.org\&sz=32)

American Chemical Society Publications+1



This distinction matters:

- Ordinary PBE structural relaxation is useful for finding the ground-state geometry.
- Constrained ΔSCF can provide an approximate excited-state potential energy surface.
- A proper singlet/triplet exciton comparison requires appropriate excited-state electronic-state treatment.
- Plain ground-state DFT band-gap calculations cannot produce the complete exciton configuration coordinate diagram.

**My recommended approach:** use Quantum ESPRESSO for structural optimization and constrained excited-state calculations, then use Python for the configuration coordinate diagram. Treat the ΔSCF results as an approximation to the published TD-DFT results, not an exact reproduction.

## **3. Project structure**

I suggest organizing the calculation as follows:

```
Cs2AgBiBr6_STE/
│
├── pseudopotentials/
│   ├── Cs.upf
│   ├── Ag.upf
│   ├── Bi.upf
│   └── Br.upf
│
├── structures/
│   ├── Cs2AgBiBr6.cif
│   ├── GS_relaxed.cif
│   └── STE_relaxed.cif
│
├── 01_ground_state/
│   ├── gs_relax.in
│   └── gs_scf.in
│
├── 02_excited_state/
│   ├── excited_relax.in
│   └── excited_scf.in
│
├── 03_configuration_coordinate/
│   ├── generate_paths.py
│   ├── generate_inputs.py
│   └── energies.csv
│
├── 04_postprocessing/
│   └── plot_cc_diagram.py
│
└── results/
    ├── GS/
    ├── STE/
    └── CC/
```

## **4. Ground-state calculation with Quantum ESPRESSO**

First, relax the pristine Cs₂AgBiBr₆ structure.

I recommend:

- Exchange-correlation: PBE or PBEsol.
- Pseudopotentials: consistent PBE-compatible scalar-relativistic potentials initially.
- Plane-wave cutoff: converge using your chosen UPF files.
- Supercell: start with a 2 × 2 × 2 primitive-cell supercell for STE localization.
- k-points: Γ-point for the large supercell, after checking convergence against a denser mesh where practical.

For Bi and Ag, pay particular attention to relativistic effects. Spin-orbit coupling (SOC) can significantly affect the electronic states and optical transitions. I would first establish a stable structural workflow without SOC, then perform SOC calculations for electronic and excited-state validation.

### **File 1:&#x20;**`gs_relax.in`

This is a template. The cell vectors and atomic positions must be replaced with those from your CIF-derived structure.

```

&CONTROL
    calculation = 'relax'
    prefix = 'cs2agbibr6_gs'
    pseudo_dir = '../pseudopotentials/'
    outdir = './tmp/'
    tprnfor = .true.
    tstress = .true.
    forc_conv_thr = 1.0d-4
/

&SYSTEM
    ibrav = 0
    nat = 10
    ntyp = 4

    ecutwfc = 80
    ecutrho = 640

    occupations = 'fixed'
    input_dft = 'PBE'
/

&ELECTRONS
    conv_thr = 1.0d-9
    electron_maxstep = 200
    mixing_beta = 0.3
/

&IONS
    ion_dynamics = 'bfgs'
/

ATOMIC_SPECIES
Cs  132.905  Cs.upf
Ag  107.868  Ag.upf
Bi  208.980  Bi.upf
Br   79.904  Br.upf

CELL_PARAMETERS angstrom
...

ATOMIC_POSITIONS crystal
...

K_POINTS automatic
4 4 4 0 0 0

```

The example uses `nat=10` for a primitive-cell-sized structure. Change it to the actual atom count of your structure.

After relaxation, perform a converged SCF calculation on the relaxed structure.

### **File 2:&#x20;**`gs_scf.in`

Use the same cell and atomic coordinates from the relaxed calculation.

```

&CONTROL
    calculation = 'scf'
    prefix = 'cs2agbibr6_gs'
    pseudo_dir = '../pseudopotentials/'
    outdir = './tmp/'
    tprnfor = .true.
/

&SYSTEM
    ibrav = 0
    nat = 10
    ntyp = 4

    ecutwfc = 80
    ecutrho = 640

    occupations = 'fixed'
    nbnd = 120
    input_dft = 'PBE'
/

&ELECTRONS
    conv_thr = 1.0d-10
    mixing_beta = 0.3
/

ATOMIC_SPECIES
Cs  132.905  Cs.upf
Ag  107.868  Ag.upf
Bi  208.980  Bi.upf
Br   79.904  Br.upf

CELL_PARAMETERS angstrom
...

ATOMIC_POSITIONS crystal
...

K_POINTS automatic
4 4 4 0 0 0

```

The cutoffs, number of bands, and k-point mesh above are starting values, not validated settings. In particular, determine the actual number of occupied bands from your pseudopotentials and electron count.

## **5. Excited-state calculation using ΔSCF**

This is the most important part.

For an STE, you need an excited electron and a corresponding hole.

Conceptually:

\\[ \mathrm{VBM} \rightarrow \mathrm{CBM} \\]

You promote one electron from a valence-band state into a conduction-band state while keeping the total electron number unchanged.

First, determine the relevant band indices from the ground-state calculation.

You can use:

- `pw.x` for SCF/NSCF.
- `projwfc.x` for orbital projections.
- `bands.x` for band structure.
- `pp.x` for charge-density visualization.

### **Important QE limitation**

QE's `occupations='from_input'` reads a manually supplied occupation matrix through the `OCCUPATIONS` card. It requires a single k-point and an explicitly specified `nbnd`.&#x20;

[image](https://www.google.com/s2/favicons?domain=https://www.quantum-espresso.org\&sz=32)

Quantum Espresso+1



This means the simplest implementation below is a Γ-point, spin-polarized, constrained-occupation approximation.

For a large supercell, this is useful for testing localization. However, it does not automatically guarantee that the electron and hole form a bound exciton. You must check their charge-density distributions.

### **File 3:&#x20;**`excited_relax.in`

The following is the template for a fixed-occupation excited-state relaxation.

```

&CONTROL
    calculation = 'relax'
    prefix = 'cs2agbibr6_ste'
    pseudo_dir = '../pseudopotentials/'
    outdir = './tmp/'
    tprnfor = .true.
    tstress = .true.
    forc_conv_thr = 1.0d-4
/

&SYSTEM
    ibrav = 0
    nat = 80
    ntyp = 4

    ecutwfc = 80
    ecutrho = 640

    nspin = 2
    nbnd = 450
    occupations = 'from_input'

    nosym = .true.
    noinv = .true.

    input_dft = 'PBE'
/

&ELECTRONS
    conv_thr = 1.0d-9
    electron_maxstep = 300
    mixing_beta = 0.2
    startingwfc = 'atomic+random'
/

&IONS
    ion_dynamics = 'bfgs'
/

ATOMIC_SPECIES
Cs  132.905  Cs.upf
Ag  107.868  Ag.upf
Bi  208.980  Bi.upf
Br   79.904  Br.upf

CELL_PARAMETERS angstrom
...

ATOMIC_POSITIONS crystal
...

K_POINTS gamma

OCCUPATIONS
... spin-up occupations ...
... spin-down occupations ...

```

**Do not copy the example&#x20;**`nbnd=450`**&#x20;blindly.** Set it according to your supercell and pseudopotential valence configuration.

For a one-electron promotion in a collinear calculation, the occupation vectors should have:

- One occupied valence state reduced from 1 to 0 in the chosen spin channel.
- One empty conduction state increased from 0 to 1 in the same spin channel.
- The other spin channel unchanged.

This conserves the total electron number and spin population.

There is an important practical issue: band indices and wavefunction character can change during relaxation. You must monitor the orbital character and localization throughout the calculation. Fixed band indices alone do not guarantee that the same physical exciton is maintained.

For the singlet STE reported in the paper, this simple spin-polarized determinant is not a rigorous singlet treatment. A more advanced excited-state method, such as TDDFT, is needed for quantitative singlet/triplet comparisons.

## **6. Generate the configuration coordinate structures**

Once you have two relaxed structures:

- `GS_relaxed.cif`: ground-state equilibrium.
- `STE_relaxed.cif`: excited-state equilibrium.

Generate a series of intermediate structures by linearly interpolating atomic positions.

For example, use 11 configurations:

\\[ R(\lambda)=R\_{\mathrm{GS}}+ \lambda(R\_{\mathrm{STE}}-R\_{\mathrm{GS}}) \\]

where:

\\[ \lambda=0,0.1,0.2,\ldots,1.0 \\]

At every configuration, calculate two energies:

1. Ground-state energy using normal ground-state occupations.
2. Excited-state energy using constrained excited-state occupations.

This gives you both potential energy surfaces along the same structural path.

### **File 4:&#x20;**`generate_paths.py`

Install the dependencies:

```
pip install ase numpy
```

```
import numpy as npfrom ase.io import read, writefrom pathlib import PathGS_FILE = "GS_relaxed.cif"STE_FILE = "STE_relaxed.cif"N_IMAGES = 11OUTPUT = Path("CC_structures")OUTPUT.mkdir(exist_ok=True)gs = read(GS_FILE)ste = read(STE_FILE)assert len(gs) == len(ste)assert gs.get_chemical_symbols() == ste.get_chemical_symbols()# Both structures must have identical cells.if not np.allclose(gs.cell.array, ste.cell.array, atol=1e-5):    raise ValueError("GS and STE cells differ. Align and standardize them first.")cell = gs.cellpbc = gs.pbc# Use minimum-image displacements.delta = ste.positions - gs.positionsdelta = cell.cartesian_positions(    cell.scaled_positions(delta)) if False else delta# Convert displacement to fractional coordinates,# wrap into the nearest periodic image, then return to Cartesian.fractional_delta = delta @ np.linalg.inv(cell.array)fractional_delta -= np.round(fractional_delta)delta = fractional_delta @ cell.array
```

Note: this interpolation assumes that the two structures have the same atom ordering, lattice vectors, and periodic representation. If you have different cells, standardize them before interpolation. The structures should also represent the same crystallographic supercell.

### **Calculate the mass-weighted coordinate**

The configuration coordinate is:

\\[ Q=\sqrt{\sum_i m_i \left|\mathbf R_i-\mathbf R_i^{GS}\right|^2} \\]

where \\(m_i\\) is the atomic mass.

Its units are:

\\[ [Q]=\sqrt{\mathrm{amu}}\cdot\mathrm{\AA} \\]

This allows you to represent the structural displacement with one coordinate rather than plotting the displacement of every atom separately.

## **7. Energy calculations along the configuration coordinate**

For every generated image, run two independent calculations.

**Ground-state energy surface**

1. Load `image_00.cif`.
2. Run ground-state SCF.
3. Save the total energy.
4. Repeat for all 11 images.

**Excited-state energy surface**

1. Load the same `image_00.cif`.
2. Run constrained-occupation SCF.
3. Save the excited-state total energy.
4. Repeat for all 11 images.

The key is that both calculations must use exactly the same atomic configuration at each image.

Use consistent:

- Pseudopotentials.
- Plane-wave cutoffs.
- k-point sampling.
- Exchange-correlation functional.
- Supercell.
- Numerical convergence thresholds.

For the excited-state calculations, maintain the intended electron-hole state and verify that it remains localized.

### **Example&#x20;**`energies.csv`

After running the calculations, collect the total energies in this format:

```

image,lambda,GS_energy_Ry,EX_energy_Ry
0,0.0,-1000.0000,-999.8500
1,0.1,-999.9900,-999.8550
2,0.2,-999.9600,-999.8700
3,0.3,-999.9100,-999.8950
4,0.4,-999.8500,-999.9300
5,0.5,-999.7800,-999.9700
6,0.6,-999.7000,-1000.0000
7,0.7,-999.6100,-1000.0200
8,0.8,-999.5200,-1000.0300
9,0.9,-999.4200,-1000.0250
10,1.0,-999.3200,-1000.0100

```

These numbers are illustrative only, not calculated Cs₂AgBiBr₆ results.

## **8. Python post-processing: configuration coordinate diagram**

The following script:

1. Reads the ground-state and excited-state energies.
2. Converts Ry to eV.
3. Calculates the mass-weighted coordinate.
4. Sets the ground-state minimum to zero.
5. Calculates absorption energy.
6. Calculates emission energy.
7. Calculates Stokes shift.
8. Fits parabolas to the two energy surfaces.
9. Produces a configuration coordinate diagram.

### **File 5:&#x20;**`plot_cc_diagram.py`

```
import numpy as npimport pandas as pdimport matplotlib.pyplot as pltfrom ase.io import readRY_TO_EV = 13.605693122994# ------------------------------------------------# 1. Load energy data# ------------------------------------------------data = pd.read_csv("energies.csv")gs_energy = data["GS_energy_Ry"].to_numpy() * RY_TO_EVex_energy = data["EX_energy_Ry"].to_numpy() * RY_TO_EVn = len(data)# ------------------------------------------------# 2. Calculate mass-weighted coordinate# ------------------------------------------------gs = read("GS_relaxed.cif")ste = read("STE_relaxed.cif")assert len(gs) == len(ste)cell = gs.cell.arraydelta = ste.positions - gs.positions# Minimum-image displacementfractional = delta @ np.linalg.inv(cell)fractional -= np.round(fractional)
```

Install:

```
pip install numpy pandas matplotlib ase
```

Run:

```
python plot_cc_diagram.py
```

**Important:** The script assumes that image 0 is the GS equilibrium geometry and image 10 is the excited-state equilibrium geometry. It also assumes the images are equally spaced along a single linear interpolation. For production calculations, calculate the actual minimum of each energy surface rather than assuming that the endpoint energies are exact minima.

## **9. Important: reproduce all curves in your reference image**

The image contains more than a ground-state and an STE curve. It distinguishes:

| Curve    | Physical meaning                 |
| -------- | -------------------------------- |
| GS       | Ground state                     |
| FC Dir   | Direct free-carrier excitation   |
| FC Indir | Indirect free-carrier excitation |
| FE Dir   | Direct free exciton              |
| FE Indir | Indirect free exciton            |
| STE S    | Singlet self-trapped exciton     |
| STE T    | Triplet self-trapped exciton     |

To reproduce all these curves, you need to calculate different electronic excited states, not simply repeat one ΔSCF calculation.

The published study used TD-PBE0(28%) for this purpose.&#x20;

[image](https://www.google.com/s2/favicons?domain=https://pubs.acs.org\&sz=32)

American Chemical Society Publications+1



I recommend implementing the calculations in three stages:

Stage 1

**Ground-state and STE**

- Ground-state relaxation.
- Excited-state relaxation using constrained occupations.
- Calculate absorption, emission, and Stokes shift.

  Stage 2

  **Exciton characterization**
- Electron and hole charge-density analysis.
- Direct and indirect excitation calculations.
- Exciton localization and binding-energy analysis.

  Stage 3

  **Complete configuration coordinate diagram**
- Singlet and triplet STE.
- Direct and indirect free excitons.
- Free-carrier energy surfaces.
- Parabolic fitting and transition analysis.

One correction for the post-processing script: the vertical absorption energy should always be calculated relative to the energy of the GS at the GS geometry, even if numerical sampling makes another image appear slightly lower.

Use:

```
E_reference = gs_energy[0]gs_relative = gs_energy - E_referenceex_relative = ex_energy - E_referenceE_abs = ex_energy[0] - gs_energy[0]E_em = ex_energy[-1] - gs_energy[-1]stokes_shift = E_abs - E_em
```

Also, check that the relaxed endpoints really are the minima before interpreting the fitted parabolas.

## **10. My recommendation for your Cs₂AgBiBr₆ research**

I would not immediately attempt the complete seven-curve diagram. First establish a reliable STE calculation.

There are three important technical decisions:

1. **Supercell:** use a sufficiently large supercell to avoid artificial interaction between periodic images of the self-trapped exciton.
2. **SOC:** Bi and Ag require particular attention to spin-orbit coupling, especially when comparing excited-state energies.
3. **Excited-state method:** validate the constrained ΔSCF approach against an appropriate TDDFT or other excited-state calculation before treating the resulting emission energy as quantitatively reliable.

The QE input documentation is available here: [Quantum ESPRESSO pw.x input reference](https://www.quantum-espresso.org/Doc/INPUT_PW.html?utm_source=chatgpt.com).

## **11. Three questions to finalize the actual implementation**

I need three details before preparing production-ready QE input-generation scripts for your structure.

**1. What structure do you have?**

Primitive-cell CIF

Conventional-cell CIF

Already have a supercell CIF

**2. Which excited-state method do you want?**

Constrained ΔSCF using QE

TDDFT / hybrid functional approach

Both, with comparison

**3. What is your immediate target?**

Only STE configuration coordinate diagram

Complete diagram (FC, FE, STE, direct and indirect)

STE diagram and photoluminescence spectrum

Submit choices

If you upload your Cs₂AgBiBr₆ CIF, I can also adapt the input files to its actual lattice vectors, atomic positions, and supercell rather than leaving structural placeholders.