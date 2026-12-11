#!/usr/bin/env python3
"""
make_inputs.py -- CP2K inputs for a Delta-SCF exciton / self-trapped exciton (STE)
/ photoluminescence study of any closed-shell semiconductor or insulator, from a
structure file and the CP2K basis-set / GTH-potential libraries.

Steps (see README.md):
  info       structure, symmetry, basis/potential/ADMM choice per element, electron
             count, supercell that will be used -- writes nothing
  prim       00_prim_bands.inp     primitive cell, k-points, band energies on the full
                                   mesh (BAND_STRUCTURE) -> gap and band-edge k-points
  gs         01_gs_geo.inp         supercell ground state, GEO_OPT  -> E_g(R_g), R_g
  es         02_es_geo.inp         Delta-SCF exciton, GEO_OPT       -> E_e(R_e), R_e
             03_es_at_gs.inp       Delta-SCF exciton at R_g         -> E_e(R_g)
  gs-at-es   04_gs_at_es.inp       ground state at R_e              -> E_g(R_e)
             05_es_cubes.inp       hole / electron orbitals + spin density at R_e
  all        prim + gs + es templates

Band edges for the supercell choice (step gs / info), one of:
  --bands prim_bands.bs            CP2K band file from step 00
  --prim-out 00_prim_scf.out       a pw.x output (e.g. from ../delta-scf-qe)
  config "k_vbm" / "k_cbm"         reduced coordinates you know (e.g. from literature)

Settings: CONFIG below (defaults) < --config file < command-line options.
"""
import argparse
import itertools
import json
import math
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cryst     # noqa: E402
import cp2k_io   # noqa: E402
import structio  # noqa: E402
from cp2k_io import Section  # noqa: E402

# =============================================================================
# CONFIG -- defaults (override with a config file, see config_example.cfg)
# =============================================================================
CONFIG = dict(
    # ---- structure ----------------------------------------------------------
    structure_file=None,
    structure_format="auto",
    primitive=True,
    symprec=1e-3,

    # ---- basis sets / pseudopotentials ----------------------------------------
    data_dir=os.environ.get("CP2K_DATA_DIR", "./data"),  # where the library files are
    basis_files=["BASIS_MOLOPT", "BASIS_MOLOPT_UZH"],
    potential_file="GTH_POTENTIALS",
    admm_basis_file="BASIS_ADMM_UZH",
    potential_prefix="GTH-PBE",
    basis_preference=["DZVP-MOLOPT-SR-GTH", "DZVP-MOLOPT-PBE-GTH", "DZVP-MOLOPT-GTH",
                      "TZVP-MOLOPT-GTH", "TZVP-MOLOPT-PBE-GTH"],
    admm_preference=["admm-dzp", "admm-dz", "cpFIT3", "cFIT3", "FIT3"],
    basis={},                 # explicit per element, e.g. {"Cs": "DZVP-MOLOPT-SR-GTH-q9"}
    potential={},             # e.g. {"Cs": "GTH-PBE-q9"}
    admm_basis={},            # e.g. {"Cs": "admm-dzp-q9"}
    zval={},                  # only needed if the potential file is not available
    masses={},
    cutoff=500.0,             # Ry, MGRID CUTOFF -- CONVERGE
    rel_cutoff=60.0,
    ngrids=5,
    eps_default=1.0e-12,

    # ---- exchange-correlation ---------------------------------------------------
    functional="pbe0",        # pbe | pbe0 (truncated Coulomb + LR correction) | hse
    exx_fraction=0.25,
    hse_omega=0.11,           # bohr^-1 (CP2K HSE06 convention)
    hf_cutoff_radius=None,    # A; None -> min(6, half the smallest supercell width - 0.1)
    eps_schwarz=1.0e-6,
    max_memory=2000,          # MB per MPI rank for the HF integrals
    t_c_g_data="t_c_g.dat",   # truncated-Coulomb table (CP2K data dir); None for new CP2K
    use_admm=True,            # auxiliary density matrix method (strongly recommended)
    prim_functional="pbe",

    # ---- spin-orbit coupling ------------------------------------------------------
    soc="none",               # none | shift  (CP2K has no self-consistent SOC in GS DFT)
    soc_shift_eV=0.0,         # rigid shift added to E_abs/E_em/E_ZPL when soc = "shift"

    # ---- exciton ----------------------------------------------------------------------
    exciton_spin="triplet",   # triplet (UKS, MULTIPLICITY 3, OT) | mixed (UKS + MOM, diag.)
    mom_type="MOM",           # MOM | IMOM (initial maximum overlap: more robust for STEs)
    added_mos=10,

    # ---- SCF ------------------------------------------------------------------------
    eps_scf=1.0e-7,
    max_scf=50,
    outer_max_scf=20,
    diag_max_scf=300,
    mixing_alpha=0.2,
    restart_from_gs=True,     # 02/03/04 start from gs-RESTART.wfn

    # ---- geometry optimisation --------------------------------------------------------
    optimizer="BFGS",         # BFGS | LBFGS (large cells) | CG
    max_force=3.0e-4,         # Hartree/bohr (~0.015 eV/A)
    max_iter=300,

    # ---- supercell ----------------------------------------------------------------------
    supercell="auto",
    supercell_min_length=12.0,
    supercell_max_atoms=300,
    supercell_max_mult=6,
    k_vbm=None,               # e.g. [[0.5, 0, 0.5]] reduced coords of the primitive cell
    k_cbm=None,

    # ---- seed ---------------------------------------------------------------------------
    seed_mode="local_rattle",  # none | local_rattle | breathing | jt
    seed_center=None,
    seed_neighbor_species=None,
    seed_shell_tol=0.15,
    seed_amplitude=0.08,
    seed_axial=0.15,
    seed_equatorial=-0.05,
    seed_axis=(0.0, 0.0, 1.0),
    noise=0.01,
    rng_seed=7,

    # ---- primitive-cell band edges (step 00) -------------------------------------------
    prim_kpts=None,
    prim_kspacing=0.20,

    # ---- raw CP2K text appended inside sections (advanced) ----------------------------------
    print_level="MEDIUM",
    extra_dft="",             # e.g. "&POISSON\n  PERIODIC XYZ\n&END POISSON"
    extra_force_eval="",
)

PROJECT = {"prim": "prim", "gs": "gs", "es": "es", "es_gs": "es_at_gs", "gs_es": "gs_at_es",
           "cubes": "es_cubes"}
FILES = {"prim": "00_prim_bands.inp", "gs": "01_gs_geo.inp", "es": "02_es_geo.inp",
         "es_gs": "03_es_at_gs.inp", "gs_es": "04_gs_at_es.inp", "cubes": "05_es_cubes.inp"}


# =============================================================================
# config and structure
# =============================================================================
def load_config(path, base):
    import ast
    with open(path) as fh:
        try:
            user = ast.literal_eval(fh.read())
        except (ValueError, SyntaxError) as exc:
            raise SystemExit("cannot parse config file %s: %s" % (path, exc))
    if not isinstance(user, dict):
        raise SystemExit("config file %s must contain one dict { ... }" % path)
    bad = sorted(k for k in user if k not in base)
    if bad:
        raise SystemExit("unknown key(s) in %s: %s\nvalid keys: %s"
                         % (path, ", ".join(bad), ", ".join(sorted(base))))
    cfg = dict(base)
    for k, v in user.items():
        d = base[k]
        if isinstance(d, tuple) and v is not None:
            v = tuple(v)
        elif isinstance(d, float) and isinstance(v, int) and not isinstance(v, bool):
            v = float(v)
        cfg[k] = v
    return cfg


def validate(cfg):
    if cfg["soc"] not in ("none", "shift"):
        raise SystemExit("soc must be 'none' or 'shift' for CP2K (no self-consistent SOC); "
                         "use ../delta-scf-qe with soc='full' for noncollinear SOC")
    if cfg["exciton_spin"] not in ("triplet", "mixed"):
        raise SystemExit("exciton_spin must be 'triplet' or 'mixed'")
    if cfg["functional"] not in ("pbe", "pbe0", "hse"):
        raise SystemExit("functional must be pbe, pbe0 or hse")


def load_primitive(cfg):
    if not cfg["structure_file"]:
        raise SystemExit("set structure_file in the config (or --structure)")
    st = structio.read_structure(cfg["structure_file"], cfg["structure_format"])
    sg = None
    if cfg["primitive"]:
        st2, sg = structio.to_primitive(st, cfg["symprec"])
        if st2.nat != st.nat:
            print("  reduced %d-atom cell to the %d-atom primitive cell" % (st.nat, st2.nat))
        st = st2
    return st, sg


def electrons(kinds, st):
    ne = sum(kinds[s]["zval"] for s in st.species)
    if ne % 2:
        raise SystemExit("odd number of electrons (%d): closed-shell ground state impossible" % ne)
    return ne


# =============================================================================
# band edges and supercell
# =============================================================================
def auto_kmesh(st, spacing):
    out = []
    for h in st.widths():
        n = max(2, int(math.ceil(2 * math.pi / h / spacing)))
        out.append(n + (n % 2))
    return out


def mesh_points(n):
    return [[i / n[0], j / n[1], k / n[2]] for i in range(n[0]) for j in range(n[1])
            for k in range(n[2])]


def get_edges(cfg, a, kinds, prim):
    if a.bands:
        req = None
        meta = os.path.join(os.path.dirname(a.bands) or ".", "00_prim_kpoints.json")
        if os.path.exists(meta):
            with open(meta) as fh:
                req = json.load(fh)["kpoints"]
        nocc = electrons(kinds, prim) // 2
        ed = cp2k_io.band_edges_from_bs(cp2k_io.parse_band_structure(a.bands, req), nocc)
        if ed is None:
            raise SystemExit("no bands above band %d in %s (increase added_mos)" % (nocc, a.bands))
        return ed, "CP2K band file %s" % a.bands
    if a.prim_out:
        res = cryst.parse_pw_output(a.prim_out)
        ne = int(round(res["nelec"]))
        nocc = ne if res["noncolin"] else ne // 2
        ed = cryst.band_edges(res, nocc)
        if ed is None:
            raise SystemExit("no eigenvalues in %s" % a.prim_out)
        if res["structure"] is not None and abs(res["structure"].volume() - prim.volume()) > 1e-2 * prim.volume():
            print("  [WARNING] the cell of %s differs from the structure used here; the "
                  "k-points refer to that cell" % a.prim_out)
        return ed, "pw.x output %s" % a.prim_out
    if cfg["k_vbm"] and cfg["k_cbm"]:
        return {"k_vbm": [list(k) for k in cfg["k_vbm"]], "k_cbm": [list(k) for k in cfg["k_cbm"]],
                "gap": None, "direct_gap": None}, "config k_vbm/k_cbm"
    return None, None


def choose_supercell(prim, cfg, edges, verbose=True):
    sc = cfg["supercell"]

    def info(M):
        w = cryst.Structure(cryst.matmul([[float(x) for x in r] for r in M], prim.cell), [], []).widths()
        fv = fc = None
        if edges:
            fv = any(cryst.folds_to_gamma(M, k) for k in edges["k_vbm"])
            fc = any(cryst.folds_to_gamma(M, k) for k in edges["k_cbm"])
        return prim.nat * int(round(abs(cryst.det3(M)))), min(w), fv, fc

    if sc != "auto":
        M = ([[sc[0], 0, 0], [0, sc[1], 0], [0, 0, sc[2]]]
             if not isinstance(sc[0], (list, tuple)) else [list(r) for r in sc])
        nat, wmin, fv, fc = info(M)
        if verbose:
            print("  supercell %s: %d atoms, min width %.2f A" % (M, nat, wmin))
            if edges and not (fv and fc):
                bad = [x for x, f in (("VBM", fv), ("CBM", fc)) if not f]
                print("  [WARNING] the %s %s NOT fold onto Gamma of this supercell"
                      % (" and ".join(bad), "do" if len(bad) > 1 else "does"))
        return M
    best = None
    for n in itertools.product(range(1, cfg["supercell_max_mult"] + 1), repeat=3):
        nat = prim.nat * n[0] * n[1] * n[2]
        if nat > cfg["supercell_max_atoms"]:
            continue
        M = [[n[0], 0, 0], [0, n[1], 0], [0, 0, n[2]]]
        _, wmin, fv, fc = info(M)
        fold = (fv and fc) if edges else True
        key = (not fold, wmin < cfg["supercell_min_length"], nat, -wmin)
        if best is None or key < best[0]:
            best = (key, n, nat, wmin, fold)
    if best is None:
        raise SystemExit("no supercell with <= %d atoms" % cfg["supercell_max_atoms"])
    _, n, nat, wmin, fold = best
    if verbose:
        print("  auto supercell: %dx%dx%d primitive cells, %d atoms, min width %.2f A"
              % (n[0], n[1], n[2], nat, wmin))
        if not edges:
            print("  [note] chosen by size only -- give --bands, --prim-out or k_vbm/k_cbm so "
                  "that the band edges fold onto Gamma")
        elif not fold:
            print("  [WARNING] no diagonal supercell within the limits folds both band edges "
                  "onto Gamma; raise supercell_max_atoms or give a supercell matrix")
    return [[n[0], 0, 0], [0, n[1], 0], [0, 0, n[2]]]


# =============================================================================
# seed
# =============================================================================
def pick_center(st, cfg):
    c = cfg["seed_center"]
    cart = st.cart()
    if isinstance(c, int) and not isinstance(c, bool):
        if not 1 <= c <= st.nat:
            raise SystemExit("seed_center index %d out of range 1..%d" % (c, st.nat))
        return c - 1
    centre = [0.5 * sum(st.cell[i][k] for i in range(3)) for k in range(3)]
    cands = [i for i, s in enumerate(st.species) if c is None or s == c]
    if not cands:
        raise SystemExit("seed_center species %s not in the structure" % c)
    return min(cands, key=lambda i: cryst.norm([cart[i][k] - centre[k] for k in range(3)]))


def apply_seed(st, cfg):
    st = st.copy()
    rng = random.Random(cfg["rng_seed"])
    cart = st.cart()
    mode = cfg["seed_mode"]
    info = "no local seed"
    if mode != "none":
        c = pick_center(st, cfg)
        js = [j for j in range(st.nat) if j != c and (cfg["seed_neighbor_species"] is None
                                                      or st.species[j] == cfg["seed_neighbor_species"])]
        nb = [(cryst.norm(st.min_image(c, j)), j, st.min_image(c, j)) for j in js]
        dnn = min(d for d, _, _ in nb)
        shell = sorted(t for t in nb if t[0] <= dnn * (1 + cfg["seed_shell_tol"]))
        if mode == "breathing":
            for d, j, v in shell:
                for k in range(3):
                    cart[j][k] += cfg["seed_amplitude"] * v[k] / d
        elif mode == "jt":
            ax = [x / cryst.norm(cfg["seed_axis"]) for x in cfg["seed_axis"]]
            axial = {t[1] for t in sorted(shell, key=lambda t: -abs(cryst.dot(t[2], ax)) / t[0])[:2]}
            for d, j, v in shell:
                amp = cfg["seed_axial"] if j in axial else cfg["seed_equatorial"]
                for k in range(3):
                    cart[j][k] += amp * v[k] / d
        elif mode == "local_rattle":
            for j in [c] + [t[1] for t in shell]:
                u = [rng.gauss(0, 1) for _ in range(3)]
                nu = cryst.norm(u)
                for k in range(3):
                    cart[j][k] += cfg["seed_amplitude"] * u[k] / nu
        else:
            raise SystemExit("seed_mode must be none | local_rattle | breathing | jt")
        info = ("seed %s on %s #%d (1-based) and %d neighbours within %.2f A"
                % (mode, st.species[c], c + 1, len(shell), dnn * (1 + cfg["seed_shell_tol"])))
    if cfg["noise"] > 0:
        for i in range(st.nat):
            for k in range(3):
                cart[i][k] += rng.uniform(-cfg["noise"], cfg["noise"])
        info += "; random rattle +-%.3f A (rng_seed %d)" % (cfg["noise"], cfg["rng_seed"])
    st.set_cart(cart)
    return st.wrap(), info


# =============================================================================
# CP2K sections
# =============================================================================
def hf_radius(cfg, st):
    if cfg["hf_cutoff_radius"]:
        return float(cfg["hf_cutoff_radius"])
    return round(min(6.0, 0.5 * min(st.widths()) - 0.1), 2)


def xc_section(cfg, st, functional):
    f = functional
    if f == "pbe":
        return Section("XC", [Section("XC_FUNCTIONAL", param="PBE")])
    a = float(cfg["exx_fraction"])
    screening = Section("SCREENING", [("EPS_SCHWARZ", cfg["eps_schwarz"]),
                                      ("SCREEN_ON_INITIAL_P", False)])
    memory = Section("MEMORY", [("MAX_MEMORY", int(cfg["max_memory"])),
                                ("EPS_STORAGE_SCALING", 0.1)])
    if f == "pbe0":
        R = hf_radius(cfg, st)
        xcf = Section("XC_FUNCTIONAL", [
            Section("PBE", [("SCALE_X", 1.0 - a), ("SCALE_C", 1.0)]),
            Section("PBE_HOLE_T_C_LR", [("CUTOFF_RADIUS", R), ("SCALE_X", a)])])
        ip = Section("INTERACTION_POTENTIAL", [("POTENTIAL_TYPE", "TRUNCATED"),
                                               ("CUTOFF_RADIUS", R),
                                               ("T_C_G_DATA", cfg["t_c_g_data"])])
    else:  # hse
        w = float(cfg["hse_omega"])
        xcf = Section("XC_FUNCTIONAL", [
            Section("PBE", [("SCALE_X", 0.0), ("SCALE_C", 1.0)]),
            Section("XWPBE", [("SCALE_X", -a), ("SCALE_X0", 1.0), ("OMEGA", w)])])
        ip = Section("INTERACTION_POTENTIAL", [("POTENTIAL_TYPE", "SHORTRANGE"), ("OMEGA", w)])
    hf = Section("HF", [("FRACTION", a), screening, ip, memory])
    return Section("XC", [xcf, hf])


def scf_section(cfg, method, guess, mom=None, kp=False):
    s = Section("SCF", [("SCF_GUESS", guess), ("EPS_SCF", cfg["eps_scf"])])
    if method == "ot":
        s.add(("MAX_SCF", cfg["max_scf"]),
              Section("OT", [("MINIMIZER", "DIIS"), ("PRECONDITIONER", "FULL_SINGLE_INVERSE")]),
              Section("OUTER_SCF", [("MAX_SCF", cfg["outer_max_scf"]), ("EPS_SCF", cfg["eps_scf"])]))
    else:
        s.add(("MAX_SCF", cfg["diag_max_scf"]), ("ADDED_MOS", cfg["added_mos"]),
              Section("DIAGONALIZATION", [("ALGORITHM", "STANDARD")]),
              Section("MIXING", [("METHOD", "BROYDEN_MIXING"), ("ALPHA", cfg["mixing_alpha"]),
                                 ("NBROYDEN", 8)]))
        if mom:
            s.add(mom)
    s.add(Section("PRINT", [Section("RESTART", [("BACKUP_COPIES", 0)])]))
    return s


def dft_section(cfg, st, kinds, functional, uks, mult, scf, restart=None, extra=()):
    hybrid = functional != "pbe"
    used = []
    for el in st.species_order():          # list only the files that provide a chosen basis
        f = kinds[el].get("basis_file")
        if f and f not in used:
            used.append(f)
    files = [("BASIS_SET_FILE_NAME", f) for f in (used or cfg["basis_files"])]
    if hybrid and cfg["use_admm"]:
        files.append(("BASIS_SET_FILE_NAME", cfg["admm_basis_file"]))
    d = Section("DFT", files + [
        ("POTENTIAL_FILE_NAME", cfg["potential_file"]),
        ("WFN_RESTART_FILE_NAME", restart),
        ("CHARGE", 0),
        ("UKS", bool(uks)),
        ("MULTIPLICITY", mult if uks else None),
        Section("MGRID", [("CUTOFF", cfg["cutoff"]), ("REL_CUTOFF", cfg["rel_cutoff"]),
                          ("NGRIDS", cfg["ngrids"])]),
        Section("QS", [("METHOD", "GPW"), ("EPS_DEFAULT", cfg["eps_default"])]),
        scf,
        xc_section(cfg, st, functional)])
    if hybrid and cfg["use_admm"]:
        d.add(Section("AUXILIARY_DENSITY_MATRIX_METHOD", [("METHOD", "BASIS_PROJECTION"),
                                                          ("ADMM_PURIFICATION_METHOD", "NONE")]))
    d.add(*extra)
    if cfg["extra_dft"]:
        d.add(cfg["extra_dft"])
    return d


def force_eval(cfg, st, kinds, dft, functional):
    fe = Section("FORCE_EVAL", [("METHOD", "QUICKSTEP"), dft,
                                cp2k_io.subsys(st, kinds, cfg, functional != "pbe" and cfg["use_admm"])])
    if cfg["extra_force_eval"]:
        fe.add(cfg["extra_force_eval"])
    return fe


def glob(cfg, project, run_type):
    return Section("GLOBAL", [("PROJECT", project), ("RUN_TYPE", run_type),
                              ("PRINT_LEVEL", cfg["print_level"])])


def motion(cfg):
    return Section("MOTION", [Section("GEO_OPT", [("TYPE", "MINIMIZATION"),
                                                  ("OPTIMIZER", cfg["optimizer"]),
                                                  ("MAX_ITER", cfg["max_iter"]),
                                                  ("MAX_FORCE", cfg["max_force"])])])


def es_electronic(cfg, nocc):
    """UKS settings of the exciton: (multiplicity, scf method, MOM section)."""
    if cfg["exciton_spin"] == "triplet":
        return 3, "ot", None
    mom = Section("MOM", [("MOM_TYPE", cfg["mom_type"]), ("DEOCC_ALPHA", nocc),
                          ("OCC_ALPHA", nocc + 1), ("START_ITER", 0)], param=True)
    return 1, "diag", mom


def header(cfg, title, lines=()):
    return "\n".join([title, "CP2K Delta-SCF workflow -- generated by make_inputs.py",
                      "functional=%s exx_fraction=%s exciton_spin=%s soc=%s"
                      % (cfg["functional"], cfg["exx_fraction"], cfg["exciton_spin"], cfg["soc"])]
                     + list(lines))


def out(cfg, key):
    return os.path.join(cfg["dir"], FILES[key] if key in FILES else key)


# =============================================================================
# writers
# =============================================================================
def write_prim(cfg, prim, kinds):
    ne = electrons(kinds, prim)
    n = list(cfg["prim_kpts"])[:3] if cfg["prim_kpts"] else auto_kmesh(prim, cfg["prim_kspacing"])
    pts = mesh_points(n)
    kps = Section("KPOINT_SET", [("UNITS", "B_VECTOR")] +
                  [("SPECIAL_POINT", "%.8f %.8f %.8f" % tuple(k)) for k in pts] + [("NPOINTS", 1)])
    bands = Section("PRINT", [Section("BAND_STRUCTURE", [("ADDED_MOS", cfg["added_mos"]),
                                                         ("FILE_NAME", "prim_bands.bs"), kps])])
    kpoints = Section("KPOINTS", [("SCHEME", "MONKHORST-PACK %d %d %d" % tuple(n)),
                                  ("SYMMETRY", False), ("FULL_GRID", True)])
    dft = dft_section(cfg, prim, kinds, cfg["prim_functional"], False, 1,
                      scf_section(cfg, "diag", "ATOMIC"), extra=[kpoints, bands])
    cp2k_io.write_input(out(cfg, "prim"), [glob(cfg, PROJECT["prim"], "ENERGY"),
                                            force_eval(cfg, prim, kinds, dft, cfg["prim_functional"])],
                        header=header(cfg, "00 primitive cell: band energies on the full %dx%dx%d mesh"
                                      % tuple(n), ["%d electrons, VBM = band %d" % (ne, ne // 2),
                                                   "band file: prim_bands.bs"]))
    with open(out(cfg, "00_prim_kpoints.json"), "w") as fh:
        json.dump({"mesh": n, "kpoints": pts, "note": "order of SPECIAL_POINTs in 00_prim_bands.inp"}, fh)
    structio.write_poscar(out(cfg, "structure_primitive.vasp"), prim)
    print("  wrote 00_prim_bands.inp, 00_prim_kpoints.json, structure_primitive.vasp "
          "(%d k-points, %d electrons)" % (len(pts), ne))


def write_gs(cfg, prim, kinds, edges):
    M = choose_supercell(prim, cfg, edges)
    st = cryst.make_supercell(prim, M)
    ne = electrons(kinds, st)
    structio.write_poscar(out(cfg, "structure_supercell.vasp"), st)
    with open(out(cfg, "supercell.json"), "w") as fh:
        json.dump({"supercell_matrix": M, "nat": st.nat, "nelec": ne, "homo_index": ne // 2,
                   "formula": st.formula(), "hf_cutoff_radius_A": hf_radius(cfg, st),
                   "kinds": kinds, "band_edges": edges}, fh, indent=2)
    cubes_print = Section("PRINT", [Section("MO_CUBES", [("NHOMO", 1), ("NLUMO", 1),
                                                         ("WRITE_CUBE", False)])])
    dft = dft_section(cfg, st, kinds, cfg["functional"], False, 1,
                      scf_section(cfg, "ot", "ATOMIC"), extra=[cubes_print])
    cp2k_io.write_input(out(cfg, "gs"), [glob(cfg, PROJECT["gs"], "GEO_OPT"), motion(cfg),
                                          force_eval(cfg, st, kinds, dft, cfg["functional"])],
                        header=header(cfg, "01 ground-state geometry optimisation -> E_g(R_g), R_g",
                                      ["%s supercell %s: %d atoms, %d electrons, HOMO = MO %d"
                                       % (st.formula(), M, st.nat, ne, ne // 2)]))
    print("  wrote 01_gs_geo.inp, structure_supercell.vasp, supercell.json  (%d atoms, %d "
          "electrons, HOMO = MO %d, HF cutoff radius %.2f A)" % (st.nat, ne, ne // 2, hf_radius(cfg, st)))
    if cfg["functional"] == "pbe0" and hf_radius(cfg, st) < 4.0:
        print("  [WARNING] truncated-Coulomb radius %.2f A is small: use a larger supercell"
              % hf_radius(cfg, st))
    return st


def es_inputs(cfg, st, kinds, run_type, project, restart):
    nocc = electrons(kinds, st) // 2
    mult, method, mom = es_electronic(cfg, nocc)
    guess = "RESTART" if restart else "ATOMIC"
    dft = dft_section(cfg, st, kinds, cfg["functional"], True, mult,
                      scf_section(cfg, method, guess, mom), restart=restart)
    secs = [glob(cfg, project, run_type)]
    if run_type == "GEO_OPT":
        secs.append(motion(cfg))
    secs.append(force_eval(cfg, st, kinds, dft, cfg["functional"]))
    return secs, nocc, mult


def write_es(cfg, gs_st, kinds, from_relaxed, start=None):
    gsw = "gs-RESTART.wfn" if cfg["restart_from_gs"] else None
    note = ("geometry = relaxed ground state from 01" if from_relaxed else
            "geometry = IDEAL structure (template) -- regenerate with --gs-out after 01 finishes")
    if start is not None:
        if start.species != gs_st.species:
            raise SystemExit("--start-from geometry has a different atom order")
        geo, seed_info = start, "starting geometry from --start-from (no extra seed)"
    else:
        geo, seed_info = apply_seed(gs_st, cfg)
    secs, nocc, mult = es_inputs(cfg, geo, kinds, "GEO_OPT", PROJECT["es"], gsw)
    state = ("UKS triplet (MULTIPLICITY 3): alpha 1..%d, beta 1..%d" % (nocc + 1, nocc - 1)
             if mult == 3 else
             "UKS + MOM: alpha MO %d -> %d, beta 1..%d (open-shell singlet-like)" % (nocc, nocc + 1, nocc))
    cp2k_io.write_input(out(cfg, "es"), secs,
                        header=header(cfg, "02 Delta-SCF exciton geometry optimisation -> E_e(R_e), R_e",
                                      [note, seed_info, state]))
    secs, _, _ = es_inputs(cfg, gs_st, kinds, "ENERGY", PROJECT["es_gs"], gsw)
    cp2k_io.write_input(out(cfg, "es_gs"), secs,
                        header=header(cfg, "03 Delta-SCF exciton at the ground-state geometry -> E_e(R_g)",
                                      [note, state]))
    print("  wrote 02_es_geo.inp, 03_es_at_gs.inp  (%s)" % note)
    print("        %s" % seed_info)
    print("        %s" % state)


def write_gs_at_es(cfg, es_st, kinds):
    gsw = "gs-RESTART.wfn" if cfg["restart_from_gs"] else None
    dft = dft_section(cfg, es_st, kinds, cfg["functional"], False, 1,
                      scf_section(cfg, "ot", "RESTART" if gsw else "ATOMIC"), restart=gsw)
    cp2k_io.write_input(out(cfg, "gs_es"), [glob(cfg, PROJECT["gs_es"], "ENERGY"),
                                             force_eval(cfg, es_st, kinds, dft, cfg["functional"])],
                        header=header(cfg, "04 ground state at the relaxed exciton geometry -> E_g(R_e)"))
    # 05: orbitals of the relaxed exciton
    nocc = electrons(kinds, es_st) // 2
    mult, method, mom = es_electronic(cfg, nocc)
    pr = Section("PRINT", [Section("MO_CUBES", [("NHOMO", 2), ("NLUMO", 2), ("WRITE_CUBE", True)]),
                           Section("E_DENSITY_CUBE")])
    dft = dft_section(cfg, es_st, kinds, cfg["functional"], True, mult,
                      scf_section(cfg, method, "RESTART", mom), restart="es-RESTART.wfn", extra=[pr])
    if mult == 3:
        mapping = ["hole     = beta  MO %d (empty in the triplet): es_cubes-WFN_%05d_2-1_0.cube" % (nocc, nocc),
                   "electron = alpha MO %d (occupied):           es_cubes-WFN_%05d_1-1_0.cube" % (nocc + 1, nocc + 1)]
    else:
        mapping = ["hole     = alpha MO %d: es_cubes-WFN_%05d_1-1_0.cube" % (nocc, nocc),
                   "electron = alpha MO %d: es_cubes-WFN_%05d_1-1_0.cube" % (nocc + 1, nocc + 1)]
    cp2k_io.write_input(out(cfg, "cubes"), [glob(cfg, PROJECT["cubes"], "ENERGY"),
                                             force_eval(cfg, es_st, kinds, dft, cfg["functional"])],
                        header=header(cfg, "05 cube files of the relaxed exciton (restart from es-RESTART.wfn)",
                                      mapping + ["densities: es_cubes-ELECTRON_DENSITY-1_0.cube "
                                                 "(+ spin density for UKS)"]))
    print("  wrote 04_gs_at_es.inp, 05_es_cubes.inp")


def es_geometry(path):
    """Relaxed geometry of a CP2K GEO_OPT run (.out + .inp + PROJECT-pos-1.xyz)."""
    res = cp2k_io.parse_cp2k_output(path)
    cp2k_io.check_output(res, os.path.basename(path), need_relax=True)
    if res["structure"] is None:
        raise SystemExit("could not read the geometry of %s (needs the matching .inp and the "
                         "trajectory PROJECT-pos-1.xyz in the same folder)" % path)
    return res["structure"]


def do_info(cfg, prim, sg, kinds, edges, src):
    print("  formula %s, %d atoms, space group %s" % (prim.formula(), prim.nat, sg or "unknown (no spglib)"))
    print("  cell widths: %s A" % ", ".join("%.3f" % w for w in prim.widths()))
    hybrid = cfg["functional"] != "pbe" and cfg["use_admm"]
    for el, k in kinds.items():
        print("  %-2s  %-26s %-14s q=%-3d %s" % (el, k["basis"], k["potential"], k["zval"],
                                                 ("AUX_FIT " + str(k["aux"])) if hybrid else ""))
    print("  %d valence electrons in the primitive cell" % electrons(kinds, prim))
    if edges:
        gap = ("gap %.3f eV (direct %.3f eV); " % (edges["gap"], edges["direct_gap"])
               if edges.get("gap") is not None else "")
        print("  band edges from %s: %sVBM at %s; CBM at %s" % (
            src, gap, " ".join(str([round(x, 3) for x in k]) for k in edges["k_vbm"][:4]),
            " ".join(str([round(x, 3) for x in k]) for k in edges["k_cbm"][:4])))
    choose_supercell(prim, cfg, edges)


# =============================================================================
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["info", "all", "prim", "gs", "es", "gs-at-es"])
    ap.add_argument("--config")
    ap.add_argument("--structure")
    ap.add_argument("--bands", help="CP2K band file of step 00 (prim_bands.bs)")
    ap.add_argument("--prim-out", help="pw.x primitive-cell output with eigenvalues")
    ap.add_argument("--gs-out", help="CP2K output of 01_gs_geo (step es)")
    ap.add_argument("--es-out", help="CP2K output of 02_es_geo (step gs-at-es)")
    ap.add_argument("--start-from", help="step es: starting geometry for 02 from this CP2K output")
    ap.add_argument("--functional", choices=["pbe", "pbe0", "hse"])
    ap.add_argument("--exx-fraction", type=float)
    ap.add_argument("--spin", choices=["triplet", "mixed"], dest="exciton_spin")
    ap.add_argument("--cutoff", type=float)
    ap.add_argument("--dir", default=".")
    a = ap.parse_args()

    cfg = load_config(a.config, CONFIG) if a.config else dict(CONFIG)
    if a.structure:
        cfg["structure_file"] = a.structure
    for k in ("functional", "exx_fraction", "exciton_spin", "cutoff"):
        if getattr(a, k) is not None:
            cfg[k] = getattr(a, k)
    validate(cfg)
    cfg["dir"] = a.dir
    os.makedirs(a.dir, exist_ok=True)
    print("  functional = %s, exciton = %s, soc = %s" % (cfg["functional"], cfg["exciton_spin"], cfg["soc"]))

    if a.step in ("info", "all", "prim", "gs"):
        prim, sg = load_primitive(cfg)
        kinds = cp2k_io.select_kinds(cfg, prim.species_order())
        edges, src = get_edges(cfg, a, kinds, prim)
        if a.step == "info":
            do_info(cfg, prim, sg, kinds, edges, src)
            return
        if a.step in ("all", "prim"):
            write_prim(cfg, prim, kinds)
        if a.step in ("all", "gs"):
            st = write_gs(cfg, prim, kinds, edges)
            if a.step == "all":
                write_es(cfg, st, kinds, from_relaxed=False)
                print("  (04/05 need the relaxed exciton: 'make_inputs.py gs-at-es --es-out "
                      "02_es_geo.out' after step 02)")
        return

    if a.step == "es":
        if not a.gs_out:
            raise SystemExit("step es needs --gs-out 01_gs_geo.out")
        gs = es_geometry(a.gs_out)
        kinds = cp2k_io.select_kinds(cfg, gs.species_order())
        start = es_geometry(a.start_from) if a.start_from else None
        write_es(cfg, gs, kinds, True, start)
    elif a.step == "gs-at-es":
        if not a.es_out:
            raise SystemExit("step gs-at-es needs --es-out 02_es_geo.out")
        es = es_geometry(a.es_out)
        kinds = cp2k_io.select_kinds(cfg, es.species_order())
        write_gs_at_es(cfg, es, kinds)


if __name__ == "__main__":
    main()
