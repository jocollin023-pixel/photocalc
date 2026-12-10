#!/usr/bin/env python3
"""
make_inputs.py -- general Delta-SCF exciton / self-trapped-exciton (STE) /
photoluminescence workflow for Quantum ESPRESSO. Works for any non-magnetic
semiconductor or insulator from a structure file + pseudopotentials.

Steps (see README.md):
  info       print structure, symmetry, electron count, pseudopotentials found,
             candidate supercells -- writes nothing
  prim       00_prim_scf.in        primitive cell, full k mesh: gap + band-edge k-points
             00_prim_scf_soc.in    (soc = "correction") gap with spin-orbit coupling
             00_prim_vcrelax.in    (optional) lattice relaxation
  gs         01_gs_relax.in        supercell ground state  -> E_g(R_g), R_g
             (--prim-out 00_prim_scf.out: supercell chosen so that the VBM and
              CBM k-points both fold onto Gamma)
  es         02_es_relax.in        Delta-SCF relaxation    -> E_e(R_e), R_e
             03_es_scf_at_gs.in    Delta-SCF at R_g        -> E_e(R_g)
             05_pp_*.in            hole / electron / spin densities (pp.x)
  gs-at-es   04_gs_scf_at_es.in    ground state at R_e     -> E_g(R_e)
  all        prim + gs + es templates in one go

Examples
  python make_inputs.py info --config my.cfg
  python make_inputs.py prim --config my.cfg
  python make_inputs.py gs   --config my.cfg --prim-out 00_prim_scf.out
  python make_inputs.py es   --config my.cfg --gs-out 01_gs_relax.out
  python make_inputs.py gs-at-es --config my.cfg --es-out 02_es_relax.out

Settings: CONFIG below (defaults) < --config file < command-line options.
"""
import argparse
import itertools
import json
import math
import os
import random
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import qeio      # noqa: E402
import structio  # noqa: E402

# =============================================================================
# CONFIG -- defaults (override with a config file, see config_example.cfg)
# =============================================================================
CONFIG = dict(
    # ---- structure ----------------------------------------------------------
    structure_file=None,      # POSCAR / CIF / pw.x input or output / anything ASE reads
    structure_format="auto",  # auto | poscar | cif | qe-in | qe-out | ase
    primitive=True,           # reduce to the primitive cell (needs spglib; else as given)
    symprec=1e-3,

    # ---- pseudopotentials -----------------------------------------------------
    pseudo_dir="./pseudo",
    outdir="./tmp",
    pseudos={},               # {"Cs": "Cs.upf", ...}; empty -> auto-detect in pseudo_dir
    pseudos_fr={},            # fully relativistic set (soc = correction | full); empty -> auto
    zval={},                  # only if the UPF files are not available: {"Cs": 9, ...}
    masses={},                # override atomic masses (amu), e.g. {"H": 2.014} for D
    ecutwfc=60.0,             # Ry -- CONVERGE THIS
    ecutrho=None,             # None -> 4*ecutwfc (NC) or 8*ecutwfc (US/PAW)

    # ---- exchange-correlation -----------------------------------------------------
    functional="pbe0",        # pbe | pbe0 | hse   (any other value is passed as input_dft)
    exx_fraction=0.25,
    screening_parameter=0.106,
    ecutfock=None,
    prim_functional="pbe",    # functional of the 00 primitive-cell runs
    hubbard=None,             # e.g. {"projector": "ortho-atomic", "U": {"Fe-3d": 4.0}} (QE >= 7.1)

    # ---- spin-orbit coupling ---------------------------------------------------------
    soc="none",               # none       : scalar-relativistic everywhere
                              # correction : SR supercell + rigid gap correction from 00
                              # full       : noncollinear + SOC in every calculation

    # ---- exciton -------------------------------------------------------------------
    exciton_spin="triplet",   # triplet | mixed   (ignored for soc = full)
    nbnd_extra=8,             # empty bands per spin channel (x2 for soc = full)
    starting_magnetization=0.1,

    # ---- supercell -------------------------------------------------------------------
    supercell="auto",         # "auto" | [n1, n2, n3] | [[..],[..],[..]] (in primitive vectors)
    supercell_min_length=12.0,  # A, minimum perpendicular width for "auto"
    supercell_max_atoms=300,
    supercell_max_mult=6,

    # ---- symmetry-breaking seed for 02 ---------------------------------------------
    seed_mode="local_rattle",  # none | local_rattle | breathing | jt
    seed_center=None,          # None (atom nearest the cell centre) | "Ag" (species) | 17 (1-based index)
    seed_neighbor_species=None,  # restrict the shell to one species, e.g. "Br"
    seed_shell_tol=0.15,       # shell = neighbours within (1 + tol) * nearest distance
    seed_amplitude=0.08,       # A (local_rattle: random; breathing: radial, + expand / - contract)
    seed_axial=0.15,           # A, jt: 2 neighbours most parallel to seed_axis
    seed_equatorial=-0.05,     # A, jt: other neighbours
    seed_axis=(0.0, 0.0, 1.0),
    noise=0.01,                # A, random rattle of every atom
    rng_seed=7,

    # ---- numerics ----------------------------------------------------------------------
    conv_thr_per_atom=1.0e-11,  # Ry/atom  -> conv_thr = value * nat
    mixing_beta_gs=0.4,
    mixing_beta_es=0.2,
    electron_maxstep=300,
    forc_conv_thr=1.0e-3,
    etot_conv_thr=1.0e-5,
    nstep=200,
    prim_kpts=None,            # None -> automatic even mesh from prim_kspacing
    prim_kspacing=0.20,        # 1/A (incl. 2*pi)
    extra_control={},          # any additional pw.x keywords, merged into each namelist
    extra_system={},
    extra_electrons={},
)

PREFIX = {"prim": "prim", "prim_soc": "prim_soc", "gs": "gs", "es": "es",
          "es_gs": "es_at_gs", "gs_es": "gs_at_es"}
FUNCTIONALS = ("pbe", "pbe0", "hse")


# =============================================================================
# config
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
    if cfg["soc"] not in ("none", "correction", "full"):
        raise SystemExit("soc must be 'none', 'correction' or 'full'")
    return cfg


# =============================================================================
# structure and pseudopotentials
# =============================================================================
def load_primitive(cfg, verbose=True):
    if not cfg["structure_file"]:
        raise SystemExit("set structure_file in the config (or --structure)")
    st = structio.read_structure(cfg["structure_file"], cfg["structure_format"])
    sg = None
    if cfg["primitive"]:
        st2, sg = structio.to_primitive(st, cfg["symprec"])
        if verbose and st2.nat != st.nat:
            print("  reduced %d-atom cell to the %d-atom primitive cell" % (st.nat, st2.nat))
        st = st2
    return st, sg


def mass(cfg, s):
    return float(cfg["masses"].get(s, qeio.MASSES[s]))


def _upf_type(path):
    try:
        with open(path, errors="ignore") as fh:
            head = fh.read(200000)
    except OSError:
        return None
    m = re.search(r'pseudo_type\s*=\s*"\s*(\w+)', head)
    if m:
        return m.group(1).upper()
    if "US" in head[:5000] and "Ultrasoft" in head[:5000]:
        return "US"
    return "NC"


def find_pseudos(cfg, elements, fr):
    """Return {element: filename}; explicit config entries win, else auto-detect."""
    given = cfg["pseudos_fr"] if fr else cfg["pseudos"]
    out = {}
    try:
        files = sorted(f for f in os.listdir(cfg["pseudo_dir"]) if f.lower().endswith(".upf"))
    except OSError:
        files = []
    for el in elements:
        if el in given:
            out[el] = given[el]
            continue
        pat = re.compile(r"^%s(?:[._\-]|$)" % re.escape(el.lower()))
        cands = [f for f in files if pat.match(f.lower())]
        typed = []
        for f in cands:
            isfr = qeio.upf_is_fully_relativistic(os.path.join(cfg["pseudo_dir"], f))
            if bool(isfr) == fr:
                typed.append(f)
        if typed:
            out[el] = typed[0]
            if len(typed) > 1:
                print("  [note] several %s pseudopotentials for %s: using %s (set '%s' to choose)"
                      % ("FR" if fr else "SR", el, typed[0], "pseudos_fr" if fr else "pseudos"))
        else:
            out[el] = "%s%s.upf" % (el, "_fr" if fr else "")      # placeholder name
    return out


_WARNED = set()


def valence(cfg, pseudos):
    z = {}
    for el, f in pseudos.items():
        v = qeio.read_upf_zval(os.path.join(cfg["pseudo_dir"], f))
        if v is None:
            if el in cfg["zval"]:
                v = float(cfg["zval"][el])
                if f not in _WARNED:
                    _WARNED.add(f)
                    print("  [warn] %s not readable -> Z_val(%s) = %g from config 'zval'"
                          % (os.path.join(cfg["pseudo_dir"], f), el, v))
            else:
                raise SystemExit("cannot read %s and no 'zval' given for %s -- put the "
                                 "pseudopotentials in pseudo_dir or set pseudos/zval"
                                 % (os.path.join(cfg["pseudo_dir"], f), el))
        z[el] = v
    return z


def electron_count(cfg, st, pseudos):
    z = valence(cfg, pseudos)
    ne = sum(z[s] for s in st.species)
    if abs(ne - round(ne)) > 1e-6:
        raise SystemExit("non-integer electron count %.4f" % ne)
    ne = int(round(ne))
    return ne


def nocc_bands(ne, noncolin):
    """Number of occupied bands (VBM index)."""
    if noncolin:
        return ne
    if ne % 2:
        raise SystemExit("odd number of electrons (%d): closed-shell ground state impossible "
                         "-- this workflow is for non-magnetic insulators" % ne)
    return ne // 2


def species_lines(cfg, st, pseudos):
    return [(s, mass(cfg, s), pseudos[s]) for s in st.species_order()]


# =============================================================================
# namelists
# =============================================================================
def xc_block(cfg, functional=None):
    f = (functional or cfg["functional"]).lower()
    if f == "pbe":
        return {}
    # any other value is passed through as input_dft with QE's own defaults
    d = {"input_dft": f, "nqx1": 1, "nqx2": 1, "nqx3": 1, "ecutfock": cfg["ecutfock"]}
    if f in ("pbe0", "hse"):
        d["exx_fraction"] = float(cfg["exx_fraction"])
    if f == "hse":
        d["screening_parameter"] = float(cfg["screening_parameter"])
    return d


def control(cfg, calc, prefix):
    d = {"calculation": calc, "prefix": prefix, "outdir": cfg["outdir"],
         "pseudo_dir": cfg["pseudo_dir"], "verbosity": "high", "tprnfor": True,
         "disk_io": "low"}
    if calc in ("relax", "vc-relax"):
        d.update({"nstep": cfg["nstep"], "forc_conv_thr": cfg["forc_conv_thr"],
                  "etot_conv_thr": cfg["etot_conv_thr"]})
    d.update(cfg["extra_control"])
    return d


def system(cfg, st, pseudos, nbnd, extra):
    types = {_upf_type(os.path.join(cfg["pseudo_dir"], pseudos[s])) for s in st.species_order()}
    dual = 8.0 if (types & {"US", "USPP", "PAW"}) else 4.0
    d = {"ibrav": 0, "nat": st.nat, "ntyp": len(st.species_order()),
         "ecutwfc": cfg["ecutwfc"], "ecutrho": cfg["ecutrho"] or dual * cfg["ecutwfc"],
         "nbnd": nbnd}
    d.update(extra)
    d.update(cfg["extra_system"])
    return d


def electrons(cfg, st, beta):
    d = {"conv_thr": cfg["conv_thr_per_atom"] * st.nat, "mixing_beta": beta,
         "electron_maxstep": cfg["electron_maxstep"]}
    d.update(cfg["extra_electrons"])
    return d


def soc_block(on):
    return {"noncolin": True, "lspinorb": True} if on else {}


def exciton_occupations(nocc, nbnd, scheme, noncolin):
    if noncolin:
        occ = [1.0] * nocc + [0.0] * (nbnd - nocc)
        occ[nocc - 1] = 0.0
        occ[nocc] = 1.0
        return [occ]
    up = [1.0] * nocc + [0.0] * (nbnd - nocc)
    dn = list(up)
    if scheme == "triplet":
        up[nocc] = 1.0
        dn[nocc - 1] = 0.0
    elif scheme == "mixed":
        up[nocc - 1] = 0.0
        up[nocc] = 1.0
    else:
        raise SystemExit("exciton_spin must be 'triplet' or 'mixed'")
    return [up, dn]


def hole_electron_states(nocc, scheme, noncolin):
    if noncolin:
        return {"hole": (1, nocc), "electron": (1, nocc + 1)}
    if scheme == "triplet":
        return {"hole": (2, nocc), "electron": (1, nocc + 1)}
    return {"hole": (1, nocc), "electron": (1, nocc + 1)}


# =============================================================================
# band edges and supercell choice
# =============================================================================
def auto_kmesh(st, spacing):
    out = []
    for h in st.widths():
        b = 2 * math.pi / h
        n = max(2, int(math.ceil(b / spacing)))
        out.append(n + (n % 2))           # even, Gamma-centred -> contains zone-boundary points
    return tuple(out) + (0, 0, 0)


def read_edges(cfg, prim_out):
    res = qeio.parse_pw_output(prim_out)
    if res["structure"] is None or res["nelec"] is None:
        raise SystemExit("cannot read %s" % prim_out)
    noncolin = cfg["soc"] == "full"
    nocc = nocc_bands(int(round(res["nelec"])), noncolin)
    edges = qeio.band_edges(res, nocc)
    if edges is None:
        raise SystemExit("%s: no eigenvalues with nbnd > %d found (verbosity='high' and "
                         "nbnd above the VBM are required)" % (prim_out, nocc))
    return res["structure"], edges


def _fmt_k(k):
    return "(%s)" % ", ".join("%6.3f" % (x - round(x) if abs(x - round(x)) > 1e-9 else 0.0)
                              for x in k)


def choose_supercell(prim, cfg, edges=None, verbose=True):
    sc = cfg["supercell"]
    w = prim.widths()

    def info(M):
        sup_w = qeio.Structure(qeio.matmul([[float(x) for x in r] for r in M], prim.cell),
                               [], []).widths()
        fv = fc = None
        if edges:
            fv = any(qeio.folds_to_gamma(M, k) for k in edges["k_vbm"])
            fc = any(qeio.folds_to_gamma(M, k) for k in edges["k_cbm"])
        return prim.nat * int(round(abs(qeio.det3(M)))), min(sup_w), fv, fc

    if sc != "auto":
        M = ([[sc[0], 0, 0], [0, sc[1], 0], [0, 0, sc[2]]]
             if not isinstance(sc[0], (list, tuple)) else [list(r) for r in sc])
        nat, wmin, fv, fc = info(M)
        if verbose:
            print("  supercell %s: %d atoms, min width %.2f A" % (M, nat, wmin))
            if edges and not (fv and fc):
                bad = [x for x, f in (("VBM", fv), ("CBM", fc)) if not f]
                print("  [WARNING] the %s %s NOT fold onto Gamma of this supercell -- the "
                      "Gamma-only exciton will be built from the wrong states"
                      % (" and ".join(bad), "do" if len(bad) > 1 else "does"))
        return M

    best = None
    rows = []
    for n in itertools.product(range(1, cfg["supercell_max_mult"] + 1), repeat=3):
        nat = prim.nat * n[0] * n[1] * n[2]
        if nat > cfg["supercell_max_atoms"]:
            continue
        M = [[n[0], 0, 0], [0, n[1], 0], [0, 0, n[2]]]
        _, wmin, fv, fc = info(M)
        fold = (fv and fc) if edges else True
        key = (not fold, wmin < cfg["supercell_min_length"], nat, -wmin)
        rows.append((key, n, nat, wmin, fold))
        if best is None or key < best[0]:
            best = (key, n, nat, wmin, fold)
    if best is None:
        raise SystemExit("no supercell with <= %d atoms" % cfg["supercell_max_atoms"])
    _, n, nat, wmin, fold = best
    if verbose:
        print("  auto supercell: %dx%dx%d primitive cells, %d atoms, min width %.2f A"
              % (n[0], n[1], n[2], nat, wmin))
        if not edges:
            print("  [note] chosen by size only; pass --prim-out 00_prim_scf.out so that the "
                  "band-edge k-points are folded onto Gamma")
        elif not fold:
            print("  [WARNING] no diagonal supercell within the limits folds both band edges "
                  "onto Gamma; raise supercell_max_atoms or give a supercell matrix")
        if wmin < cfg["supercell_min_length"]:
            print("  [note] min width %.2f A < supercell_min_length %.1f A (limited by "
                  "supercell_max_atoms)" % (wmin, cfg["supercell_min_length"]))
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
    return min(cands, key=lambda i: qeio.norm([cart[i][k] - centre[k] for k in range(3)]))


def apply_seed(st, cfg):
    st = st.copy()
    rng = random.Random(cfg["rng_seed"])
    cart = st.cart()
    mode = cfg["seed_mode"]
    info = "no local seed"
    if mode != "none":
        c = pick_center(st, cfg)
        js = [j for j in range(st.nat) if j != c and
              (cfg["seed_neighbor_species"] is None or st.species[j] == cfg["seed_neighbor_species"])]
        nb = [(qeio.norm(st.min_image(c, j)), j, st.min_image(c, j)) for j in js]
        dnn = min(d for d, _, _ in nb)
        shell = sorted(t for t in nb if t[0] <= dnn * (1 + cfg["seed_shell_tol"]))
        if mode == "breathing":
            for d, j, v in shell:
                for k in range(3):
                    cart[j][k] += cfg["seed_amplitude"] * v[k] / d
        elif mode == "jt":
            ax = cfg["seed_axis"]
            ax = [x / qeio.norm(ax) for x in ax]
            axial = {t[1] for t in sorted(shell, key=lambda t: -abs(qeio.dot(t[2], ax)) / t[0])[:2]}
            for d, j, v in shell:
                amp = cfg["seed_axial"] if j in axial else cfg["seed_equatorial"]
                for k in range(3):
                    cart[j][k] += amp * v[k] / d
        elif mode == "local_rattle":
            for j in [c] + [t[1] for t in shell]:
                u = [rng.gauss(0, 1) for _ in range(3)]
                nu = qeio.norm(u)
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
# writers
# =============================================================================
def header(cfg, title, lines=()):
    return "\n".join(["%s" % title,
                      "general Delta-SCF workflow -- generated by make_inputs.py",
                      "functional=%s exx_fraction=%s soc=%s exciton_spin=%s"
                      % (cfg["functional"], cfg["exx_fraction"], cfg["soc"],
                         "n/a (SOC)" if cfg["soc"] == "full" else cfg["exciton_spin"])]
                     + list(lines))


def out(cfg, name):
    return os.path.join(cfg["dir"], name)


def write_prim(cfg, prim):
    full = cfg["soc"] == "full"
    ps = find_pseudos(cfg, prim.species_order(), fr=full)
    ne = electron_count(cfg, prim, ps)
    nocc = nocc_bands(ne, full)
    nb = nocc + (16 if full else 8)
    kp = tuple(cfg["prim_kpts"]) + (0, 0, 0) if cfg["prim_kpts"] else auto_kmesh(
        prim, cfg["prim_kspacing"])
    kp = kp[:6]
    xc = xc_block(cfg, cfg["prim_functional"])
    structio.write_poscar(out(cfg, "structure_primitive.vasp"), prim)
    qeio.write_pw_input(
        out(cfg, "00_prim_scf.in"),
        [("control", control(cfg, "scf", PREFIX["prim"])),
         ("system", system(cfg, prim, ps, nb, dict(xc, occupations="fixed", nosym=True,
                                                   **soc_block(full)))),
         ("electrons", electrons(cfg, prim, 0.4))],
        species_lines(cfg, prim, ps), prim, kp, hubbard=cfg["hubbard"],
        header=header(cfg, "00 primitive cell: gap and band-edge k-points",
                      ["nosym: eigenvalues on the full %dx%dx%d mesh are printed" % kp[:3],
                       "%d electrons, VBM = band %d" % (ne, nocc)]))
    qeio.write_pw_input(
        out(cfg, "00_prim_vcrelax.in"),
        [("control", control(cfg, "vc-relax", PREFIX["prim"] + "_vc")),
         ("system", system(cfg, prim, ps, nb, dict(xc, occupations="fixed", **soc_block(full)))),
         ("electrons", electrons(cfg, prim, 0.4)),
         ("ions", {"ion_dynamics": "bfgs"}),
         ("cell", {"cell_dynamics": "bfgs", "press_conv_thr": 0.2})],
        species_lines(cfg, prim, ps), prim, kp, hubbard=cfg["hubbard"],
        header=header(cfg, "00 (optional) lattice relaxation of the primitive cell"))
    files = ["00_prim_scf.in", "00_prim_vcrelax.in", "structure_primitive.vasp"]
    if cfg["soc"] == "correction":
        psf = find_pseudos(cfg, prim.species_order(), fr=True)
        nef = electron_count(cfg, prim, psf)
        qeio.write_pw_input(
            out(cfg, "00_prim_scf_soc.in"),
            [("control", control(cfg, "scf", PREFIX["prim_soc"])),
             ("system", system(cfg, prim, psf, nef + 16,
                               dict(xc, occupations="fixed", **soc_block(True)))),
             ("electrons", electrons(cfg, prim, 0.4))],
            species_lines(cfg, prim, psf), prim, kp, hubbard=cfg["hubbard"],
            header=header(cfg, "00 primitive cell with spin-orbit coupling",
                          ["Delta_SOC = gap(SOC) - gap(SR) is added by analyze_dscf.py"]))
        files.insert(1, "00_prim_scf_soc.in")
    elif os.path.exists(out(cfg, "00_prim_scf_soc.in")):
        os.remove(out(cfg, "00_prim_scf_soc.in"))      # stale file from another soc setting
    print("  wrote %s  (k mesh %dx%dx%d, %d electrons)" % (", ".join(files), kp[0], kp[1],
                                                           kp[2], ne))


def supercell_kpoints(cfg):
    # Gamma tricks (K_POINTS gamma) are not available for noncollinear runs
    return (1, 1, 1, 0, 0, 0) if cfg["soc"] == "full" else "gamma"


def write_gs(cfg, prim, edges):
    M = choose_supercell(prim, cfg, edges)
    st = qeio.make_supercell(prim, M)
    full = cfg["soc"] == "full"
    ps = find_pseudos(cfg, st.species_order(), fr=full)
    ne = electron_count(cfg, st, ps)
    nocc = nocc_bands(ne, full)
    nb = nocc + cfg["nbnd_extra"] * (2 if full else 1)
    structio.write_poscar(out(cfg, "structure_supercell.vasp"), st)
    meta = {"supercell_matrix": M, "nat": st.nat, "nelec": ne, "vbm_band": nocc,
            "soc": cfg["soc"], "formula": st.formula(),
            "band_edges": None if not edges else {
                "gap_eV": edges["gap"], "direct_gap_eV": edges["direct_gap"],
                "k_vbm": edges["k_vbm"], "k_cbm": edges["k_cbm"]}}
    with open(out(cfg, "supercell.json"), "w") as fh:
        json.dump(meta, fh, indent=2)
    qeio.write_pw_input(
        out(cfg, "01_gs_relax.in"),
        [("control", control(cfg, "relax", PREFIX["gs"])),
         ("system", system(cfg, st, ps, nb, dict(xc_block(cfg), occupations="fixed",
                                                 **soc_block(full)))),
         ("electrons", electrons(cfg, st, cfg["mixing_beta_gs"])),
         ("ions", {"ion_dynamics": "bfgs"})],
        species_lines(cfg, st, ps), st, supercell_kpoints(cfg), hubbard=cfg["hubbard"],
        header=header(cfg, "01 ground-state relaxation -> E_g(R_g), geometry R_g",
                      ["%s supercell %s: %d atoms, %d electrons, VBM = band %d"
                       % (st.formula(), M, st.nat, ne, nocc)]))
    print("  wrote 01_gs_relax.in, structure_supercell.vasp, supercell.json  "
          "(%d atoms, %d electrons, VBM band %d)" % (st.nat, ne, nocc))
    return st


def write_es(cfg, gs_struct, from_relaxed, start_struct=None):
    full = cfg["soc"] == "full"
    ps = find_pseudos(cfg, gs_struct.species_order(), fr=full)
    ne = electron_count(cfg, gs_struct, ps)
    nocc = nocc_bands(ne, full)
    nb = nocc + cfg["nbnd_extra"] * (2 if full else 1)
    occ = exciton_occupations(nocc, nb, cfg["exciton_spin"], full)
    sysx = dict(xc_block(cfg), occupations="from_input", nosym=True, **soc_block(full))
    if not full:
        sysx["nspin"] = 2
    sysx["starting_magnetization(1)"] = cfg["starting_magnetization"]
    note = ("geometry = relaxed ground state from 01" if from_relaxed else
            "geometry = IDEAL structure (template) -- regenerate with --gs-out after 01 finishes")
    if start_struct is not None:
        if start_struct.species != gs_struct.species:
            raise SystemExit("--start-from geometry has a different atom order")
        start, seed_info = start_struct, "starting geometry from --start-from (no extra seed)"
    else:
        start, seed_info = apply_seed(gs_struct, cfg)
    occ_note = ("OCCUPATIONS: one block of %d bands (noncollinear): band %d emptied, %d filled"
                % (nb, nocc, nocc + 1) if full else
                "OCCUPATIONS: spin-up block, then spin-down block (%d bands each)" % nb)
    qeio.write_pw_input(
        out(cfg, "02_es_relax.in"),
        [("control", control(cfg, "relax", PREFIX["es"])),
         ("system", system(cfg, start, ps, nb, sysx)),
         ("electrons", electrons(cfg, start, cfg["mixing_beta_es"])),
         ("ions", {"ion_dynamics": "bfgs"})],
        species_lines(cfg, start, ps), start, supercell_kpoints(cfg), occupations=occ,
        hubbard=cfg["hubbard"],
        header=header(cfg, "02 Delta-SCF excited-state relaxation -> E_e(R_e), geometry R_e",
                      [note, seed_info, occ_note]))
    qeio.write_pw_input(
        out(cfg, "03_es_scf_at_gs.in"),
        [("control", control(cfg, "scf", PREFIX["es_gs"])),
         ("system", system(cfg, gs_struct, ps, nb, sysx)),
         ("electrons", electrons(cfg, gs_struct, cfg["mixing_beta_es"]))],
        species_lines(cfg, gs_struct, ps), gs_struct, supercell_kpoints(cfg), occupations=occ,
        hubbard=cfg["hubbard"],
        header=header(cfg, "03 Delta-SCF at the ground-state geometry -> E_e(R_g)",
                      [note, occ_note]))
    write_pp(cfg, nocc, full)
    print("  wrote 02_es_relax.in, 03_es_scf_at_gs.in  (%s)" % note)
    print("        %s" % seed_info)


def write_gs_at_es(cfg, es_struct):
    full = cfg["soc"] == "full"
    ps = find_pseudos(cfg, es_struct.species_order(), fr=full)
    ne = electron_count(cfg, es_struct, ps)
    nocc = nocc_bands(ne, full)
    nb = nocc + cfg["nbnd_extra"] * (2 if full else 1)
    qeio.write_pw_input(
        out(cfg, "04_gs_scf_at_es.in"),
        [("control", control(cfg, "scf", PREFIX["gs_es"])),
         ("system", system(cfg, es_struct, ps, nb, dict(xc_block(cfg), occupations="fixed",
                                                        **soc_block(full)))),
         ("electrons", electrons(cfg, es_struct, cfg["mixing_beta_gs"]))],
        species_lines(cfg, es_struct, ps), es_struct, supercell_kpoints(cfg),
        hubbard=cfg["hubbard"],
        header=header(cfg, "04 ground state at the relaxed excited-state geometry -> E_g(R_e)"))
    print("  wrote 04_gs_scf_at_es.in")


def write_pp(cfg, nocc, noncolin):
    for name, (k, b) in hole_electron_states(nocc, cfg["exciton_spin"], noncolin).items():
        txt = ("&INPUTPP\n  prefix = '%s'\n  outdir = '%s'\n  filplot = '%s.dat'\n"
               "  plot_num = 7\n  kpoint = %d\n  kband = %d\n  lsign = .false.\n/\n"
               "&PLOT\n  nfile = 1\n  filepp(1) = '%s.dat'\n  weight(1) = 1.0\n"
               "  iflag = 3\n  output_format = 6\n  fileout = '%s.cube'\n/\n"
               % (PREFIX["es"], cfg["outdir"], name, k, b, name, name))
        with open(out(cfg, "05_pp_%s.in" % name), "w", newline="\n") as fh:
            fh.write("! |psi|^2 of the %s state of the relaxed exciton (k-index %d, band %d)\n"
                     % (name, k, b) + txt)
    spin = out(cfg, "05_pp_spin.in")
    if noncolin:
        if os.path.exists(spin):
            os.remove(spin)
        print("  wrote 05_pp_hole.in, 05_pp_electron.in")
        return
    txt = ("&INPUTPP\n  prefix = '%s'\n  outdir = '%s'\n  filplot = 'spin.dat'\n"
           "  plot_num = 6\n/\n&PLOT\n  nfile = 1\n  filepp(1) = 'spin.dat'\n"
           "  weight(1) = 1.0\n  iflag = 3\n  output_format = 6\n  fileout = 'spin.cube'\n/\n"
           % (PREFIX["es"], cfg["outdir"]))
    with open(spin, "w", newline="\n") as fh:
        fh.write("! spin density n_up - n_down of the relaxed exciton\n" + txt)
    print("  wrote 05_pp_hole.in, 05_pp_electron.in, 05_pp_spin.in")


def load_geometry(path, label):
    res = qeio.parse_pw_output(path)
    qeio.check_output(res, label, need_relax=True)
    if res["structure"] is None:
        raise SystemExit("could not read a geometry from %s" % path)
    return res["structure"]


def do_info(cfg, prim, sg, edges):
    print("  formula %s, %d atoms in the cell, space group %s" % (prim.formula(), prim.nat,
                                                                 sg or "unknown (no spglib)"))
    print("  cell widths: %s A, volume %.2f A^3" % (", ".join("%.3f" % w for w in prim.widths()),
                                                    prim.volume()))
    for fr in ([False, True] if cfg["soc"] != "none" else [False]):
        if fr and cfg["soc"] == "correction":
            label = "FR (00_prim_scf_soc)"
        elif fr:
            label = "FR (all runs)"
        else:
            label = "SR"
        if fr is False and cfg["soc"] == "full":
            continue
        ps = find_pseudos(cfg, prim.species_order(), fr)
        print("  %s pseudopotentials: %s" % (label, ", ".join("%s=%s" % kv for kv in ps.items())))
        try:
            ne = electron_count(cfg, prim, ps)
            print("     %d valence electrons in the primitive cell" % ne)
        except SystemExit as exc:
            print("     %s" % exc)
    if edges:
        print("  gap %.3f eV (direct %.3f eV); VBM at %s; CBM at %s"
              % (edges["gap"], edges["direct_gap"],
                 ", ".join(_fmt_k(k) for k in edges["k_vbm"][:4]),
                 ", ".join(_fmt_k(k) for k in edges["k_cbm"][:4])))
    choose_supercell(prim, cfg, edges)


# =============================================================================
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["info", "all", "prim", "gs", "es", "gs-at-es"])
    ap.add_argument("--config", help="settings file (see config_example.cfg)")
    ap.add_argument("--structure", help="structure file (overrides structure_file)")
    ap.add_argument("--prim-out", help="pw.x output of 00_prim_scf (band edges, step gs/info)")
    ap.add_argument("--gs-out", help="pw.x output of 01_gs_relax (step es)")
    ap.add_argument("--es-out", help="pw.x output of 02_es_relax (step gs-at-es)")
    ap.add_argument("--start-from", help="step es: starting geometry for 02 from this output")
    ap.add_argument("--soc", choices=["none", "correction", "full"])
    ap.add_argument("--functional")
    ap.add_argument("--exx-fraction", type=float)
    ap.add_argument("--spin", choices=["triplet", "mixed"], dest="exciton_spin")
    ap.add_argument("--ecutwfc", type=float)
    ap.add_argument("--dir", default=".", help="output directory for the inputs")
    a = ap.parse_args()

    cfg = load_config(a.config, CONFIG) if a.config else dict(CONFIG)
    if a.structure:
        cfg["structure_file"] = a.structure
    for k in ("soc", "functional", "exx_fraction", "exciton_spin", "ecutwfc"):
        v = getattr(a, k)
        if v is not None:
            cfg[k] = v
    cfg["dir"] = a.dir
    os.makedirs(a.dir, exist_ok=True)
    print("  soc = %s, functional = %s" % (cfg["soc"], cfg["functional"]))

    edges = None
    if a.step in ("info", "all", "prim", "gs"):
        if a.prim_out:
            prim, edges = read_edges(cfg, a.prim_out)
            sg = None
            print("  primitive cell and band edges taken from %s" % a.prim_out)
        else:
            prim, sg = load_primitive(cfg)

    if a.step == "info":
        do_info(cfg, prim, sg, edges)
        return
    if a.step in ("all", "prim"):
        write_prim(cfg, prim)
    if a.step in ("all", "gs"):
        st = write_gs(cfg, prim, edges)
        if a.step == "all":
            write_es(cfg, st, from_relaxed=False)
            print("  (04 needs the relaxed exciton: 'make_inputs.py gs-at-es --es-out "
                  "02_es_relax.out' after step 02)")
    if a.step == "es":
        start = load_geometry(a.start_from, "start-from") if a.start_from else None
        if not a.gs_out:
            raise SystemExit("step es needs --gs-out 01_gs_relax.out")
        write_es(cfg, load_geometry(a.gs_out, "01_gs_relax"), True, start)
    if a.step == "gs-at-es":
        if not a.es_out:
            raise SystemExit("step gs-at-es needs --es-out 02_es_relax.out")
        write_gs_at_es(cfg, load_geometry(a.es_out, "02_es_relax"))


if __name__ == "__main__":
    main()
