#!/usr/bin/env python3
"""
make_inputs.py -- VASP inputs for a Delta-SCF exciton / self-trapped exciton (STE)
/ photoluminescence study of any closed-shell semiconductor or insulator, from a
structure file and your PAW POTCAR library.

Every step is one directory with INCAR, KPOINTS, POSCAR, POTCAR (+ VASP_BINARY =
gam | std | ncl, read by run_workflow.sh):

  info       structure, symmetry, POTCARs, ZVAL, electron count, ENCUT, NBANDS and
             the supercell that will be used -- writes nothing
  prim       00_prim/        primitive cell, PBE, full k-mesh -> gap, band-edge k-points
             00_prim_soc/    same with spin-orbit coupling (soc = "correction" only)
  gs         01_gs/          supercell ground state, relaxation   -> E_g(R_g), R_g
  es         02_es/          Delta-SCF exciton, relaxation        -> E_e(R_e), R_e
             03_es_at_gs/    Delta-SCF exciton at R_g             -> E_e(R_g)
  gs-at-es   04_gs_at_es/    ground state at R_e                  -> E_g(R_e)
             05_parchg/      hole / electron partial charges at R_e (LPARD)
  all        prim + gs + es templates

Band edges for the supercell choice (step gs / info), one of:
  --bands 00_prim          the step-00 directory (or its EIGENVAL)
  --prim-out scf.out       a pw.x output (e.g. from ../delta-scf-qe)
  config "k_vbm"/"k_cbm"   reduced coordinates you know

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
import structio  # noqa: E402
import vasp_io   # noqa: E402

# =============================================================================
# CONFIG -- defaults (override with a config file, see config_example.cfg)
# =============================================================================
CONFIG = dict(
    # ---- structure ----------------------------------------------------------
    structure_file=None,
    structure_format="auto",
    primitive=True,
    symprec=1e-3,

    # ---- POTCARs and basis ------------------------------------------------------
    potcar_dir=os.environ.get("VASP_POTCAR_DIR", ""),   # folder with <label>/POTCAR
    potcar={},                 # per-element label override, e.g. {"Pb": "Pb"}
    zval={},                   # only needed if the POTCARs are not available
    masses={},
    encut=None,                # eV; None -> encut_factor x max(ENMAX) of the POTCARs
    encut_factor=1.3,
    prec="Normal",             # Normal | Accurate
    lreal="Auto",              # Auto | .FALSE.  (same in all four runs)
    lasph=True,

    # ---- exchange-correlation ---------------------------------------------------
    functional="hse",          # pbe | pbe0 | hse
    exx_fraction=0.25,         # AEXX
    hse_screening=0.2,         # HFSCREEN (1/A), HSE06
    precfock="Normal",         # Fast | Normal
    prim_functional="pbe",     # step 00

    # ---- spin-orbit coupling ------------------------------------------------------
    soc="none",                # none | correction | full
    saxis=None,                # e.g. (0, 0, 1); None -> VASP default

    # ---- exciton ----------------------------------------------------------------------
    exciton_spin="triplet",    # triplet | mixed
    triplet_method="nupdown",  # nupdown (NUPDOWN=2, aufbau per spin) | ferwe (ISMEAR=-2)
    extra_bands=16,            # empty bands above the HOMO (per spin channel)
    nbands_multiple=16,        # NBANDS rounded up to this (make it a multiple of NPAR!)

    # ---- electronic minimisation --------------------------------------------------------
    algo=None,                 # None -> All for hybrids, Normal for PBE
    algo_es=None,              # None -> All for ISMEAR=-2 runs, else as algo
    time_step=0.4,             # TIME (ALGO = All / Damped)
    ediff=1.0e-6,
    nelm=150,
    sigma_gs=0.01,             # ISMEAR = 0 smearing of the closed-shell ground state (eV)

    # ---- relaxation ---------------------------------------------------------------------
    ibrion=2,                  # 2 (CG, robust) | 1 (RMM-DIIS, close to minimum)
    ediffg=-0.01,              # eV/A
    nsw=200,
    potim=0.5,

    # ---- supercell ----------------------------------------------------------------------
    supercell="auto",
    supercell_min_length=12.0,
    supercell_max_atoms=300,
    supercell_max_mult=6,
    k_vbm=None,                # e.g. [[0.5, 0, 0.5]] reduced coords of the primitive cell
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

    # ---- step 00 -------------------------------------------------------------------------
    prim_kpts=None,
    prim_kspacing=0.20,        # 1/A (2*pi included)

    # ---- raw INCAR tags (parallelisation, vdW, DFT+U, ...) --------------------------------
    extra_incar={},            # e.g. {"NCORE": 8, "IVDW": 12}; applied to every supercell run
    extra_incar_prim={},
)

DIRS = {"prim": "00_prim", "prim_soc": "00_prim_soc", "gs": "01_gs", "es": "02_es",
        "es_gs": "03_es_at_gs", "gs_es": "04_gs_at_es", "parchg": "05_parchg"}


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
    if cfg["soc"] not in ("none", "correction", "full"):
        raise SystemExit("soc must be none | correction | full")
    if cfg["exciton_spin"] not in ("triplet", "mixed"):
        raise SystemExit("exciton_spin must be 'triplet' or 'mixed'")
    if cfg["triplet_method"] not in ("nupdown", "ferwe"):
        raise SystemExit("triplet_method must be 'nupdown' or 'ferwe'")
    if cfg["functional"] not in ("pbe", "pbe0", "hse"):
        raise SystemExit("functional must be pbe, pbe0 or hse")
    for k in ("extra_incar", "extra_incar_prim", "potcar", "zval"):
        if not isinstance(cfg[k], dict):
            raise SystemExit("%s must be a dict" % k)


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
    return st.sort_by_species(), sg


def electrons(kinds, st):
    ne = sum(kinds[s]["zval"] for s in st.species)
    if abs(ne - round(ne)) > 1e-6:
        raise SystemExit("non-integer electron count %.4f" % ne)
    ne = int(round(ne))
    if ne % 2:
        raise SystemExit("odd number of electrons (%d): closed-shell ground state impossible" % ne)
    return ne


def encut(cfg, kinds):
    if cfg["encut"]:
        return float(cfg["encut"])
    em = [k["enmax"] for k in kinds.values()]
    if any(e is None for e in em):
        raise SystemExit("ENMAX unknown (POTCARs missing): set 'encut' in the config")
    return float(math.ceil(cfg["encut_factor"] * max(em) / 10.0) * 10)


def nbands(cfg, ne, ncl):
    n = (ne if ncl else ne // 2) + (2 if ncl else 1) * cfg["extra_bands"]
    m = max(1, int(cfg["nbands_multiple"]))
    return int(math.ceil(n / float(m)) * m)


# =============================================================================
# band edges and supercell
# =============================================================================
def auto_kmesh(st, spacing):
    out = []
    for h in st.widths():
        n = max(2, int(math.ceil(2 * math.pi / h / spacing)))
        out.append(n + (n % 2))
    return out


def get_edges(cfg, a, prim):
    if a.bands:
        path = os.path.join(a.bands, "EIGENVAL") if os.path.isdir(a.bands) else a.bands
        if not os.path.exists(path):
            raise SystemExit("no EIGENVAL at %s" % path)
        ev = vasp_io.parse_eigenval(path)
        ncl = vasp_io.is_noncollinear_run(os.path.dirname(path) or ".")
        ed = vasp_io.band_edges_eigenval(ev, ncl)
        if ed is None:
            raise SystemExit("no empty bands in %s (increase NBANDS)" % path)
        return ed, "VASP %s" % path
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
        info = ("seed %s on %s #%d (1-based, POSCAR order) and %d neighbours within %.2f A"
                % (mode, st.species[c], c + 1, len(shell), dnn * (1 + cfg["seed_shell_tol"])))
    if cfg["noise"] > 0:
        for i in range(st.nat):
            for k in range(3):
                cart[i][k] += rng.uniform(-cfg["noise"], cfg["noise"])
        info += "; random rattle +-%.3f A (rng_seed %d)" % (cfg["noise"], cfg["rng_seed"])
    st.set_cart(cart)
    return st.wrap(), info


# =============================================================================
# INCAR blocks
# =============================================================================
def hybrid(functional):
    return functional in ("pbe0", "hse")


def base_tags(cfg, kinds, st, functional, ncl):
    tags = ["general",
            ("PREC", cfg["prec"]), ("ENCUT", encut(cfg, kinds)), ("EDIFF", cfg["ediff"]),
            ("NELM", cfg["nelm"]), ("LASPH", bool(cfg["lasph"])),
            ("LMAXMIX", vasp_io.lmaxmix(st.species_order())), ("LREAL", cfg["lreal"])]
    if hybrid(functional):
        tags += ["hybrid functional (%s)" % functional,
                 ("LHFCALC", True), ("AEXX", float(cfg["exx_fraction"])),
                 ("HFSCREEN", float(cfg["hse_screening"]) if functional == "hse" else 0.0),
                 ("PRECFOCK", cfg["precfock"])]
    else:
        tags += [("GGA", "PE")]
    if ncl:
        tags += ["spin-orbit coupling (vasp_ncl)", ("LSORBIT", True), ("LNONCOLLINEAR", True),
                 ("GGA_COMPAT", False), ("MAGMOM", "%d*0.0" % (3 * st.nat)),
                 ("SAXIS", list(cfg["saxis"]) if cfg["saxis"] else None)]
    return tags


def algo_tags(cfg, functional, es_fixed):
    a = cfg["algo"] or ("All" if hybrid(functional) else "Normal")
    if es_fixed:
        a = cfg["algo_es"] or "All"
    t = [("ALGO", a)]
    if a.lower() in ("all", "damped"):
        t.append(("TIME", cfg["time_step"]))
    return t


def relax_tags(cfg, relax):
    if not relax:
        return ["single point", ("NSW", 0), ("IBRION", -1)]
    return ["relaxation (fixed cell)", ("IBRION", cfg["ibrion"]), ("ISIF", 2),
            ("NSW", cfg["nsw"]), ("EDIFFG", cfg["ediffg"]), ("POTIM", cfg["potim"])]


def gs_occ_tags(cfg, ncl, nb):
    return ["closed-shell ground state",
            ("ISPIN", None if ncl else 1), ("ISMEAR", 0), ("SIGMA", cfg["sigma_gs"]),
            ("NBANDS", nb)]


def es_occ_tags(cfg, ne, nb, ncl):
    """Occupation block of the Delta-SCF exciton; returns (tags, description, fixed_occ)."""
    if ncl:
        n = ne                      # occupied spinors
        w = [1.0] * (n - 1) + [0.0, 1.0] + [0.0] * (nb - n - 1)
        return (["Delta-SCF exciton, noncollinear: spinor %d -> %d" % (n, n + 1),
                 ("ISMEAR", -2), ("NBANDS", nb), ("FERWE", vasp_io.repeat_list(w))],
                "spinors 1..%d and %d occupied, %d empty (one OCCUPATIONS list)" % (n - 1, n + 1, n),
                True)
    n = ne // 2
    if cfg["exciton_spin"] == "triplet" and cfg["triplet_method"] == "nupdown":
        return (["Delta-SCF triplet exciton: lowest S_z = 1 state (aufbau in each spin channel)",
                 ("ISPIN", 2), ("NUPDOWN", 2), ("ISMEAR", 0), ("SIGMA", cfg["sigma_gs"]),
                 ("NBANDS", nb)],
                "triplet via NUPDOWN = 2: up 1..%d, down 1..%d" % (n + 1, n - 1), False)
    if cfg["exciton_spin"] == "triplet":
        up = [1.0] * (n + 1) + [0.0] * (nb - n - 1)
        dn = [1.0] * (n - 1) + [0.0] * (nb - n + 1)
        desc = "triplet via FERWE/FERDO: up 1..%d, down 1..%d" % (n + 1, n - 1)
    else:
        up = [1.0] * (n - 1) + [0.0, 1.0] + [0.0] * (nb - n - 1)
        dn = [1.0] * n + [0.0] * (nb - n)
        desc = "mixed (open-shell singlet-like): up %d -> %d, down 1..%d" % (n, n + 1, n)
    return (["Delta-SCF exciton, fixed occupations (%s)" % cfg["exciton_spin"],
             ("ISPIN", 2), ("ISMEAR", -2), ("NBANDS", nb),
             ("FERWE", vasp_io.repeat_list(up)), ("FERDO", vasp_io.repeat_list(dn))],
            desc, True)


def output_tags(wavecar, chgcar, lorbit):
    return ["output", ("LWAVE", bool(wavecar)), ("LCHARG", bool(chgcar)),
            ("LORBIT", 11 if lorbit else None)]


def extra(cfg, key="extra_incar"):
    if not cfg[key]:
        return []
    return ["user tags (%s)" % key] + [(k.upper(), v) for k, v in cfg[key].items()]


# =============================================================================
# writers
# =============================================================================
def header(cfg, title, lines=()):
    return [title, "VASP Delta-SCF workflow -- generated by make_inputs.py",
            "functional=%s AEXX=%s exciton_spin=%s soc=%s"
            % (cfg["functional"], cfg["exx_fraction"], cfg["exciton_spin"], cfg["soc"])] + list(lines)


def write_step(cfg, key, st, kinds, tags, hdr, kmesh=None, binary="gam"):
    d = os.path.join(cfg["dir"], DIRS[key])
    os.makedirs(d, exist_ok=True)
    for stale in ("POTCAR", "POTCAR.spec", "CONTCAR", "WAVECAR"):
        p = os.path.join(d, stale)
        if os.path.exists(p):
            os.remove(p)
            if stale in ("CONTCAR", "WAVECAR"):
                print("  removed stale %s (inputs regenerated)" % p)
    vasp_io.write_incar(os.path.join(d, "INCAR"), tags, hdr)
    vasp_io.write_kpoints(os.path.join(d, "KPOINTS"), kmesh)
    structio.write_poscar(os.path.join(d, "POSCAR"), st, comment="%s %s" % (st.formula(False), DIRS[key]))
    have = vasp_io.write_potcar(os.path.join(d, "POTCAR"), kinds, st.species_order())
    with open(os.path.join(d, "VASP_BINARY"), "w", newline="\n") as fh:
        fh.write(binary + "\n")
    return d, have


def sc_binary(cfg):
    return "ncl" if cfg["soc"] == "full" else "gam"


def write_prim(cfg, prim, kinds):
    ne = electrons(kinds, prim)
    n = list(cfg["prim_kpts"])[:3] if cfg["prim_kpts"] else auto_kmesh(prim, cfg["prim_kspacing"])
    runs = [("prim", False)] + ([("prim_soc", True)] if cfg["soc"] == "correction" else [])
    stale = os.path.join(cfg["dir"], DIRS["prim_soc"], "INCAR")
    if cfg["soc"] != "correction" and os.path.exists(stale):
        os.remove(stale)
        print("  removed stale %s (soc = %s)" % (stale, cfg["soc"]))
    for key, ncl in runs:
        nb = nbands(dict(cfg, nbands_multiple=2 if ncl else 1, extra_bands=8), ne, ncl)
        tags = base_tags(dict(cfg, lreal=".FALSE."), kinds, prim, cfg["prim_functional"], ncl)
        tags += ["band energies on the full Gamma-centred mesh",
                 ("ISPIN", None if ncl else 1), ("ISMEAR", 0), ("SIGMA", 0.01), ("NBANDS", nb),
                 ("ISYM", 0)] + algo_tags(dict(cfg, algo=None), cfg["prim_functional"], False)
        tags += relax_tags(cfg, False) + output_tags(False, False, False) + extra(cfg, "extra_incar_prim")
        d, have = write_step(cfg, key, prim, kinds, tags,
                             header(cfg, "%s primitive cell (%s%s), %dx%dx%d k-mesh"
                                    % (DIRS[key], cfg["prim_functional"], " + SOC" if ncl else "",
                                       n[0], n[1], n[2]),
                                    ["%d electrons, VBM = band %d" % (ne, ne if ncl else ne // 2)]),
                             kmesh=n, binary="ncl" if ncl else "std")
        print("  wrote %s/  (%s, %d electrons%s)" % (DIRS[key], "vasp_ncl" if ncl else "vasp_std", ne,
                                                    "" if have else ", POTCAR missing"))
    structio.write_poscar(os.path.join(cfg["dir"], "structure_primitive.vasp"), prim)


def gs_tags(cfg, kinds, st, relax, wavecar):
    ncl = cfg["soc"] == "full"
    ne = electrons(kinds, st)
    nb = nbands(cfg, ne, ncl)
    tags = base_tags(cfg, kinds, st, cfg["functional"], ncl) + gs_occ_tags(cfg, ncl, nb)
    tags += algo_tags(cfg, cfg["functional"], False) + relax_tags(cfg, relax)
    tags += output_tags(wavecar, False, False) + extra(cfg)
    return tags, ne, nb


def write_gs(cfg, prim, kinds, edges):
    M = choose_supercell(prim, cfg, edges)
    st = cryst.make_supercell(prim, M)
    tags, ne, nb = gs_tags(cfg, kinds, st, True, True)
    ncl = cfg["soc"] == "full"
    structio.write_poscar(os.path.join(cfg["dir"], "structure_supercell.vasp"), st)
    with open(os.path.join(cfg["dir"], "supercell.json"), "w") as fh:
        json.dump({"supercell_matrix": M, "nat": st.nat, "nelec": ne,
                   "homo_index": ne if ncl else ne // 2, "nbands": nb, "encut": encut(cfg, kinds),
                   "formula": st.formula(), "potcars": kinds, "band_edges": edges}, fh, indent=2)
    _, have = write_step(cfg, "gs", st, kinds, tags,
                         header(cfg, "01 ground-state relaxation -> E_g(R_g), R_g",
                                ["%s supercell %s: %d atoms, %d electrons, HOMO = band %d, NBANDS %d"
                                 % (st.formula(), M, st.nat, ne, ne if ncl else ne // 2, nb)]),
                         binary=sc_binary(cfg))
    print("  wrote 01_gs/, structure_supercell.vasp, supercell.json  (%d atoms, %d electrons, "
          "HOMO = band %d, NBANDS %d, ENCUT %.0f eV%s)"
          % (st.nat, ne, ne if ncl else ne // 2, nb, encut(cfg, kinds), "" if have else ", POTCAR missing"))
    return st


def es_tags(cfg, kinds, st, relax, wavecar=True, chgcar=False):
    ncl = cfg["soc"] == "full"
    ne = electrons(kinds, st)
    nb = nbands(cfg, ne, ncl)
    occ, desc, fixed = es_occ_tags(cfg, ne, nb, ncl)
    tags = base_tags(cfg, kinds, st, cfg["functional"], ncl) + occ + [("ISYM", 0)]
    tags += algo_tags(cfg, cfg["functional"], fixed) + relax_tags(cfg, relax)
    tags += output_tags(wavecar, chgcar, True) + extra(cfg)
    return tags, desc


def write_es(cfg, gs_st, kinds, from_relaxed, start=None):
    note = ("geometry = relaxed ground state from 01" if from_relaxed else
            "geometry = IDEAL structure (template) -- regenerate with --gs-out 01_gs after 01 finishes")
    if start is not None:
        if start.species != gs_st.species:
            raise SystemExit("--start-from geometry has a different atom order")
        geo, seed_info = start, "starting geometry from --start-from (no extra seed)"
    else:
        geo, seed_info = apply_seed(gs_st, cfg)
    tags, desc = es_tags(cfg, kinds, geo, True, wavecar=True, chgcar=True)
    write_step(cfg, "es", geo, kinds, tags,
               header(cfg, "02 Delta-SCF exciton relaxation -> E_e(R_e), R_e",
                      [note, seed_info, desc]), binary=sc_binary(cfg))
    tags, _ = es_tags(cfg, kinds, gs_st, False, wavecar=False)
    write_step(cfg, "es_gs", gs_st, kinds, tags,
               header(cfg, "03 Delta-SCF exciton at the ground-state geometry -> E_e(R_g)", [note, desc]),
               binary=sc_binary(cfg))
    print("  wrote 02_es/, 03_es_at_gs/  (%s)" % note)
    print("        %s" % seed_info)
    print("        %s" % desc)
    if cfg["soc"] == "full":
        print("  [note] soc = full: exciton_spin is ignored (no S_z with spinors); "
              "noncollinear hybrid runs are expensive")


def write_gs_at_es(cfg, es_st, kinds):
    tags, ne, nb = gs_tags(cfg, kinds, es_st, False, False)
    write_step(cfg, "gs_es", es_st, kinds, tags,
               header(cfg, "04 ground state at the relaxed exciton geometry -> E_g(R_e)"),
               binary=sc_binary(cfg))
    ncl = cfg["soc"] == "full"
    n = ne if ncl else ne // 2
    tags, desc = es_tags(cfg, kinds, es_st, False, wavecar=False)
    tags = [t for t in tags if not (isinstance(t, tuple) and t[0] in ("LORBIT",))]
    tags += ["band-decomposed charge densities from 02_es/WAVECAR",
             ("ISTART", 1), ("LPARD", True), ("IBAND", "%d %d" % (n, n + 1)), ("KPUSE", 1),
             ("LSEPB", True), ("LSEPK", False)]
    write_step(cfg, "parchg", es_st, kinds, tags,
               header(cfg, "05 hole / electron partial charges at R_e (copy 02_es/WAVECAR here first)",
                      ["PARCHG.%04d.ALLK = hole (band %d), PARCHG.%04d.ALLK = electron (band %d)"
                       % (n, n, n + 1, n + 1),
                       ("noncollinear: each PARCHG holds the total density and m_x, m_y, m_z" if ncl else
                        "ISPIN = 2: each PARCHG holds total (up+down) and magnetisation (up-down)"),
                       desc]),
               binary=sc_binary(cfg))
    print("  wrote 04_gs_at_es/, 05_parchg/  (05 needs 02_es/WAVECAR copied into 05_parchg/)")


def step_geometry(path, need_relax=True):
    d = path if os.path.isdir(path) else os.path.dirname(path) or "."
    res = vasp_io.read_step(d, need_relax)
    vasp_io.check_step(res, d, need_relax=need_relax)
    if res["structure"] is None:
        raise SystemExit("no CONTCAR/POSCAR in %s" % d)
    return res["structure"]


def do_info(cfg, prim, sg, kinds, edges, src):
    print("  formula %s, %d atoms, space group %s" % (prim.formula(), prim.nat, sg or "unknown (no spglib)"))
    print("  cell widths: %s A" % ", ".join("%.3f" % w for w in prim.widths()))
    for el, k in kinds.items():
        print("  %-2s  POTCAR %-8s ZVAL %-5g ENMAX %-7s %s" % (
            el, k["label"], k["zval"], "%.1f" % k["enmax"] if k["enmax"] else "?",
            k["titel"] or "(file not found)"))
    ne = electrons(kinds, prim)
    print("  %d valence electrons in the primitive cell; ENCUT %s eV; LMAXMIX %s"
          % (ne, ("%.0f" % encut(cfg, kinds)) if (cfg["encut"] or all(k["enmax"] for k in kinds.values()))
             else "? (set encut)", vasp_io.lmaxmix(prim.species_order())))
    if edges:
        gap = ("gap %.3f eV (direct %.3f eV); " % (edges["gap"], edges["direct_gap"])
               if edges.get("gap") is not None else "")
        print("  band edges from %s: %sVBM at %s; CBM at %s" % (
            src, gap, " ".join(str([round(x, 3) for x in k]) for k in edges["k_vbm"][:4]),
            " ".join(str([round(x, 3) for x in k]) for k in edges["k_cbm"][:4])))
    M = choose_supercell(prim, cfg, edges)
    nrep = int(round(abs(cryst.det3(M))))
    ncl = cfg["soc"] == "full"
    print("  supercell: %d electrons, NBANDS %d (multiple of %d), binary vasp_%s"
          % (ne * nrep, nbands(cfg, ne * nrep, ncl), cfg["nbands_multiple"], sc_binary(cfg)))


# =============================================================================
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["info", "all", "prim", "gs", "es", "gs-at-es"])
    ap.add_argument("--config")
    ap.add_argument("--structure")
    ap.add_argument("--bands", help="step-00 directory or its EIGENVAL")
    ap.add_argument("--prim-out", help="pw.x primitive-cell output with eigenvalues")
    ap.add_argument("--gs-out", help="finished 01_gs directory (step es)")
    ap.add_argument("--es-out", help="finished 02_es directory (step gs-at-es)")
    ap.add_argument("--start-from", help="step es: starting geometry for 02 from this directory "
                                         "(its CONTCAR)")
    ap.add_argument("--functional", choices=["pbe", "pbe0", "hse"])
    ap.add_argument("--exx-fraction", type=float)
    ap.add_argument("--spin", choices=["triplet", "mixed"], dest="exciton_spin")
    ap.add_argument("--soc", choices=["none", "correction", "full"])
    ap.add_argument("--encut", type=float)
    ap.add_argument("--dir", default=".")
    a = ap.parse_args()

    cfg = load_config(a.config, CONFIG) if a.config else dict(CONFIG)
    if a.structure:
        cfg["structure_file"] = a.structure
    for k in ("functional", "exx_fraction", "exciton_spin", "soc", "encut"):
        if getattr(a, k) is not None:
            cfg[k] = getattr(a, k)
    validate(cfg)
    cfg["dir"] = a.dir
    os.makedirs(a.dir, exist_ok=True)
    print("  functional = %s, exciton = %s, soc = %s" % (cfg["functional"], cfg["exciton_spin"], cfg["soc"]))

    if a.step in ("info", "all", "prim", "gs"):
        prim, sg = load_primitive(cfg)
        kinds = vasp_io.select_potcars(cfg, prim.species_order())
        edges, src = get_edges(cfg, a, prim)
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
                      "02_es' after step 02)")
        return

    if a.step == "es":
        if not a.gs_out:
            raise SystemExit("step es needs --gs-out 01_gs")
        gs = step_geometry(a.gs_out)
        kinds = vasp_io.select_potcars(cfg, gs.species_order())
        start = step_geometry(a.start_from) if a.start_from else None
        write_es(cfg, gs, kinds, True, start)
    elif a.step == "gs-at-es":
        if not a.es_out:
            raise SystemExit("step gs-at-es needs --es-out 02_es")
        es = step_geometry(a.es_out)
        kinds = vasp_io.select_potcars(cfg, es.species_order())
        write_gs_at_es(cfg, es, kinds)


if __name__ == "__main__":
    main()
