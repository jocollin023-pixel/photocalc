#!/usr/bin/env python3
"""
make_inputs.py -- generate Quantum ESPRESSO inputs for a Delta-SCF
self-trapped-exciton (STE) / photoluminescence study of Cs2AgBiBr6.

Workflow (see README.md for the physics and the full explanation):

  step  file                      what                         needs
  ----  ------------------------  ---------------------------  -----------------
  00    00_prim_vcrelax.in        (optional) lattice check      -
  00    00_prim_scf_sr.in         SR gap, primitive cell        -
  00    00_prim_scf_soc.in        SOC gap, primitive cell       FR pseudos
  01    01_gs_relax.in            ground state relax  E_g(R_g)  -
  02    02_es_relax.in            Delta-SCF relax     E_e(R_e)  01 output
  03    03_es_scf_at_gs.in        Delta-SCF scf       E_e(R_g)  01 output
  04    04_gs_scf_at_es.in        ground state scf    E_g(R_e)  02 output
  05    05_pp_*.in                hole / electron / spin densities (pp.x)

Usage
  python make_inputs.py all                 # every input from the ideal structure
  python make_inputs.py prim                # 00_* only
  python make_inputs.py gs                  # 01
  python make_inputs.py es --gs-out 01_gs_relax.out          # 02, 03, 05
  python make_inputs.py es --gs-out 01_gs_relax.out --start-from pbe/02_es_relax.out
                                            # 02 restarts from a PBE (or timed-out) STE geometry
  python make_inputs.py gs-at-es --es-out 02_es_relax.out    # 04
  common options: --config my.cfg  (settings file, see config_example.cfg)
                  --functional {pbe,pbe0,hse} --exx-fraction 0.25
                  --spin {triplet,mixed} --supercell {p222,c111,c222,p333}
                  --dir DIR

Settings: CONFIG block below (defaults) < --config file < command-line options.
"""
import argparse
import math
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import qeio  # noqa: E402

# =============================================================================
# CONFIG -- edit here
# =============================================================================
CONFIG = dict(
    # ---- structure -------------------------------------------------------
    a_ang=11.25,          # cubic lattice constant (A); exp. RT value ~11.25-11.27
    x_br=0.251,           # Br 24e (x,0,0) parameter; refined by 01_gs_relax
    supercell="p222",     # p222 = 80 atoms (X and L fold onto Gamma) -- recommended

    # ---- pseudopotentials (norm-conserving, needed for hybrid functionals) --
    pseudo_dir="./pseudo",
    outdir="./tmp",
    pseudos={"Cs": "Cs.upf", "Ag": "Ag.upf", "Bi": "Bi.upf", "Br": "Br.upf"},
    # fully relativistic set, only for the optional SOC gap correction (00)
    pseudos_fr={"Cs": "Cs_fr.upf", "Ag": "Ag_fr.upf", "Bi": "Bi_fr.upf", "Br": "Br_fr.upf"},
    ecutwfc=70.0,         # Ry -- CONVERGE THIS for your pseudopotentials
    ecutrho=None,         # None -> 4*ecutwfc (norm-conserving)

    # ---- exchange-correlation -------------------------------------------
    functional="pbe0",    # 'pbe' (fast screening) | 'pbe0' | 'hse' (production)
    exx_fraction=0.25,    # tune so that E_g(+SOC correction) ~ experiment
    screening_parameter=0.106,   # HSE06 omega (bohr^-1)
    ecutfock=None,        # None -> QE default (= ecutrho); 2*ecutwfc is a common speed-up
    prim_functional="pbe",  # functional for the 00 primitive-cell SR/SOC gap runs

    # ---- exciton ----------------------------------------------------------
    exciton_spin="triplet",  # 'triplet' (pure spin state, robust) | 'mixed' (open-shell singlet-like)
    nbnd_extra=8,         # empty bands above the VBM per spin

    # ---- symmetry-breaking seed for the excited state ----------------------
    seed_site="Ag",       # 'Ag' | 'Bi' | 'none'  -- octahedron to distort
    seed_axial=0.15,      # A, displacement of the 2 axial (z) Br along the bond (+ = elongate)
    seed_equatorial=-0.05,  # A, displacement of the 4 equatorial Br (- = contract)
    noise=0.01,           # A, uniform random rattle on every atom
    rng_seed=7,

    # ---- numerics -----------------------------------------------------------
    conv_thr=1.0e-9,      # Ry (total, whole cell)
    mixing_beta_gs=0.4,
    mixing_beta_es=0.2,
    electron_maxstep=300,
    forc_conv_thr=1.0e-3,  # Ry/bohr (~0.026 eV/A)
    etot_conv_thr=1.0e-5,  # Ry
    nstep=200,
    kpts_prim=(6, 6, 6, 0, 0, 0),  # Gamma-centred 6x6x6 contains X and L
)

PREFIX = {"gs": "gs", "es": "es", "es_gs": "es_at_gs", "gs_es": "gs_at_es"}


# =============================================================================
# helpers
# =============================================================================
def ideal_supercell(cfg):
    prim = qeio.cs2agbibr6_primitive(cfg["a_ang"], cfg["x_br"])
    return qeio.make_supercell(prim, qeio.SUPERCELLS[cfg["supercell"]])


def electron_count(cfg, structure, pseudos=None):
    zval = qeio.valence_charges(cfg["pseudo_dir"], pseudos or cfg["pseudos"])
    ne = sum(zval[s] for s in structure.species)
    if abs(ne - round(ne)) > 1e-6 or int(round(ne)) % 2:
        raise SystemExit("odd / non-integer electron count %.3f -- check pseudos" % ne)
    return int(round(ne))


def species_lines(cfg, pseudos=None):
    p = pseudos or cfg["pseudos"]
    return [(s, qeio.AMU[s], p[s]) for s in qeio.SPECIES_ORDER]


def xc_block(cfg, functional=None):
    f = (functional or cfg["functional"]).lower()
    if f == "pbe":
        return {}
    d = {"input_dft": f, "exx_fraction": float(cfg["exx_fraction"]),
         "nqx1": 1, "nqx2": 1, "nqx3": 1, "ecutfock": cfg["ecutfock"]}
    if f == "hse":
        d["screening_parameter"] = float(cfg["screening_parameter"])
    elif f != "pbe0":
        raise SystemExit("unknown functional %s" % f)
    return d


def control(cfg, calc, prefix):
    d = {"calculation": calc, "prefix": prefix, "outdir": cfg["outdir"],
         "pseudo_dir": cfg["pseudo_dir"], "verbosity": "high", "tprnfor": True,
         "disk_io": "low"}
    if calc in ("relax", "vc-relax"):
        d.update({"nstep": cfg["nstep"], "forc_conv_thr": cfg["forc_conv_thr"],
                  "etot_conv_thr": cfg["etot_conv_thr"]})
    return d


def system(cfg, st, nbnd, extra):
    ntyp = len(set(st.species))
    d = {"ibrav": 0, "nat": st.nat, "ntyp": ntyp, "ecutwfc": cfg["ecutwfc"],
         "ecutrho": cfg["ecutrho"] or 4.0 * cfg["ecutwfc"], "nbnd": nbnd}
    d.update(extra)
    return d


def electrons(cfg, beta):
    return {"conv_thr": cfg["conv_thr"], "mixing_beta": beta,
            "electron_maxstep": cfg["electron_maxstep"]}


def exciton_occupations(nocc, nbnd, scheme):
    """
    nocc = number of doubly-occupied bands in the ground state (VBM index).
    triplet: spin-up  1..nocc+1 occupied  (electron in CBM, up)
             spin-dn  1..nocc-1 occupied  (hole in VBM, down)       S_z = 1
    mixed  : spin-up  1..nocc-1, nocc+1   (VBM up -> CBM up)        S_z = 0
             spin-dn  1..nocc
    """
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


def hole_electron_states(nocc, scheme):
    """(kpoint, kband) indices for pp.x (Gamma + LSDA: k=1 up, k=2 down)."""
    if scheme == "triplet":
        return {"hole": (2, nocc), "electron": (1, nocc + 1)}
    return {"hole": (1, nocc), "electron": (1, nocc + 1)}


def apply_seed(st, cfg):
    """Distort one BX6 octahedron (Jahn-Teller-like) and rattle all atoms."""
    st = st.copy()
    rng = random.Random(cfg["rng_seed"])
    cart = st.cart()
    info = "no octahedral seed"
    site = cfg["seed_site"]
    if site and site.lower() != "none":
        center = [0.5 * sum(st.cell[i][k] for i in range(3)) for k in range(3)]
        cands = [i for i, s in enumerate(st.species) if s == site]
        c = min(cands, key=lambda i: qeio.norm([cart[i][k] - center[k] for k in range(3)]))
        brs = [j for j, s in enumerate(st.species) if s == "Br"]
        neigh = sorted(((qeio.norm(st.min_image(c, j)), j, st.min_image(c, j)) for j in brs))[:6]
        axial = sorted(neigh, key=lambda t: -abs(t[2][2]) / t[0])[:2]
        axial_ids = {t[1] for t in axial}
        for d, j, v in neigh:
            amp = cfg["seed_axial"] if j in axial_ids else cfg["seed_equatorial"]
            for k in range(3):
                cart[j][k] += amp * v[k] / d
        info = ("seed on %s atom #%d (1-based): axial Br %+.3f A, equatorial Br %+.3f A"
                % (site, c + 1, cfg["seed_axial"], cfg["seed_equatorial"]))
    if cfg["noise"] > 0:
        for i in range(st.nat):
            for k in range(3):
                cart[i][k] += rng.uniform(-cfg["noise"], cfg["noise"])
        info += "; random rattle +-%.3f A (seed %d)" % (cfg["noise"], cfg["rng_seed"])
    st.set_cart(cart)
    return st.wrap(), info


def load_geometry(path, label):
    res = qeio.parse_pw_output(path)
    qeio.check_output(res, label, need_relax=True)
    if res["structure"] is None:
        raise SystemExit("could not read a geometry from %s" % path)
    return res["structure"]


def header(cfg, title, lines=()):
    base = ["%s" % title,
            "Cs2AgBiBr6 self-trapped exciton (Delta-SCF) -- generated by make_inputs.py",
            "functional=%s exx_fraction=%s supercell=%s exciton_spin=%s"
            % (cfg["functional"], cfg["exx_fraction"], cfg["supercell"], cfg["exciton_spin"])]
    return "\n".join(base + list(lines))


def out(cfg, name):
    return os.path.join(cfg["dir"], name)


# =============================================================================
# writers
# =============================================================================
def write_prim(cfg):
    prim = qeio.cs2agbibr6_primitive(cfg["a_ang"], cfg["x_br"])
    ne = electron_count(cfg, prim)
    xc = xc_block(cfg, cfg["prim_functional"])
    # optional: lattice constant check (PBE overestimates a; keep experiment for production)
    qeio.write_pw_input(
        out(cfg, "00_prim_vcrelax.in"),
        [("control", control(cfg, "vc-relax", "prim")),
         ("system", system(cfg, prim, ne // 2 + 8, dict(xc, occupations="fixed"))),
         ("electrons", electrons(cfg, 0.5)),
         ("ions", {"ion_dynamics": "bfgs"}),
         ("cell", {"cell_dynamics": "bfgs", "press_conv_thr": 0.2})],
        species_lines(cfg), prim, cfg["kpts_prim"],
        header=header(cfg, "00 (optional) primitive-cell vc-relax",
                      ["Production runs normally keep the experimental lattice constant."]))
    qeio.write_pw_input(
        out(cfg, "00_prim_scf_sr.in"),
        [("control", control(cfg, "scf", "prim_sr")),
         ("system", system(cfg, prim, ne // 2 + 8, dict(xc, occupations="fixed"))),
         ("electrons", electrons(cfg, 0.5))],
        species_lines(cfg), prim, cfg["kpts_prim"],
        header=header(cfg, "00 scalar-relativistic gap (primitive cell, 6x6x6 contains X and L)",
                      ["Gap printed as 'highest occupied, lowest unoccupied level'."]))
    ne_fr = electron_count(cfg, prim, cfg["pseudos_fr"])
    qeio.write_pw_input(
        out(cfg, "00_prim_scf_soc.in"),
        [("control", control(cfg, "scf", "prim_soc")),
         ("system", system(cfg, prim, ne_fr + 16,
                           dict(xc, occupations="fixed", noncolin=True, lspinorb=True))),
         ("electrons", electrons(cfg, 0.5))],
        species_lines(cfg, cfg["pseudos_fr"]), prim, cfg["kpts_prim"],
        header=header(cfg, "00 spin-orbit gap (primitive cell, fully-relativistic pseudos)",
                      ["Delta_SOC = gap(SOC) - gap(SR) is used as a rigid shift in analyze_ste.py."]))
    print("  wrote 00_prim_vcrelax.in, 00_prim_scf_sr.in, 00_prim_scf_soc.in")


def write_gs(cfg, st=None):
    st = st or ideal_supercell(cfg)
    ne = electron_count(cfg, st)
    nocc = ne // 2
    qeio.write_pw_input(
        out(cfg, "01_gs_relax.in"),
        [("control", control(cfg, "relax", PREFIX["gs"])),
         ("system", system(cfg, st, nocc + cfg["nbnd_extra"],
                           dict(xc_block(cfg), occupations="fixed"))),
         ("electrons", electrons(cfg, cfg["mixing_beta_gs"])),
         ("ions", {"ion_dynamics": "bfgs"})],
        species_lines(cfg), st, "gamma",
        header=header(cfg, "01 ground-state relaxation -> E_g(R_g), geometry R_g",
                      ["%d atoms, %d electrons, VBM = band %d (Gamma-only supercell)"
                       % (st.nat, ne, nocc)]))
    print("  wrote 01_gs_relax.in   (%d atoms, %d electrons, VBM band %d)" % (st.nat, ne, nocc))
    return nocc


def write_es(cfg, gs_struct, from_relaxed, start_struct=None):
    ne = electron_count(cfg, gs_struct)
    nocc = ne // 2
    nbnd = nocc + cfg["nbnd_extra"]
    occ = exciton_occupations(nocc, nbnd, cfg["exciton_spin"])
    sysx = dict(xc_block(cfg), occupations="from_input", nspin=2, nosym=True)
    sysx["starting_magnetization(2)"] = 0.1     # species 2 = Ag (ATOMIC_SPECIES order)
    note = ("geometry = relaxed ground state from 01" if from_relaxed else
            "geometry = IDEAL structure (template) -- regenerate with --gs-out after 01 finishes")

    if start_struct is not None:
        if start_struct.species != gs_struct.species:
            raise SystemExit("--start-from geometry has a different atom order")
        seeded = start_struct
        seed_info = "starting geometry taken from --start-from (no extra seed applied)"
    else:
        seeded, seed_info = apply_seed(gs_struct, cfg)
    qeio.write_pw_input(
        out(cfg, "02_es_relax.in"),
        [("control", control(cfg, "relax", PREFIX["es"])),
         ("system", system(cfg, seeded, nbnd, sysx)),
         ("electrons", electrons(cfg, cfg["mixing_beta_es"])),
         ("ions", {"ion_dynamics": "bfgs"})],
        species_lines(cfg), seeded, "gamma", occupations=occ,
        header=header(cfg, "02 Delta-SCF excited-state relaxation -> E_e(R_e), geometry R_e",
                      [note, seed_info,
                       "OCCUPATIONS: first block spin-up, second block spin-down (%d bands each)"
                       % nbnd]))
    qeio.write_pw_input(
        out(cfg, "03_es_scf_at_gs.in"),
        [("control", control(cfg, "scf", PREFIX["es_gs"])),
         ("system", system(cfg, gs_struct, nbnd, sysx)),
         ("electrons", electrons(cfg, cfg["mixing_beta_es"]))],
        species_lines(cfg), gs_struct, "gamma", occupations=occ,
        header=header(cfg, "03 Delta-SCF at the ground-state geometry -> E_e(R_g) (absorption)",
                      [note]))
    write_pp(cfg, nocc)
    print("  wrote 02_es_relax.in, 03_es_scf_at_gs.in  (%s)" % note)
    print("        %s" % seed_info)


def write_gs_at_es(cfg, es_struct):
    ne = electron_count(cfg, es_struct)
    nocc = ne // 2
    qeio.write_pw_input(
        out(cfg, "04_gs_scf_at_es.in"),
        [("control", control(cfg, "scf", PREFIX["gs_es"])),
         ("system", system(cfg, es_struct, nocc + cfg["nbnd_extra"],
                           dict(xc_block(cfg), occupations="fixed"))),
         ("electrons", electrons(cfg, cfg["mixing_beta_gs"]))],
        species_lines(cfg), es_struct, "gamma",
        header=header(cfg, "04 ground state at the relaxed excited-state geometry -> E_g(R_e) "
                      "(emission)"))
    print("  wrote 04_gs_scf_at_es.in")


def write_pp(cfg, nocc):
    states = hole_electron_states(nocc, cfg["exciton_spin"])
    for name, (k, b) in states.items():
        txt = ("&INPUTPP\n  prefix = '%s'\n  outdir = '%s'\n  filplot = '%s.dat'\n"
               "  plot_num = 7\n  kpoint = %d\n  kband = %d\n  lsign = .false.\n/\n"
               "&PLOT\n  nfile = 1\n  filepp(1) = '%s.dat'\n  weight(1) = 1.0\n"
               "  iflag = 3\n  output_format = 6\n  fileout = '%s.cube'\n/\n"
               % (PREFIX["es"], cfg["outdir"], name, k, b, name, name))
        with open(out(cfg, "05_pp_%s.in" % name), "w", newline="\n") as fh:
            fh.write("! |psi|^2 of the %s state of the relaxed STE (k=%d: %s, band %d)\n"
                     % (name, k, "spin-up" if k == 1 else "spin-down", b) + txt)
    txt = ("&INPUTPP\n  prefix = '%s'\n  outdir = '%s'\n  filplot = 'spin.dat'\n"
           "  plot_num = 6\n/\n&PLOT\n  nfile = 1\n  filepp(1) = 'spin.dat'\n"
           "  weight(1) = 1.0\n  iflag = 3\n  output_format = 6\n  fileout = 'spin.cube'\n/\n"
           % (PREFIX["es"], cfg["outdir"]))
    with open(out(cfg, "05_pp_spin.in"), "w", newline="\n") as fh:
        fh.write("! spin density n_up - n_down of the relaxed STE\n" + txt)
    print("  wrote 05_pp_hole.in, 05_pp_electron.in, 05_pp_spin.in")


# =============================================================================
def load_config(path, base):
    """
    Read a config file (a Python dict literal, comments allowed; parsed with
    ast.literal_eval, so nothing in it is executed) and merge it into `base`.
    Unknown keys are an error, so typos do not pass silently.
    """
    import ast
    with open(path, "r") as fh:
        try:
            user = ast.literal_eval(fh.read())
        except (ValueError, SyntaxError) as exc:
            raise SystemExit("cannot parse config file %s: %s" % (path, exc))
    if not isinstance(user, dict):
        raise SystemExit("config file %s must contain one dict { ... }" % path)
    cfg = dict(base)
    bad = sorted(k for k in user if k not in base)
    if bad:
        raise SystemExit("unknown key(s) in %s: %s\nvalid keys: %s"
                         % (path, ", ".join(bad), ", ".join(sorted(base))))
    for k, v in user.items():
        d = base[k]
        if isinstance(d, dict):                    # pseudos: merge per element
            if not isinstance(v, dict) or not set(v) <= set(d):
                raise SystemExit("%s must be a dict with keys from %s" % (k, sorted(d)))
            cfg[k] = dict(d, **v)
        elif isinstance(d, tuple):
            cfg[k] = tuple(v)
        elif isinstance(d, float) and isinstance(v, int) and not isinstance(v, bool):
            cfg[k] = float(v)
        else:
            cfg[k] = v
    return cfg


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["all", "prim", "gs", "es", "gs-at-es"])
    ap.add_argument("--gs-out", help="pw.x output of 01_gs_relax (for step es)")
    ap.add_argument("--es-out", help="pw.x output of 02_es_relax (for step gs-at-es)")
    ap.add_argument("--start-from",
                    help="step es: take the starting STE geometry for 02 from this pw.x "
                         "output (e.g. a PBE 02_es_relax.out or a timed-out run)")
    ap.add_argument("--functional", choices=["pbe", "pbe0", "hse"])
    ap.add_argument("--exx-fraction", type=float)
    ap.add_argument("--spin", choices=["triplet", "mixed"], dest="exciton_spin")
    ap.add_argument("--supercell", choices=sorted(qeio.SUPERCELLS))
    ap.add_argument("--seed-site", choices=["Ag", "Bi", "none"])
    ap.add_argument("--ecutwfc", type=float)
    ap.add_argument("--dir", default=".", help="output directory for the inputs")
    ap.add_argument("--config", help="config file overriding CONFIG (see config_example.cfg); "
                                     "command-line options override the file")
    a = ap.parse_args()

    cfg = load_config(a.config, CONFIG) if a.config else dict(CONFIG)
    if a.config:
        print("  using config file %s" % a.config)
    for k in ("functional", "exx_fraction", "exciton_spin", "supercell", "seed_site", "ecutwfc"):
        v = getattr(a, k)
        if v is not None:
            cfg[k] = v
    cfg["dir"] = a.dir
    os.makedirs(a.dir, exist_ok=True)

    if a.step in ("all", "prim"):
        write_prim(cfg)
    if a.step in ("all", "gs"):
        write_gs(cfg)
    if a.step == "all":
        write_es(cfg, ideal_supercell(cfg), from_relaxed=False)
        print("  (04_gs_scf_at_es.in needs the relaxed STE geometry: run "
              "'make_inputs.py gs-at-es --es-out 02_es_relax.out' after step 02)")
    if a.step == "es":
        start = load_geometry(a.start_from, "start-from") if a.start_from else None
        if a.gs_out:
            write_es(cfg, load_geometry(a.gs_out, "01_gs_relax"), from_relaxed=True,
                     start_struct=start)
        else:
            print("  [warn] no --gs-out given: using the ideal structure")
            write_es(cfg, ideal_supercell(cfg), from_relaxed=False, start_struct=start)
    if a.step == "gs-at-es":
        if not a.es_out:
            raise SystemExit("gs-at-es needs --es-out 02_es_relax.out")
        write_gs_at_es(cfg, load_geometry(a.es_out, "02_es_relax"))


if __name__ == "__main__":
    main()
