"""
vasp_io.py -- VASP helpers for the Delta-SCF exciton workflow.

  * POTCAR: recommended PAW labels, reading ZVAL / ENMAX / TITEL, assembly
  * INCAR and KPOINTS writers (INCAR "n*value" repeat syntax for FERWE/FERDO)
  * OUTCAR / OSZICAR parser (energy, convergence, NELECT, NBANDS, magnetisation)
  * EIGENVAL parser (ISPIN = 1, 2 and noncollinear) and band edges
  * reading the final geometry of a step directory (CONTCAR, else POSCAR)

POTCAR files are licensed by the VASP Software GmbH: they are never shipped with
this project. Point "potcar_dir" (or $VASP_POTCAR_DIR) at your own potpaw_PBE.

Only the Python standard library is used.
"""
import os
import re

import cryst
import structio

# Recommended PAW potentials (VASP wiki, "Available pseudopotentials", PBE.54/64).
# Override any element with the config key "potcar", e.g. {"Pb": "Pb"}.
RECOMMENDED_POTCAR = {
    "H": "H", "He": "He", "Li": "Li_sv", "Be": "Be", "B": "B", "C": "C", "N": "N",
    "O": "O", "F": "F", "Ne": "Ne", "Na": "Na_pv", "Mg": "Mg", "Al": "Al", "Si": "Si",
    "P": "P", "S": "S", "Cl": "Cl", "Ar": "Ar", "K": "K_sv", "Ca": "Ca_sv", "Sc": "Sc_sv",
    "Ti": "Ti_sv", "V": "V_sv", "Cr": "Cr_pv", "Mn": "Mn_pv", "Fe": "Fe", "Co": "Co",
    "Ni": "Ni", "Cu": "Cu", "Zn": "Zn", "Ga": "Ga_d", "Ge": "Ge_d", "As": "As", "Se": "Se",
    "Br": "Br", "Kr": "Kr", "Rb": "Rb_sv", "Sr": "Sr_sv", "Y": "Y_sv", "Zr": "Zr_sv",
    "Nb": "Nb_sv", "Mo": "Mo_sv", "Tc": "Tc_pv", "Ru": "Ru_pv", "Rh": "Rh_pv", "Pd": "Pd",
    "Ag": "Ag", "Cd": "Cd", "In": "In_d", "Sn": "Sn_d", "Sb": "Sb", "Te": "Te", "I": "I",
    "Xe": "Xe", "Cs": "Cs_sv", "Ba": "Ba_sv", "La": "La", "Ce": "Ce", "Pr": "Pr_3",
    "Nd": "Nd_3", "Pm": "Pm_3", "Sm": "Sm_3", "Eu": "Eu_2", "Gd": "Gd_3", "Tb": "Tb_3",
    "Dy": "Dy_3", "Ho": "Ho_3", "Er": "Er_3", "Tm": "Tm_3", "Yb": "Yb_2", "Lu": "Lu_3",
    "Hf": "Hf_pv", "Ta": "Ta_pv", "W": "W_sv", "Re": "Re", "Os": "Os", "Ir": "Ir",
    "Pt": "Pt", "Au": "Au", "Hg": "Hg", "Tl": "Tl_d", "Pb": "Pb_d", "Bi": "Bi_d",
    "Po": "Po_d", "At": "At", "Rn": "Rn", "Fr": "Fr_sv", "Ra": "Ra_sv", "Ac": "Ac",
    "Th": "Th", "Pa": "Pa", "U": "U", "Np": "Np", "Pu": "Pu",
}

D_ELEMENTS = set("Sc Ti V Cr Mn Fe Co Ni Cu Zn Y Zr Nb Mo Tc Ru Rh Pd Ag Cd "
                 "Hf Ta W Re Os Ir Pt Au Hg".split())
F_ELEMENTS = set("La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu "
                 "Ac Th Pa U Np Pu".split())


# =============================================================================
# POTCAR
# =============================================================================
def read_potcar(path):
    """All entries of a (possibly concatenated) POTCAR: titel, zval, enmax, lexch."""
    out = []
    cur = None
    with open(path, errors="replace") as fh:
        for ln in fh:
            if "TITEL" in ln:
                cur = {"titel": ln.split("=", 1)[1].strip(), "zval": None, "enmax": None,
                       "lexch": None}
                out.append(cur)
            elif cur is None:
                continue
            elif cur["zval"] is None and re.search(r"\bZVAL\s*=", ln):
                cur["zval"] = float(re.search(r"ZVAL\s*=\s*([-\d.]+)", ln).group(1))
            elif cur["enmax"] is None and re.search(r"\bENMAX\s*=", ln):
                cur["enmax"] = float(re.search(r"ENMAX\s*=\s*([-\d.]+)", ln).group(1))
            elif cur["lexch"] is None and re.search(r"\bLEXCH\s*=", ln):
                cur["lexch"] = ln.split("=", 1)[1].split()[0]
    return out


def select_potcars(cfg, elements):
    """
    For every element: {"label", "path" (or None), "zval", "enmax", "titel"}.
    POTCAR files are looked up as <potcar_dir>/<label>/POTCAR. Without a file,
    "zval" must be given in the config (and "encut" for the cutoff).
    """
    kinds = {}
    root = cfg["potcar_dir"]
    missing = []
    for el in elements:
        label = cfg["potcar"].get(el, RECOMMENDED_POTCAR.get(el, el))
        path = os.path.join(root, label, "POTCAR") if root else None
        k = {"label": label, "path": None, "zval": None, "enmax": None, "titel": None}
        if path and os.path.isfile(path):
            ent = read_potcar(path)
            if not ent or ent[0]["zval"] is None:
                raise SystemExit("cannot read ZVAL from %s" % path)
            k.update(path=os.path.abspath(path), zval=ent[0]["zval"], enmax=ent[0]["enmax"],
                     titel=ent[0]["titel"])
            if ent[0]["lexch"] not in (None, "PE"):
                print("  [WARNING] %s: LEXCH = %s (not a PBE potential)" % (path, ent[0]["lexch"]))
        else:
            missing.append("%s (%s)" % (el, path or "potcar_dir not set"))
        if el in cfg["zval"]:
            if k["zval"] is not None and abs(k["zval"] - cfg["zval"][el]) > 1e-6:
                print("  [WARNING] %s: config zval %s differs from POTCAR ZVAL %s -- using the POTCAR"
                      % (el, cfg["zval"][el], k["zval"]))
            else:
                k["zval"] = float(cfg["zval"][el])
        if k["zval"] is None:
            raise SystemExit("element %s: POTCAR %s not found and no 'zval' in the config.\n"
                             "Set potcar_dir (or $VASP_POTCAR_DIR) to your potpaw_PBE folder, or give "
                             "'zval' (and 'encut') to generate inputs without POTCARs." % (el, path))
        kinds[el] = k
    if missing and select_potcars.warn:
        print("  [note] POTCAR not found for: %s -- inputs are written without POTCAR; build it "
              "yourself in the element order of POSCAR" % ", ".join(missing))
        select_potcars.warn = False
    return kinds


select_potcars.warn = True


def write_potcar(path, kinds, order):
    """Concatenate the POTCARs in POSCAR order; returns False if any is missing."""
    if any(kinds[el]["path"] is None for el in order):
        with open(path + ".spec", "w", newline="\n") as fh:
            fh.write("# POTCAR to assemble (in this order):\n")
            fh.write("\n".join("%s  %s" % (el, kinds[el]["label"]) for el in order) + "\n")
        return False
    with open(path, "w", newline="\n") as out:
        for el in order:
            with open(kinds[el]["path"], errors="replace") as fh:
                out.write(fh.read())
    return True


def lmaxmix(elements):
    if any(e in F_ELEMENTS for e in elements):
        return 6
    if any(e in D_ELEMENTS for e in elements):
        return 4
    return None


# =============================================================================
# INCAR / KPOINTS
# =============================================================================
def _ival(v):
    if isinstance(v, bool):
        return ".TRUE." if v else ".FALSE."
    if isinstance(v, float):
        return ("%.10g" % v).upper() if abs(v) >= 1e-3 or v == 0 else ("%.3E" % v)
    if isinstance(v, (list, tuple)):
        return " ".join(_ival(x) for x in v)
    return str(v)


def repeat_list(values):
    """[1,1,1,0,0] -> '3*1.0 2*0.0' (INCAR repeat syntax)."""
    out, i = [], 0
    while i < len(values):
        j = i
        while j < len(values) and values[j] == values[i]:
            j += 1
        out.append("%d*%.1f" % (j - i, values[i]))
        i = j
    return " ".join(out)


def write_incar(path, items, header=()):
    """items: list of (TAG, value[, comment]) or a raw string line (section title)."""
    lines = ["# " + h for h in header]
    for it in items:
        if isinstance(it, str):
            lines.append("" if not it else "\n# ---- %s" % it)
            continue
        tag, val = it[0], it[1]
        if val is None:
            continue
        s = "%-10s = %s" % (tag, _ival(val))
        if len(it) > 2 and it[2]:
            s = "%-34s ! %s" % (s, it[2])
        lines.append(s)
    with open(path, "w", newline="\n") as fh:
        fh.write("\n".join(lines).lstrip("\n") + "\n")


def write_kpoints(path, mesh=None):
    if mesh is None:
        text = "Gamma point only\n0\nGamma\n1 1 1\n0 0 0\n"
    else:
        text = "Gamma-centred %dx%dx%d\n0\nGamma\n%d %d %d\n0 0 0\n" % (tuple(mesh) * 2)
    with open(path, "w", newline="\n") as fh:
        fh.write(text)


# =============================================================================
# outputs
# =============================================================================
def _num(s):
    try:
        return float(s)
    except ValueError:
        return None


def parse_outcar(path):
    res = {"path": path, "energy_ev": None, "toten_ev": None, "job_done": False,
           "relax_converged": False, "scf_failed": False, "nelect": None, "nbands": None,
           "ispin": None, "noncollinear": False, "nelm": None, "nsw": None, "mag": None,
           "local_mag": None, "n_ionic": 0, "structure": None}
    if not os.path.exists(path):
        return res
    max_iter = {}
    cur_ion = 0
    local, mag_block = None, False
    with open(path, errors="replace") as fh:
        lines = fh.readlines()
    i = 0
    while i < len(lines):
        ln = lines[i]
        if "energy(sigma->0)" in ln:
            m = re.search(r"energy\(sigma->0\)\s*=\s*(-?[\d.]+(?:[Ee][-+]?\d+)?)", ln)
            if m:
                res["energy_ev"] = float(m.group(1))
        elif "free  energy   TOTEN" in ln:
            res["toten_ev"] = _num(ln.split("=")[1].split()[0])
        elif "General timing and accounting" in ln:
            res["job_done"] = True
        elif "reached required accuracy" in ln:
            res["relax_converged"] = True
        elif "self-consistency was not achieved" in ln:
            res["scf_failed"] = True
        elif re.search(r"^\s*NELECT\s*=", ln):
            res["nelect"] = _num(ln.split("=")[1].split()[0])
        elif "NBANDS=" in ln and res["nbands"] is None:
            res["nbands"] = int(ln.split("NBANDS=")[1].split()[0])
        elif re.search(r"^\s*ISPIN\s*=", ln):
            res["ispin"] = int(ln.split("=")[1].split()[0])
        elif re.search(r"^\s*LNONCOLLINEAR\s*=", ln):
            res["noncollinear"] = ln.split("=")[1].split()[0].upper().startswith("T")
        elif re.search(r"^\s*NELM\s*=", ln):
            res["nelm"] = int(ln.split("=")[1].split(";")[0].split()[0])
        elif re.search(r"^\s*NSW\s*=", ln):
            res["nsw"] = int(ln.split("=")[1].split()[0])
        elif "Iteration" in ln and "(" in ln:
            m = re.search(r"Iteration\s+(\d+)\s*\(\s*(\d+)\)", ln)
            if m:
                cur_ion = int(m.group(1))
                max_iter[cur_ion] = max(max_iter.get(cur_ion, 0), int(m.group(2)))
        elif "number of electron" in ln and "magnetization" in ln:
            parts = ln.split("magnetization")[1].split()
            if parts:
                res["mag"] = [float(x) for x in parts[:3] if _num(x) is not None]
        elif ln.strip().startswith("magnetization (x)"):
            mag_block = True
            local = []
        elif mag_block:
            t = ln.split()
            if t and t[0].isdigit():
                local.append(float(t[-1]))
            elif t and t[0] == "tot":
                res["local_mag"] = local
                mag_block = False
        i += 1
    res["n_ionic"] = len(max_iter)
    if res["nelm"] and any(v >= res["nelm"] for v in max_iter.values()):
        res["scf_failed"] = True
    if res["mag"] is not None and len(res["mag"]) == 1:
        res["mag"] = res["mag"][0]
    return res


def parse_oszicar(path):
    """Last F/E0 line: {'F', 'E0', 'mag'} (mag None if not spin-polarised)."""
    out = None
    if not os.path.exists(path):
        return None
    with open(path, errors="replace") as fh:
        for ln in fh:
            if " F=" in ln and "E0=" in ln:
                m = re.search(r"F=\s*(\S+)\s+E0=\s*(\S+)", ln)
                g = re.search(r"mag=\s*(.+)$", ln)
                out = {"F": _num(m.group(1)), "E0": _num(m.group(2)),
                       "mag": [float(x) for x in g.group(1).split()] if g else None}
    return out


def parse_eigenval(path):
    """
    EIGENVAL -> {"ispin", "nelect", "kpoints" (reduced), "weights",
                 "eig": [k][spin][band], "occ": [k][spin][band]}
    Noncollinear runs look like ISPIN = 1 (one channel, single occupancy).
    """
    with open(path) as fh:
        lines = fh.read().splitlines()
    ispin = int(lines[0].split()[3])
    nelect, nk, nb = [int(float(x)) for x in lines[5].split()[:3]]
    res = {"ispin": ispin, "nelect": nelect, "kpoints": [], "weights": [], "eig": [], "occ": []}
    i = 6
    for _ in range(nk):
        while not lines[i].strip():
            i += 1
        t = lines[i].split()
        res["kpoints"].append([float(x) for x in t[:3]])
        res["weights"].append(float(t[3]))
        i += 1
        eig = [[] for _ in range(ispin)]
        occ = [[] for _ in range(ispin)]
        for _ in range(nb):
            t = lines[i].split()
            for s in range(ispin):
                eig[s].append(float(t[1 + s]))
                if len(t) >= 1 + 2 * ispin:
                    occ[s].append(float(t[1 + ispin + s]))
            i += 1
        res["eig"].append(eig)
        res["occ"].append(occ)
    return res


def band_edges_eigenval(ev, noncollinear=False):
    """Band edges of a non-spin-polarised (or noncollinear) EIGENVAL."""
    if ev["ispin"] != 1:
        raise SystemExit("band edges need a non-spin-polarised EIGENVAL (step 00)")
    nocc = ev["nelect"] if noncollinear else ev["nelect"] // 2
    res = {"bands": [(k, e[0]) for k, e in zip(ev["kpoints"], ev["eig"])],
           "k_red": ev["kpoints"], "lsda": False}
    return cryst.band_edges(res, nocc)


def is_noncollinear_run(directory):
    o = parse_outcar(os.path.join(directory, "OUTCAR"))
    if o["nelect"] is not None or o["noncollinear"]:
        return o["noncollinear"]
    incar = os.path.join(directory, "INCAR")
    if os.path.exists(incar):
        with open(incar) as fh:
            return bool(re.search(r"^\s*LSORBIT\s*=\s*\.?T", fh.read(), re.M | re.I))
    return False


def read_step(directory, need_relax=False):
    """OUTCAR results of a step directory + its final geometry (CONTCAR or POSCAR)."""
    res = parse_outcar(os.path.join(directory, "OUTCAR"))
    res["oszicar"] = parse_oszicar(os.path.join(directory, "OSZICAR"))
    res["label"] = directory
    for name in ("CONTCAR", "POSCAR"):
        p = os.path.join(directory, name)
        if os.path.exists(p) and os.path.getsize(p) > 0:
            try:
                res["structure"] = structio.read_poscar(p)
                res["structure_file"] = p
                break
            except (IndexError, ValueError):
                continue
    if need_relax and res.get("structure_file", "").endswith("POSCAR"):
        print("  [warn] %s: no CONTCAR -- using the starting POSCAR" % directory)
    return res


def check_step(res, label, need_relax=False):
    ok = True
    if res["energy_ev"] is None:
        print("  [ERROR] %s: no energy(sigma->0) in %s" % (label, res["path"]))
        return False
    if not res["job_done"]:
        print("  [warn] %s: 'General timing and accounting' missing -- run unfinished?" % label)
        ok = False
    if res["scf_failed"]:
        print("  [warn] %s: an electronic SCF reached NELM without converging" % label)
        ok = False
    if need_relax and not res["relax_converged"]:
        print("  [warn] %s: 'reached required accuracy' missing -- relaxation not converged, "
              "using the last geometry" % label)
        ok = False
    return ok
