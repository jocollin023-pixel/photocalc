"""
structio.py -- read crystal structures for the general Delta-SCF workflow.

Built-in readers (standard library only):
  poscar  : VASP POSCAR / CONTCAR (VASP 5 format, with the element line)
  cif     : CIF with symmetry operations (_symmetry_equiv_pos_as_xyz or
            _space_group_symop_operation_xyz); ordered structures only
  qe-in   : pw.x input with ibrav = 0 (CELL_PARAMETERS + ATOMIC_POSITIONS)
  qe-out  : pw.x output (final geometry; any ibrav)
Any other format is read through ASE (ase.io.read) if ASE is installed.

Optional primitive-cell reduction uses spglib if installed.
"""
import math
import os
import re

import cryst


# --------------------------------------------------------------------------
def guess_format(path):
    name = os.path.basename(path).lower()
    if name.endswith(".cif"):
        return "cif"
    if name.endswith((".vasp", ".poscar")) or name.startswith(("poscar", "contcar")):
        return "poscar"
    if name.endswith((".pwi", ".in")):
        return "qe-in"
    if name.endswith((".pwo", ".out")):
        return "qe-out"
    return "ase"


def read_structure(path, fmt="auto"):
    fmt = guess_format(path) if fmt in (None, "auto") else fmt.lower()
    if fmt == "poscar":
        st = read_poscar(path)
    elif fmt == "cif":
        st = read_cif(path)
    elif fmt == "qe-in":
        st = read_qe_input(path)
    elif fmt == "qe-out":
        st = cryst.parse_pw_output(path)["structure"]
        if st is None:
            raise ValueError("no geometry found in %s" % path)
    elif fmt == "ase":
        st = read_with_ase(path)
    else:
        raise ValueError("unknown structure format '%s'" % fmt)
    return st.wrap()


def read_with_ase(path):
    try:
        from ase.io import read
    except ImportError:
        raise SystemExit("format of %s not recognised by the built-in readers and ASE is "
                         "not installed (pip install ase), or convert it to POSCAR/CIF" % path)
    at = read(path)
    if not all(at.pbc):
        raise SystemExit("%s is not periodic in 3D" % path)
    return cryst.Structure(at.cell.tolist(), at.get_chemical_symbols(),
                          at.get_scaled_positions().tolist())


# --------------------------------------------------------------------------
def read_poscar(path):
    with open(path) as fh:
        lines = [ln.rstrip() for ln in fh if ln.strip() != ""]
    scale = [float(x) for x in lines[1].split()]
    cell = [[float(x) for x in lines[2 + i].split()[:3]] for i in range(3)]
    if len(scale) == 1 and scale[0] < 0:          # negative = target volume
        f = (abs(scale[0]) / abs(cryst.det3(cell))) ** (1.0 / 3.0)
        cell = [[x * f for x in r] for r in cell]
    elif len(scale) == 1:
        cell = [[x * scale[0] for x in r] for r in cell]
    else:
        cell = [[r[k] * scale[k] for k in range(3)] for r in cell]
    tok = lines[5].split()
    if all(t.isdigit() for t in tok):
        raise SystemExit("%s: VASP 4 POSCAR without element line -- add the element "
                         "symbols as line 6" % path)
    elems = [cryst.element(t.split("/")[0].split("_")[0]) for t in tok]
    counts = [int(x) for x in lines[6].split()]
    i = 7
    if lines[i].strip()[0] in "sS":                # selective dynamics
        i += 1
    direct = lines[i].strip()[0] in "dD"
    i += 1
    species, coords = [], []
    for e, n in zip(elems, counts):
        for _ in range(n):
            coords.append([float(x) for x in lines[i].split()[:3]])
            species.append(e)
            i += 1
    st = cryst.Structure(cell, species, [[0, 0, 0]] * len(species))
    if direct:
        st.frac = coords
    else:
        s = scale[0] if len(scale) == 1 and scale[0] > 0 else 1.0
        st.set_cart([[x * s for x in c] for c in coords])
    return st


def write_poscar(path, st, comment=None):
    order = st.species_order()
    st = st.copy().sort_by_species(order)
    comp = st.composition()
    out = [comment or st.formula(reduced=False), "1.0"]
    out += ["  %18.12f %18.12f %18.12f" % tuple(r) for r in st.cell]
    out.append("  " + " ".join(order))
    out.append("  " + " ".join(str(comp[s]) for s in order))
    out.append("Direct")
    out += ["  %16.12f %16.12f %16.12f  %s" % (f[0], f[1], f[2], s)
            for s, f in zip(st.species, st.frac)]
    with open(path, "w", newline="\n") as fh:
        fh.write("\n".join(out) + "\n")


# --------------------------------------------------------------------------
def _cif_tokens(text):
    toks = []
    lines = text.splitlines()
    i = 0
    while i < len(lines):
        ln = lines[i]
        if ln.startswith(";"):                    # multi-line text field
            buf = [ln[1:]]
            i += 1
            while i < len(lines) and not lines[i].startswith(";"):
                buf.append(lines[i])
                i += 1
            toks.append("\n".join(buf))
            i += 1
            continue
        for m in re.finditer(r"'(?:[^']|'(?=\S))*'(?=\s|$)|\"[^\"]*\"|#.*|\S+", ln):
            t = m.group(0)
            if t.startswith("#"):
                break
            if (t[0] == t[-1]) and t[0] in "'\"" and len(t) >= 2:
                t = t[1:-1]
            toks.append(t)
        i += 1
    return toks


def _cif_num(s):
    s = re.sub(r"\(\d+\)$", "", s)
    if s in (".", "?"):
        return None
    return float(s)


def _parse_symop(op):
    """'-x+1/2, y, z' -> function (x,y,z) -> (x',y',z')."""
    op = op.replace(" ", "").lower()
    parts = op.split(",")
    if len(parts) != 3:
        raise ValueError("bad symmetry operation '%s'" % op)
    rows = []
    for p in parts:
        coef = [0.0, 0.0, 0.0]
        const = 0.0
        for sign, term in re.findall(r"([+-]?)([^+-]+)", p):
            sg = -1.0 if sign == "-" else 1.0
            m = re.match(r"^(\d*\.?\d*(?:/\d+)?)\*?([xyz])$", term)
            if m:
                c = m.group(1)
                val = 1.0 if c == "" else (float(c.split("/")[0]) / float(c.split("/")[1])
                                           if "/" in c else float(c))
                coef["xyz".index(m.group(2))] += sg * val
            else:
                if "/" in term:
                    a, b = term.split("/")
                    const += sg * float(a) / float(b)
                else:
                    const += sg * float(term)
        rows.append((coef, const))
    return lambda v: [sum(c[k] * v[k] for k in range(3)) + t for c, t in rows]


def read_cif(path):
    with open(path, errors="ignore") as fh:
        toks = _cif_tokens(fh.read())
    tags, loops = {}, []
    i = 0
    while i < len(toks):
        t = toks[i]
        if t.lower() == "loop_":
            i += 1
            names = []
            while i < len(toks) and toks[i].startswith("_"):
                names.append(toks[i].lower())
                i += 1
            vals = []
            while (i < len(toks) and not toks[i].startswith("_")
                   and toks[i].lower() not in ("loop_",) and not toks[i].lower().startswith("data_")):
                vals.append(toks[i])
                i += 1
            n = len(names)
            loops.append({nm: vals[k::n] for k, nm in enumerate(names)})
            continue
        if t.startswith("_") and i + 1 < len(toks):
            tags[t.lower()] = toks[i + 1]
            i += 2
            continue
        if t.lower().startswith("data_") and tags:
            break                                   # first data block only
        i += 1

    par = [_cif_num(tags["_cell_length_%s" % x]) for x in "abc"]
    ang = [_cif_num(tags["_cell_angle_%s" % x]) for x in ("alpha", "beta", "gamma")]
    cell = cryst.cell_from_parameters(*(par + ang))

    site = next((lp for lp in loops if "_atom_site_fract_x" in lp), None)
    if site is None:
        raise SystemExit("%s: no _atom_site_fract_x loop (Cartesian CIFs are not supported)"
                         % path)
    labels = site.get("_atom_site_type_symbol") or site.get("_atom_site_label")
    occ = site.get("_atom_site_occupancy")
    if occ and any((_cif_num(o) or 1.0) < 0.999 for o in occ):
        raise SystemExit("%s has partial occupancies -- build an ordered model first" % path)

    ops_raw = None
    for key in ("_space_group_symop_operation_xyz", "_symmetry_equiv_pos_as_xyz"):
        for lp in loops:
            if key in lp:
                ops_raw = lp[key]
        if ops_raw is None and key in tags:
            ops_raw = [tags[key]]
    ops = [_parse_symop(o) for o in (ops_raw or ["x,y,z"])]

    species, frac = [], []
    for lab, x, y, z in zip(labels, site["_atom_site_fract_x"], site["_atom_site_fract_y"],
                            site["_atom_site_fract_z"]):
        el = cryst.element(lab)
        p0 = [_cif_num(x), _cif_num(y), _cif_num(z)]
        for op in ops:
            p = [c - math.floor(c) for c in op(p0)]
            dup = False
            for s2, f2 in zip(species, frac):
                d = [p[k] - f2[k] for k in range(3)]
                d = [v - round(v) for v in d]
                if max(abs(v) for v in d) < 1e-3:
                    dup = True
                    if s2 != el:
                        raise SystemExit("%s: two different elements on one site" % path)
                    break
            if not dup:
                species.append(el)
                frac.append(p)
    st = cryst.Structure(cell, species, frac)
    return st.sort_by_species()


# --------------------------------------------------------------------------
def read_qe_input(path):
    with open(path) as fh:
        text = fh.read()
    low = text.lower()
    m = re.search(r"ibrav\s*=\s*(-?\d+)", low)
    if m and int(m.group(1)) != 0:
        raise SystemExit("%s: only ibrav = 0 is supported by the built-in reader; run pw.x "
                         "once and use its output (qe-out), or convert with ASE" % path)
    nat = int(re.search(r"nat\s*=\s*(\d+)", low).group(1))
    lines = text.splitlines()
    alat_ang = None
    m = re.search(r"celldm\(1\)\s*=\s*([0-9.eEdD+-]+)", low)
    if m:
        alat_ang = float(m.group(1).replace("d", "e")) * cryst.BOHR_TO_ANG
    m = re.search(r"(?<![a-z_])a\s*=\s*([0-9.eEdD+-]+)", low)
    if m and alat_ang is None:
        alat_ang = float(m.group(1).replace("d", "e"))
    cell = species = coords = None
    unit_pos = "alat"
    for i, ln in enumerate(lines):
        s = ln.strip().lower()
        if s.startswith("cell_parameters"):
            unit = "angstrom" if "angstrom" in s else "bohr" if "bohr" in s else "alat"
            cell = [[float(x.replace("d", "e").replace("D", "e")) for x in lines[i + k].split()[:3]]
                    for k in (1, 2, 3)]
            f = {"angstrom": 1.0, "bohr": cryst.BOHR_TO_ANG}.get(unit, alat_ang)
            if f is None:
                raise SystemExit("%s: CELL_PARAMETERS alat needs celldm(1) or A" % path)
            cell = [[x * f for x in r] for r in cell]
        if s.startswith("atomic_positions"):
            unit_pos = ("crystal" if "crystal" in s else "angstrom" if "angstrom" in s
                        else "bohr" if "bohr" in s else "alat")
            species, coords = [], []
            k = i + 1
            while len(species) < nat:
                t = lines[k].split()
                k += 1
                if not t or t[0].startswith(("!", "#")):
                    continue
                species.append(cryst.element(t[0]))
                coords.append([float(x.replace("d", "e").replace("D", "e")) for x in t[1:4]])
    if cell is None or species is None:
        raise SystemExit("%s: CELL_PARAMETERS / ATOMIC_POSITIONS not found" % path)
    st = cryst.Structure(cell, species, [[0, 0, 0]] * nat)
    if unit_pos == "crystal":
        st.frac = coords
    else:
        f = {"angstrom": 1.0, "bohr": cryst.BOHR_TO_ANG, "alat": alat_ang}[unit_pos]
        st.set_cart([[x * f for x in c] for c in coords])
    return st


# --------------------------------------------------------------------------
def to_primitive(st, symprec=1e-3):
    """Primitive cell via spglib (if installed); otherwise returns st unchanged."""
    try:
        import spglib
    except ImportError:
        print("  [note] spglib not installed: using the cell as given (pip install spglib "
              "to reduce conventional cells to primitive)")
        return st, None
    nums = [cryst.SYMBOLS.index(s) + 1 for s in st.species]
    cell = (st.cell, st.frac, nums)
    ds = spglib.get_symmetry_dataset(cell, symprec=symprec)
    sg = None
    if ds is not None:
        sg = "%s (%d)" % (getattr(ds, "international", None) or ds["international"],
                          getattr(ds, "number", None) or ds["number"])
    prim = spglib.find_primitive(cell, symprec=symprec)
    if prim is None:
        return st, sg
    lat, pos, z = prim
    out = cryst.Structure([list(map(float, r)) for r in lat],
                         [cryst.SYMBOLS[int(n) - 1] for n in z],
                         [list(map(float, p)) for p in pos])
    return out.wrap().sort_by_species(st.species_order()), sg
