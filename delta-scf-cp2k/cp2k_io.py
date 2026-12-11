"""
cp2k_io.py -- CP2K-specific helpers for the Delta-SCF workflow.

  * read_library / select_kinds : parse CP2K basis-set and GTH potential files and
    pick, for every element, a basis + potential with the same valence (q) and,
    for hybrids with ADMM, an auxiliary fitting basis
  * Section / write_input       : write CP2K inputs from nested Python objects
  * parse_cp2k_output           : energies, convergence flags, final geometry
  * read_inp_structure          : cell + coordinates from a CP2K input we wrote
  * read_xyz_last_frame         : last frame of PROJECT-pos-1.xyz
  * parse_band_structure        : *.bs band-structure file -> eigenvalues per k

Standard library only.
"""
import os
import re

import cryst

HARTREE_TO_EV = 27.211386245988


# =============================================================================
# basis-set / potential libraries
# =============================================================================
def _entries(path):
    """Yield (element, [names], following_lines) for every entry of a CP2K
    BASIS or POTENTIAL file (an entry starts with an element symbol in column 1)."""
    with open(path, errors="ignore") as fh:
        lines = fh.read().splitlines()
    for i, ln in enumerate(lines):
        if not ln or ln[0] in " \t#!" or not ln[0].isalpha():
            continue
        tok = ln.split()
        if len(tok) < 2:
            continue
        try:
            el = cryst.element(tok[0])
        except ValueError:
            continue
        if el.lower() != tok[0].lower():
            continue
        yield el, tok[1:], lines[i + 1:i + 3]


def read_library(data_dir, files, kind):
    """kind = 'basis'     -> {el: [([names], file), ...]}
       kind = 'potential' -> {el: [([names], zval), ...]}"""
    out = {}
    for f in files:
        path = f if os.path.isabs(f) else os.path.join(data_dir, f)
        if not os.path.exists(path):
            continue
        for el, names, nxt in _entries(path):
            if kind == "potential":
                try:
                    z = sum(int(x) for x in nxt[0].split())
                except (ValueError, IndexError):
                    continue
                out.setdefault(el, []).append((names, z))
            else:
                out.setdefault(el, []).append((names, f))
    return out


def _qnum(name):
    m = re.search(r"-q(\d+)$", name, re.I)
    return int(m.group(1)) if m else None


def _strip_q(name):
    return re.sub(r"-Q\d+$", "", name.upper())


def _pick_basis(el, bases, cand_pots, pot, preference):
    """First basis matching a preference pattern whose valence (-qN alias) has a
    GTH potential; returns (basis_name, potential_name, basis_file)."""
    for pat in preference:
        for names, f in bases.get(el, []):
            match = [n for n in names if _strip_q(n) == pat.upper()]
            for n in sorted(match, key=lambda n: _qnum(n) is None):   # -qN aliases first
                q = _qnum(n)
                if pot is not None:
                    if q is None or _qnum(pot) == q:
                        return n, pot, f
                    continue
                same_q = [p for p in cand_pots if q is None or _qnum(p) == q]
                if same_q:
                    return n, sorted(same_q, key=lambda p: _qnum(p) or 0)[0], f
    return None, pot, None


def select_kinds(cfg, elements):
    """
    Returns {el: {"basis", "potential", "aux", "zval", "basis_file"}}.
    Explicit cfg['basis'] / cfg['potential'] / cfg['admm_basis'] / cfg['zval']
    entries win; otherwise the libraries in cfg['data_dir'] are searched in
    preference order, keeping basis, potential and ADMM basis at the same q.
    """
    pots = read_library(cfg["data_dir"], [cfg["potential_file"]], "potential")
    bases = read_library(cfg["data_dir"], cfg["basis_files"], "basis")
    aux = (read_library(cfg["data_dir"], [cfg["admm_basis_file"]], "basis")
           if cfg["admm_basis_file"] else {})
    pref = cfg["potential_prefix"].upper()
    out = {}
    for el in elements:
        cand = {}
        for names, z in pots.get(el, []):
            for n in names:
                if n.upper().startswith(pref + "-Q") or n.upper() == pref:
                    cand[n] = z
        pot = cfg["potential"].get(el)
        basis = cfg["basis"].get(el)
        if basis is None:
            basis, pot, bfile = _pick_basis(el, bases, cand, pot, cfg["basis_preference"])
        else:
            bfile = next((f for names, f in bases.get(el, []) if basis in names), None)
        if pot is None and cand:
            pot = sorted(cand, key=lambda p: _qnum(p) or 0)[0]
        zval = cfg["zval"].get(el)
        if zval is None and pot is not None:
            zval = cand.get(pot, _qnum(pot))     # electron line of the file, else -qN
        auxb = cfg["admm_basis"].get(el)
        if auxb is None and aux:
            q = _qnum(pot) if pot else None
            for pat in cfg["admm_preference"]:
                for names, _f in aux.get(el, []):
                    for n in names:
                        if _strip_q(n) == pat.upper() and _qnum(n) in (None, q):
                            auxb = n
                            break
                    if auxb:
                        break
                if auxb:
                    break
        missing = [k for k, v in (("basis", basis), ("potential", pot), ("zval", zval)) if v is None]
        if missing:
            raise SystemExit("element %s: no %s found -- check data_dir (%s), basis_files, "
                             "potential_file, or set 'basis'/'potential'/'zval' explicitly"
                             % (el, "/".join(missing), cfg["data_dir"]))
        out[el] = {"basis": basis, "potential": pot, "aux": auxb, "zval": int(zval),
                   "basis_file": bfile}
    return out


# =============================================================================
# input writer
# =============================================================================
class Section:
    """CP2K input section: Section('DFT', [('UKS', True), Section('MGRID', ...)], param=None).
    Items are (keyword, value) pairs, sub-Sections, or raw text strings."""

    def __init__(self, name, items=(), param=None):
        self.name, self.items, self.param = name.upper(), list(items), param

    def add(self, *items):
        self.items.extend(i for i in items if i is not None)
        return self

    def render(self, indent=0):
        pad = "  " * indent
        out = ["%s&%s" % (pad, self.name) + ("" if self.param is None else " %s" % _val(self.param))]
        for it in self.items:
            if it is None:
                continue
            if isinstance(it, Section):
                out.append(it.render(indent + 1))
            elif isinstance(it, str):
                out.extend(pad + "  " + ln for ln in it.strip("\n").split("\n"))
            else:
                k, v = it
                if v is None:
                    continue
                out.append("%s  %s %s" % (pad, k, _val(v)))
        out.append("%s&END %s" % (pad, self.name))
        return "\n".join(out)


def _val(v):
    if isinstance(v, bool):
        return "T" if v else "F"
    if isinstance(v, float):
        return ("%.12g" % v).upper()
    if isinstance(v, (list, tuple)):
        return " ".join(_val(x) for x in v)
    return str(v)


def write_input(path, sections, header=None):
    out = []
    if header:
        out += ["# " + ln if ln else "#" for ln in header.strip("\n").split("\n")]
        out.append("")
    out += [s.render() for s in sections]
    with open(path, "w", newline="\n") as fh:
        fh.write("\n".join(out) + "\n")


def subsys(structure, kinds, cfg, use_aux):
    cell = Section("CELL", ["A %18.12f %18.12f %18.12f" % tuple(structure.cell[0]),
                            "B %18.12f %18.12f %18.12f" % tuple(structure.cell[1]),
                            "C %18.12f %18.12f %18.12f" % tuple(structure.cell[2]),
                            ("PERIODIC", "XYZ")])
    coord_lines = "\n".join("%-3s %16.10f %16.10f %16.10f" % ((s,) + tuple(c))
                            for s, c in zip(structure.species, structure.cart()))
    ks = []
    for el in structure.species_order():
        k = kinds[el]
        items = [("BASIS_SET", k["basis"])]
        if use_aux:
            if not k["aux"]:
                raise SystemExit("no ADMM auxiliary basis for %s: set admm_basis or use_admm False" % el)
            items.append(("BASIS_SET", "AUX_FIT %s" % k["aux"]))
        items.append(("POTENTIAL", k["potential"]))
        if el in cfg["masses"]:
            items.append(("MASS", float(cfg["masses"][el])))
        ks.append(Section("KIND", items, param=el))
    return Section("SUBSYS", [cell, Section("COORD", [coord_lines])] + ks)


# =============================================================================
# output / structure readers
# =============================================================================
_num = r"[-+]?\d*\.?\d+(?:[EeDd][-+]?\d+)?"


def read_inp_structure(path):
    """Cell (&CELL A/B/C in Angstrom) and &COORD block of a CP2K input written here."""
    with open(path, errors="ignore") as fh:
        lines = fh.read().splitlines()
    cell = {}
    species, cart = [], []
    in_cell = in_coord = False
    for ln in lines:
        s = ln.strip()
        u = s.upper()
        if u.startswith("&CELL"):
            in_cell = True
            continue
        if u.startswith("&END CELL"):
            in_cell = False
            continue
        if u.startswith("&COORD"):
            in_coord = True
            continue
        if in_coord and u.startswith("&END"):
            in_coord = False
            continue
        if in_cell and u[:2] in ("A ", "B ", "C "):
            cell[u[0]] = [float(x) for x in s.split()[1:4]]
        elif in_coord and s and not s.startswith("#"):
            t = s.split()
            if t[0].upper() in ("SCALED", "UNIT"):
                raise SystemExit("%s: only Cartesian Angstrom &COORD is supported" % path)
            species.append(cryst.element(t[0]))
            cart.append([float(x) for x in t[1:4]])
    if len(cell) != 3 or not species:
        raise SystemExit("%s: &CELL A/B/C or &COORD not found" % path)
    st = cryst.Structure([cell["A"], cell["B"], cell["C"]], species, [[0, 0, 0]] * len(species))
    return st.set_cart(cart)


def read_xyz_last_frame(path):
    with open(path, errors="ignore") as fh:
        lines = fh.read().splitlines()
    frames = []
    i = 0
    while i < len(lines):
        if not lines[i].strip():
            i += 1
            continue
        n = int(lines[i].split()[0])
        frames.append(lines[i + 2:i + 2 + n])
        i += 2 + n
    if not frames:
        raise SystemExit("empty trajectory %s" % path)
    sp, xyz = [], []
    for ln in frames[-1]:
        t = ln.split()
        sp.append(cryst.element(t[0]))
        xyz.append([float(x) for x in t[1:4]])
    return sp, xyz, len(frames)


def parse_cp2k_output(path):
    """
    Returns dict: energy_ha/_ev (last 'ENERGY| Total FORCE_EVAL' value), energies_ha,
    job_done, scf_failed, relax_converged, project, run_type, nelec, gap_ev (list),
    uks, structure (final geometry: trajectory for GEO_OPT, else the matching .inp).
    """
    with open(path, errors="ignore") as fh:
        text = fh.read()
    res = {"path": path}
    E = [float(x) for x in re.findall(
        r"ENERGY\| Total FORCE_EVAL \( QS \) energy \[(?:a\.u\.|hartree)\]:\s*(%s)" % _num, text)]
    res["energies_ha"] = E
    res["energy_ha"] = E[-1] if E else None
    res["energy_ev"] = E[-1] * HARTREE_TO_EV if E else None
    res["job_done"] = "PROGRAM ENDED AT" in text
    res["scf_failed"] = "SCF run NOT converged" in text
    res["relax_converged"] = "GEOMETRY OPTIMIZATION COMPLETED" in text
    m = re.search(r"GLOBAL\| Project name\s+(\S+)", text)
    res["project"] = m.group(1) if m else None
    m = re.search(r"GLOBAL\| Run type\s+(\S+)", text)
    res["run_type"] = m.group(1) if m else None
    m = re.findall(r"Number of electrons:\s+(\d+)", text)
    res["nelec"] = int(m[0]) if m else None
    res["gap_ev"] = [float(x) for x in re.findall(r"HOMO - LUMO gap \[eV\]\s*:\s*(%s)" % _num, text)]
    res["uks"] = "Spin unrestricted" in text
    base = os.path.splitext(path)[0]
    inp = base + ".inp"
    st = None
    if os.path.exists(inp):
        st = read_inp_structure(inp)
        if res["project"]:
            traj = os.path.join(os.path.dirname(path) or ".", "%s-pos-1.xyz" % res["project"])
            if (res["run_type"] or "").upper().startswith("GEO") and os.path.exists(traj):
                sp, xyz, nfr = read_xyz_last_frame(traj)
                if sp != st.species:
                    raise SystemExit("%s: atom order differs from %s" % (traj, inp))
                st.set_cart(xyz)
                res["n_frames"] = nfr
    res["structure"] = st
    return res


def check_output(res, label, need_relax=False):
    ok = True
    if res["energy_ha"] is None:
        print("  [ERROR] %s: no total energy in %s" % (label, res["path"]))
        return False
    if not res["job_done"]:
        print("  [warn] %s: 'PROGRAM ENDED' missing -- run unfinished?" % label)
        ok = False
    if res["scf_failed"]:
        print("  [warn] %s: an SCF run did NOT converge" % label)
        ok = False
    if need_relax and not res["relax_converged"]:
        print("  [warn] %s: GEO_OPT did not report completion -- using the last frame" % label)
        ok = False
    return ok


def parse_band_structure(path, requested=None):
    """
    Parse a CP2K *.bs file -> list of (k_reduced, [eigenvalues eV]) for spin 1.
    Header lines contain 'Point' and 'Spin' (followed by the k coordinates);
    data rows are 'band energy occupation'. If `requested` (the reduced k-points
    given in the input, in order) has the same length as the parsed list, those
    coordinates are used, independent of the units CP2K prints.
    """
    with open(path, errors="ignore") as fh:
        lines = fh.read().splitlines()
    kpts = []
    cur = None
    for ln in lines:
        s = ln.strip()
        if s.startswith("#") and "Point" in s and "Spin" in s:
            spin = re.search(r"Spin\s+(\d+)", s)
            if spin and spin.group(1) != "1":
                cur = None
                continue
            nums = re.findall(_num, s.split(":", 1)[1]) if ":" in s else []
            cur = ([float(x) for x in nums[:3]], [])
            kpts.append(cur)
        elif cur is not None and s and not s.startswith("#"):
            t = s.split()
            if len(t) >= 2:
                try:
                    cur[1].append(float(t[1]))
                except ValueError:
                    pass
    if requested is not None and len(requested) == len(kpts):
        kpts = [(list(k), e) for k, (_, e) in zip(requested, kpts)]
    elif requested is not None:
        print("  [warn] %s: %d k-points parsed, %d requested -- using printed coordinates"
              % (path, len(kpts), len(requested)))
    return kpts


def band_edges_from_bs(kpts, nocc, tol=0.005):
    vb = [(e[nocc - 1], k) for k, e in kpts if len(e) > nocc]
    cb = [(e[nocc], k) for k, e in kpts if len(e) > nocc]
    if not vb:
        return None
    vbm = max(v for v, _ in vb)
    cbm = min(c for c, _ in cb)
    return {"vbm": vbm, "cbm": cbm, "gap": cbm - vbm,
            "k_vbm": [k for v, k in vb if v > vbm - tol],
            "k_cbm": [k for c, k in cb if c < cbm + tol],
            "direct_gap": min(c[0] - v[0] for v, c in zip(vb, cb))}
