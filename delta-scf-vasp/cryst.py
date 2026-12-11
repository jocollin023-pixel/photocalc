"""
cryst.py -- dependency-free crystal helpers for the VASP Delta-SCF workflow
(shared with the Quantum ESPRESSO version, where this module is qeio.py, and
the CP2K version).
The pw.x reader/writer parts are kept so that QE structures and QE band-edge
or SOC runs can be used as input.

  * periodic table (symbols, standard atomic weights)
  * Structure: periodic cell + species + fractional coordinates
  * make_supercell, band-folding test, perpendicular widths
  * write_pw_input  (pw.x input writer, incl. OCCUPATIONS and HUBBARD cards)
  * parse_pw_output (energies, geometries, gaps, Kohn-Sham eigenvalues, k-points)
  * read_upf_zval   (valence charge from UPF files)

Only the Python standard library is used.
"""
import itertools
import math
import os
import re

BOHR_TO_ANG = 0.529177210903
RY_TO_EV = 13.605693122994

# Standard atomic weights (IUPAC, conventional values; mass number of the most
# stable isotope for radioactive elements).
_MASSES = """
H 1.008 He 4.0026 Li 6.94 Be 9.0122 B 10.81 C 12.011 N 14.007 O 15.999 F 18.998
Ne 20.180 Na 22.990 Mg 24.305 Al 26.982 Si 28.085 P 30.974 S 32.06 Cl 35.45
Ar 39.948 K 39.098 Ca 40.078 Sc 44.956 Ti 47.867 V 50.942 Cr 51.996 Mn 54.938
Fe 55.845 Co 58.933 Ni 58.693 Cu 63.546 Zn 65.38 Ga 69.723 Ge 72.630 As 74.922
Se 78.971 Br 79.904 Kr 83.798 Rb 85.468 Sr 87.62 Y 88.906 Zr 91.224 Nb 92.906
Mo 95.95 Tc 98.0 Ru 101.07 Rh 102.91 Pd 106.42 Ag 107.87 Cd 112.41 In 114.82
Sn 118.71 Sb 121.76 Te 127.60 I 126.90 Xe 131.29 Cs 132.91 Ba 137.33 La 138.91
Ce 140.12 Pr 140.91 Nd 144.24 Pm 145.0 Sm 150.36 Eu 151.96 Gd 157.25 Tb 158.93
Dy 162.50 Ho 164.93 Er 167.26 Tm 168.93 Yb 173.05 Lu 174.97 Hf 178.49 Ta 180.95
W 183.84 Re 186.21 Os 190.23 Ir 192.22 Pt 195.08 Au 196.97 Hg 200.59 Tl 204.38
Pb 207.2 Bi 208.98 Po 209.0 At 210.0 Rn 222.0 Fr 223.0 Ra 226.0 Ac 227.0
Th 232.04 Pa 231.04 U 238.03 Np 237.0 Pu 244.0
""".split()
MASSES = {_MASSES[i]: float(_MASSES[i + 1]) for i in range(0, len(_MASSES), 2)}
SYMBOLS = list(MASSES)


def element(label):
    """'Fe1', 'Fe2+', 'fe', 'FE_up' -> 'Fe'. Raises if not an element."""
    m = re.match(r"\s*([A-Za-z]{1,2})", str(label))
    if not m:
        raise ValueError("cannot read an element from '%s'" % label)
    s = m.group(1)
    for cand in (s[:2].capitalize(), s[:1].upper()):
        if cand in MASSES:
            return cand
    raise ValueError("unknown element in label '%s'" % label)


# --------------------------------------------------------------------------
# small 3x3 linear algebra (lists, row vectors)
# --------------------------------------------------------------------------
def det3(m):
    return (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]))


def inv3(m):
    d = det3(m)
    if abs(d) < 1e-12:
        raise ValueError("singular 3x3 matrix")
    c = [[0.0] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            mi = [[m[r][s] for s in range(3) if s != j] for r in range(3) if r != i]
            c[i][j] = (-1) ** (i + j) * (mi[0][0] * mi[1][1] - mi[0][1] * mi[1][0])
    return [[c[j][i] / d for j in range(3)] for i in range(3)]


def matmul(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


def vec_mat(v, m):
    return [sum(v[k] * m[k][j] for k in range(3)) for j in range(3)]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def norm(v):
    return math.sqrt(dot(v, v))


def cell_from_parameters(a, b, c, alpha, beta, gamma):
    """Lattice vectors (rows, A) from a,b,c (A) and angles (deg); a along x."""
    al, be, ga = (math.radians(x) for x in (alpha, beta, gamma))
    va = [a, 0.0, 0.0]
    vb = [b * math.cos(ga), b * math.sin(ga), 0.0]
    cx = c * math.cos(be)
    cy = c * (math.cos(al) - math.cos(be) * math.cos(ga)) / math.sin(ga)
    cz = math.sqrt(max(c * c - cx * cx - cy * cy, 0.0))
    clean = lambda v: [0.0 if abs(x) < 1e-12 else x for x in v]  # noqa: E731
    return [clean(va), clean(vb), clean([cx, cy, cz])]


# --------------------------------------------------------------------------
# Structure
# --------------------------------------------------------------------------
class Structure:
    """cell: lattice vectors as rows (Angstrom); frac: fractional coordinates."""

    def __init__(self, cell, species, frac):
        self.cell = [list(map(float, r)) for r in cell]
        self.species = list(species)
        self.frac = [list(map(float, f)) for f in frac]

    @property
    def nat(self):
        return len(self.species)

    def copy(self):
        return Structure(self.cell, self.species, self.frac)

    def cart(self):
        return [vec_mat(f, self.cell) for f in self.frac]

    def set_cart(self, cart):
        inv = inv3(self.cell)
        self.frac = [vec_mat(c, inv) for c in cart]
        return self

    def wrap(self):
        self.frac = [[x - math.floor(x) for x in f] for f in self.frac]
        self.frac = [[0.0 if abs(x - 1.0) < 1e-10 else x for x in f] for f in self.frac]
        return self

    def volume(self):
        return abs(det3(self.cell))

    def widths(self):
        """Perpendicular widths (A): distance between opposite cell faces."""
        a = self.cell
        v = self.volume()
        return [v / norm(cross(a[(i + 1) % 3], a[(i + 2) % 3])) for i in range(3)]

    def min_image(self, i, j):
        """Shortest Cartesian vector from atom i to atom j (27 images)."""
        df = [self.frac[j][k] - self.frac[i][k] for k in range(3)]
        df = [x - round(x) for x in df]
        best = None
        for n in itertools.product((-1, 0, 1), repeat=3):
            v = vec_mat([df[k] + n[k] for k in range(3)], self.cell)
            d = norm(v)
            if best is None or d < best[0]:
                best = (d, v)
        return best[1]

    def species_order(self):
        out = []
        for s in self.species:
            if s not in out:
                out.append(s)
        return out

    def sort_by_species(self, order=None):
        order = order or self.species_order()
        idx = sorted(range(self.nat), key=lambda i: (order.index(self.species[i]), i))
        self.species = [self.species[i] for i in idx]
        self.frac = [self.frac[i] for i in idx]
        return self

    def composition(self):
        out = {}
        for s in self.species:
            out[s] = out.get(s, 0) + 1
        return out

    def formula(self, reduced=True):
        comp = self.composition()
        g = 0
        for n in comp.values():
            g = math.gcd(g, n)
        g = g if reduced else 1
        return "".join("%s%s" % (s, "" if comp[s] // g == 1 else comp[s] // g)
                       for s in self.species_order())


def make_supercell(prim, M):
    """New lattice vectors A_i = sum_j M_ij a_j (integer 3x3 M)."""
    M = [[int(round(x)) for x in row] for row in M]
    new_cell = matmul([[float(x) for x in r] for r in M], prim.cell)
    Minv = inv3([[float(x) for x in r] for r in M])
    nrep = int(round(abs(det3(M))))
    if nrep < 1:
        raise ValueError("supercell matrix has zero determinant")
    r = max(sum(abs(x) for x in row) for row in M)
    species, frac = [], []
    eps = 1e-8
    for n in itertools.product(range(-r, r + 1), repeat=3):
        for s, f in zip(prim.species, prim.frac):
            g = vec_mat([f[k] + n[k] for k in range(3)], Minv)
            if all(-eps <= x < 1.0 - eps for x in g):
                species.append(s)
                frac.append([max(x, 0.0) for x in g])
    if len(species) != nrep * prim.nat:
        raise RuntimeError("supercell construction failed: %d atoms, expected %d"
                           % (len(species), nrep * prim.nat))
    return Structure(new_cell, species, frac).wrap().sort_by_species(prim.species_order())


def folds_to_gamma(M, k_red, tol=5e-3):
    """k (reduced coords of the primitive reciprocal lattice) folds onto Gamma
    of the supercell M  <=>  M k is an integer vector. pw.x prints k-points with
    4 decimals only, hence the loose tolerance (still << any 1/n spacing)."""
    K = [sum(M[i][j] * k_red[j] for j in range(3)) for i in range(3)]
    return all(abs(x - round(x)) < tol for x in K)


# --------------------------------------------------------------------------
# pseudopotentials
# --------------------------------------------------------------------------
def read_upf_zval(path):
    try:
        with open(path, "r", errors="ignore") as fh:
            head = fh.read(400000)
    except OSError:
        return None
    m = re.search(r'z_valence\s*=\s*"\s*([0-9.EeDd+-]+)', head)
    if not m:
        m = re.search(r"^\s*([0-9.EeDd+-]+)\s+Z valence", head, re.M)
    if m:
        return float(m.group(1).replace("D", "E").replace("d", "e"))
    return None


def upf_is_fully_relativistic(path):
    try:
        with open(path, "r", errors="ignore") as fh:
            head = fh.read(400000)
    except OSError:
        return None
    if re.search(r'relativistic\s*=\s*"\s*full', head, re.I):
        return True
    if re.search(r"has_so\s*=\s*\"?\s*(T|\.true\.|true)", head, re.I):
        return True
    return False


# --------------------------------------------------------------------------
# pw.x input writer
# --------------------------------------------------------------------------
def _fmt(v):
    if isinstance(v, bool):
        return ".true." if v else ".false."
    if isinstance(v, int):
        return str(v)
    if isinstance(v, float):
        s = "%.10g" % v
        if "e" in s:
            mant, ex = s.split("e")
            if "." not in mant:
                mant += ".0"
            return "%sd%s" % (mant, ex)
        return s if "." in s else s + ".0"
    return "'%s'" % v


def write_pw_input(path, namelists, species_lines, structure, kpoints="gamma",
                   occupations=None, hubbard=None, header=None):
    """
    namelists     : list of (NAME, dict); None values are skipped
    species_lines : list of (symbol, mass, upf_filename)
    kpoints       : "gamma" | (n1, n2, n3, s1, s2, s3)
    occupations   : None | list (one block per spin channel) of lists of floats
    hubbard       : None | {"projector": "ortho-atomic", "U": {"Fe-3d": 4.0}, ...}
    """
    out = []
    if header:
        for line in header.strip("\n").split("\n"):
            out.append("! " + line if line else "!")
    for name, d in namelists:
        out.append("&%s" % name.upper())
        for k, v in d.items():
            if v is None:
                continue
            out.append("  %-26s = %s" % (k, _fmt(v)))
        out.append("/")
    out.append("")
    out.append("ATOMIC_SPECIES")
    for s, m, f in species_lines:
        out.append("  %-3s %10.5f  %s" % (s, m, f))
    out.append("")
    out.append("CELL_PARAMETERS angstrom")
    for r in structure.cell:
        out.append("  %18.12f %18.12f %18.12f" % tuple(r))
    out.append("")
    out.append("ATOMIC_POSITIONS crystal")
    for s, f in zip(structure.species, structure.frac):
        out.append("  %-3s %16.12f %16.12f %16.12f" % (s, f[0], f[1], f[2]))
    out.append("")
    if kpoints == "gamma":
        out.append("K_POINTS gamma")
    else:
        out.append("K_POINTS automatic")
        out.append("  %d %d %d  %d %d %d" % tuple(kpoints))
    if hubbard:
        out.append("")
        out.append("HUBBARD {%s}" % hubbard.get("projector", "ortho-atomic"))
        for kind in ("U", "J0", "V"):
            for label, val in (hubbard.get(kind) or {}).items():
                out.append("  %s %s %s" % (kind, label, val))
    if occupations is not None:
        # pw.x counts whitespace-separated fields per line: never use "n*x".
        out.append("")
        out.append("OCCUPATIONS")
        for block in occupations:
            for i in range(0, len(block), 10):
                out.append("  " + " ".join("%.1f" % x for x in block[i:i + 10]))
    out.append("")
    with open(path, "w", newline="\n") as fh:
        fh.write("\n".join(out))


# --------------------------------------------------------------------------
# pw.x output parser
# --------------------------------------------------------------------------
_num = r"[-+]?\d*\.?\d+(?:[EeDd][-+]?\d+)?"
_numline = re.compile(r"^\s*(?:[-+]?\d+\.\d+\s*)+$")


def _f(s):
    return float(s.replace("D", "E").replace("d", "e"))


def _parse_bands(lines, start):
    """Eigenvalue blocks after 'End of ... calculation'. Returns list of
    (k_cart_2pi_over_alat, [eigenvalues eV]) per k-point and spin block."""
    kpts = []
    i = start
    cur = None
    skip = False
    while i < len(lines):
        ln = lines[i]
        s = ln.strip()
        if s.startswith("k =") or s.startswith("k="):
            body = s.split("=", 1)[1].split("(")[0]
            k = [_f(x) for x in re.findall(r"-?\d+\.\d+", body)][:3]
            cur = (k, [])
            kpts.append(cur)
            skip = False
        elif s.startswith("occupation numbers"):
            skip = True
        elif cur is not None and s and _numline.match(ln):
            if not skip:
                cur[1].extend(_f(x) for x in re.findall(r"-?\d+\.\d+", ln))
        elif cur is not None and s and not s.startswith("---") and "SPIN" not in s:
            break
        i += 1
    return kpts


def parse_pw_output(path):
    """
    Returns a dict with: energy_ry/_ev (final; '!!' preferred for EXX),
    energies_ry, job_done, scf_failed, relax_converged, nat, nelec, alat_bohr,
    cell_alat, structure (final geometry), gap_ev, homo_ev, total_magnetization,
    noncolin, lsda, bands = [(k_cart, eigs)], k_red = [k in reduced coords].
    """
    with open(path, "r", errors="ignore") as fh:
        lines = fh.read().splitlines()
    res = {"path": path, "job_done": False, "scf_failed": False,
           "relax_converged": False, "gap_ev": None, "homo_ev": None,
           "total_magnetization": None, "nelec": None, "noncolin": False,
           "lsda": False, "bands": [], "k_red": []}
    e1, e2 = [], []
    nat = alat = None
    cell_alat = [None, None, None]
    tau_alat, tau_species = [], []
    pos_blocks, cell_blocks = [], []
    final_start = None
    band_start = None

    i = 0
    while i < len(lines):
        ln = lines[i]
        m = re.match(r"^\s*(!!?)\s*total energy\s*=\s*(%s)\s*Ry" % _num, ln)
        if m:
            (e2 if m.group(1) == "!!" else e1).append(_f(m.group(2)))
        if "JOB DONE" in ln:
            res["job_done"] = True
        if "convergence NOT achieved" in ln:
            res["scf_failed"] = True
        if "bfgs converged" in ln or "End of BFGS Geometry Optimization" in ln:
            res["relax_converged"] = True
        if "Begin final coordinates" in ln:
            final_start = i
        if "End of self-consistent calculation" in ln or "End of band structure calculation" in ln:
            band_start = i + 1
        if "Noncollinear calculation" in ln or "noncollinear" in ln.lower() and "spin" in ln.lower():
            res["noncolin"] = True
        if "SPIN UP" in ln:
            res["lsda"] = True
        m = re.search(r"number of atoms/cell\s*=\s*(\d+)", ln)
        if m:
            nat = int(m.group(1))
        m = re.search(r"number of electrons\s*=\s*(%s)" % _num, ln)
        if m:
            res["nelec"] = _f(m.group(1))
        m = re.search(r"lattice parameter \(alat\)\s*=\s*(%s)" % _num, ln)
        if m and alat is None:
            alat = _f(m.group(1))
        m = re.match(r"^\s*a\((\d)\) = \(\s*(%s)\s+(%s)\s+(%s)\s*\)" % (_num, _num, _num), ln)
        if m and cell_alat[int(m.group(1)) - 1] is None:
            cell_alat[int(m.group(1)) - 1] = [_f(m.group(k)) for k in (2, 3, 4)]
        m = re.match(r"^\s*\d+\s+(\S+)\s+tau\(\s*\d+\)\s*=\s*\(\s*(%s)\s+(%s)\s+(%s)\s*\)"
                     % (_num, _num, _num), ln)
        if m and len(tau_alat) < (nat or 10 ** 9) and not pos_blocks:
            tau_species.append(m.group(1))
            tau_alat.append([_f(m.group(k)) for k in (2, 3, 4)])
        m = re.search(r"highest occupied, lowest unoccupied level \(ev\):\s*(%s)\s+(%s)"
                      % (_num, _num), ln)
        if m:
            res["gap_ev"] = (_f(m.group(1)), _f(m.group(2)))
        m = re.search(r"highest occupied level \(ev\):\s*(%s)" % _num, ln)
        if m:
            res["homo_ev"] = _f(m.group(1))
        m = re.search(r"total magnetization\s*=\s*(%s)" % _num, ln)
        if m:
            res["total_magnetization"] = _f(m.group(1))
        if ln.strip().startswith("CELL_PARAMETERS"):
            hdr = ln.strip()
            am = re.search(r"alat\s*=\s*(%s)" % _num, hdr)
            unit = "alat" if "alat" in hdr else ("angstrom" if "angstrom" in hdr.lower()
                                                 else "bohr")
            rows = [[_f(x) for x in lines[i + k].split()[:3]] for k in (1, 2, 3)]
            cell_blocks.append((unit, _f(am.group(1)) if am else alat, rows))
            i += 3
        elif ln.strip().startswith("ATOMIC_POSITIONS") and nat:
            hdr = ln.lower()
            unit = ("crystal" if "crystal" in hdr else "angstrom" if "angstrom" in hdr
                    else "bohr" if "bohr" in hdr else "alat")
            sp, co = [], []
            for k in range(1, nat + 1):
                t = lines[i + k].split()
                sp.append(t[0])
                co.append([_f(x) for x in t[1:4]])
            pos_blocks.append((unit, sp, co, i))
            i += nat
        i += 1

    energies = e2 if e2 else e1
    res["energies_ry"] = energies
    res["energy_ry"] = energies[-1] if energies else None
    res["energy_ev"] = energies[-1] * RY_TO_EV if energies else None
    res["nat"] = nat
    res["alat_bohr"] = alat
    res["cell_alat"] = cell_alat
    res["structure"] = None

    if band_start is not None:
        res["bands"] = _parse_bands(lines, band_start)
        if all(c is not None for c in cell_alat):
            res["k_red"] = [[dot(k, cell_alat[i]) for i in range(3)] for k, _ in res["bands"]]

    if alat is None or any(c is None for c in cell_alat):
        return res
    a_ang = alat * BOHR_TO_ANG
    cell = [[x * a_ang for x in r] for r in cell_alat]
    if cell_blocks:
        unit, aval, rows = cell_blocks[-1]
        scale = (aval * BOHR_TO_ANG if unit == "alat" else
                 1.0 if unit == "angstrom" else BOHR_TO_ANG)
        cell = [[x * scale for x in r] for r in rows]

    if pos_blocks:
        if final_start is not None:
            cand = [b for b in pos_blocks if b[3] > final_start]
            blk = cand[0] if cand else pos_blocks[-1]
        else:
            blk = pos_blocks[-1]
        unit, sp, co, _ = blk
    elif tau_alat:
        unit, sp, co = "alat", tau_species, tau_alat
    else:
        return res
    sp = [element(s) for s in sp]
    st = Structure(cell, sp, [[0, 0, 0]] * len(sp))
    if unit == "crystal":
        st.frac = [list(c) for c in co]
    else:
        scale = {"angstrom": 1.0, "bohr": BOHR_TO_ANG, "alat": a_ang}[unit]
        st.set_cart([[x * scale for x in c] for c in co])
    res["structure"] = st
    return res


def band_edges(res, nocc, tol=0.005):
    """
    From parsed eigenvalues: VBM/CBM energies and the k-points (reduced coords)
    within `tol` eV of each edge. nocc = number of occupied bands per k-point
    (nelec/2 without SOC, nelec with SOC).
    """
    if not res["bands"] or not res["k_red"]:
        return None
    if res["lsda"]:
        raise ValueError("band-edge search expects a non-spin-polarised calculation")
    vb, cb = [], []
    for (kc, e), kr in zip(res["bands"], res["k_red"]):
        if len(e) <= nocc:
            return None
        vb.append((e[nocc - 1], kr))
        cb.append((e[nocc], kr))
    vbm = max(x[0] for x in vb)
    cbm = min(x[0] for x in cb)
    return {"vbm": vbm, "cbm": cbm, "gap": cbm - vbm,
            "k_vbm": [k for e, k in vb if e > vbm - tol],
            "k_cbm": [k for e, k in cb if e < cbm + tol],
            "direct_gap": min(c[0] - v[0] for v, c in zip(vb, cb))}


def check_output(res, label, need_relax=False):
    ok = True
    if res["energy_ry"] is None:
        print("  [ERROR] %s: no total energy found in %s" % (label, res["path"]))
        return False
    if not res["job_done"]:
        print("  [warn] %s: 'JOB DONE' missing -- run unfinished?" % label)
        ok = False
    if res["scf_failed"]:
        print("  [warn] %s: an SCF cycle did NOT converge" % label)
        ok = False
    if need_relax and not res["relax_converged"]:
        print("  [warn] %s: BFGS did not report convergence -- using last geometry" % label)
        ok = False
    return ok
