"""
qeio.py -- small, dependency-free helpers shared by make_inputs.py and
analyze_ste.py:

  * Structure       : periodic cell + species + fractional coordinates
  * builders        : Cs2AgBiBr6 primitive cell and integer supercells
  * write_pw_input  : write a pw.x input file
  * parse_pw_output : read energies / geometries / gaps from a pw.x output
  * read_upf_zval   : read the number of valence electrons from a UPF file

Only the Python standard library is used, so input generation works on any
cluster login node.
"""
import itertools
import math
import os
import re

BOHR_TO_ANG = 0.529177210903
RY_TO_EV = 13.605693122994

# Atomic masses (amu) used for the mass-weighted configuration coordinate
AMU = {"Cs": 132.90545, "Ag": 107.8682, "Bi": 208.98040, "Br": 79.904}

# Fallback valence charges (PseudoDojo NC scalar-relativistic, "standard").
# Overridden automatically by the z_valence in the UPF files when available.
DEFAULT_ZVAL = {"Cs": 9.0, "Ag": 19.0, "Bi": 15.0, "Br": 7.0}

SPECIES_ORDER = ["Cs", "Ag", "Bi", "Br"]


# --------------------------------------------------------------------------
# tiny 3x3 linear algebra (lists of lists, row vectors)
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
            minor = [[m[r][s] for s in range(3) if s != j] for r in range(3) if r != i]
            c[i][j] = (-1) ** (i + j) * (minor[0][0] * minor[1][1] - minor[0][1] * minor[1][0])
    # inverse = adjugate / det ; adjugate = transpose(cofactor)
    return [[c[j][i] / d for j in range(3)] for i in range(3)]


def matmul(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


def vec_mat(v, m):
    """row vector v (len 3) times matrix m (3x3)."""
    return [sum(v[k] * m[k][j] for k in range(3)) for j in range(3)]


def norm(v):
    return math.sqrt(sum(x * x for x in v))


# --------------------------------------------------------------------------
# Structure
# --------------------------------------------------------------------------
class Structure:
    """cell: 3 lattice vectors as rows (Angstrom); frac: fractional coords."""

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

    def wrap(self):
        self.frac = [[x - math.floor(x) for x in f] for f in self.frac]
        # avoid 0.9999999999 -> keep numbers tidy
        self.frac = [[0.0 if abs(x - 1.0) < 1e-10 else x for x in f] for f in self.frac]
        return self

    def min_image(self, i, j):
        """Shortest Cartesian vector from atom i to atom j (checks 27 images)."""
        df = [self.frac[j][k] - self.frac[i][k] for k in range(3)]
        df = [x - round(x) for x in df]
        best = None
        for n in itertools.product((-1, 0, 1), repeat=3):
            v = vec_mat([df[k] + n[k] for k in range(3)], self.cell)
            d = norm(v)
            if best is None or d < best[0]:
                best = (d, v)
        return best[1]

    def sort_by_species(self, order=SPECIES_ORDER):
        idx = sorted(range(self.nat), key=lambda i: (order.index(self.species[i]), i))
        self.species = [self.species[i] for i in idx]
        self.frac = [self.frac[i] for i in idx]
        return self

    def composition(self):
        out = {}
        for s in self.species:
            out[s] = out.get(s, 0) + 1
        return out


# --------------------------------------------------------------------------
# Cs2AgBiBr6 builders
# --------------------------------------------------------------------------
def cs2agbibr6_primitive(a=11.25, x_br=0.251):
    """
    10-atom FCC primitive cell of Fm-3m Cs2AgBiBr6.
      Bi 4a (0,0,0), Ag 4b (1/2,1/2,1/2) == (1/2,0,0), Cs 8c (1/4,1/4,1/4),
      Br 24e (x,0,0)   ->  d(Bi-Br) = x*a , d(Ag-Br) = (1/2-x)*a
    a in Angstrom (conventional cubic lattice constant).
    """
    h = a / 2.0
    cell = [[0.0, h, h], [h, 0.0, h], [h, h, 0.0]]
    cart = []
    species = []

    def add(s, xyz):
        species.append(s)
        cart.append([c * a for c in xyz])

    add("Cs", (0.25, 0.25, 0.25))
    add("Cs", (0.75, 0.75, 0.75))
    add("Ag", (0.5, 0.0, 0.0))
    add("Bi", (0.0, 0.0, 0.0))
    for ax in range(3):
        for sgn in (1, -1):
            p = [0.0, 0.0, 0.0]
            p[ax] = sgn * x_br
            add("Br", tuple(p))
    st = Structure(cell, species, [[0, 0, 0]] * len(species))
    st.set_cart(cart)
    return st.wrap()


SUPERCELLS = {
    # 2x2x2 primitive: 80 atoms. Folds X and L of the primitive BZ onto Gamma.
    "p222": [[2, 0, 0], [0, 2, 0], [0, 0, 2]],
    # conventional cubic cell: 40 atoms (folds X but NOT L onto Gamma)
    "c111": [[-1, 1, 1], [1, -1, 1], [1, 1, -1]],
    # 2x2x2 conventional: 320 atoms
    "c222": [[-2, 2, 2], [2, -2, 2], [2, 2, -2]],
    # 3x3x3 primitive: 270 atoms
    "p333": [[3, 0, 0], [0, 3, 0], [0, 0, 3]],
}


def make_supercell(prim, M):
    """New lattice vectors A_i = sum_j M_ij a_j (M integer 3x3)."""
    new_cell = matmul(M, prim.cell)
    Minv = inv3([[float(x) for x in r] for r in M])
    nrep = int(round(abs(det3(M))))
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
    return Structure(new_cell, species, frac).wrap().sort_by_species()


# --------------------------------------------------------------------------
# pseudopotentials
# --------------------------------------------------------------------------
def read_upf_zval(path):
    """Return z_valence from a UPF (v1 or v2) file, or None if unreadable."""
    try:
        with open(path, "r", errors="ignore") as fh:
            head = fh.read(200000)
    except OSError:
        return None
    m = re.search(r'z_valence\s*=\s*"\s*([0-9.EeDd+-]+)', head)
    if m:
        return float(m.group(1).replace("D", "E").replace("d", "e"))
    m = re.search(r"^\s*([0-9.EeDd+-]+)\s+Z valence", head, re.M)
    if m:
        return float(m.group(1).replace("D", "E").replace("d", "e"))
    return None


_WARNED = set()


def valence_charges(pseudo_dir, pseudos, verbose=True):
    zval = {}
    for s, fname in pseudos.items():
        z = read_upf_zval(os.path.join(pseudo_dir, fname))
        if z is None:
            z = DEFAULT_ZVAL[s]
            if verbose and fname not in _WARNED:
                _WARNED.add(fname)
                print("  [warn] %s not found/readable -> assuming Z_val(%s) = %g"
                      % (os.path.join(pseudo_dir, fname), s, z))
        zval[s] = z
    return zval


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
                   occupations=None, header=None):
    """
    namelists     : list of (NAME, dict) ; dict values None are skipped
    species_lines : list of (symbol, mass, upf_filename)
    kpoints       : "gamma" or (n1, n2, n3, s1, s2, s3)
    occupations   : None or list (one per spin) of lists of floats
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
            out.append("  %-24s = %s" % (k, _fmt(v)))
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
    if occupations is not None:
        # pw.x counts whitespace-separated fields per line, so the Fortran
        # "n*value" repeat syntax must NOT be used here: write every value.
        out.append("")
        out.append("OCCUPATIONS")
        for spin_occ in occupations:
            for i in range(0, len(spin_occ), 10):
                out.append("  " + " ".join("%.1f" % x for x in spin_occ[i:i + 10]))
    out.append("")
    with open(path, "w", newline="\n") as fh:
        fh.write("\n".join(out))


# --------------------------------------------------------------------------
# pw.x output parser
# --------------------------------------------------------------------------
_num = r"[-+]?\d*\.?\d+(?:[EeDd][-+]?\d+)?"


def _f(s):
    return float(s.replace("D", "E").replace("d", "e"))


def parse_pw_output(path):
    """
    Returns dict with keys:
      energy_ry, energy_ev   final total energy ('!!' lines preferred, for EXX)
      energies_ry            all '!' / '!!' energies in order
      job_done, scf_failed, relax_converged, has_final_coords
      nat, alat_bohr, structure (final geometry, Structure, Angstrom)
      gap_ev  (homo, lumo) if printed, homo_ev, total_magnetization
    """
    with open(path, "r", errors="ignore") as fh:
        lines = fh.read().splitlines()

    res = {"path": path, "energies_ry": [], "job_done": False, "scf_failed": False,
           "relax_converged": False, "has_final_coords": False,
           "gap_ev": None, "homo_ev": None, "total_magnetization": None}
    e1, e2 = [], []
    nat = alat = None
    cell_alat = [None, None, None]
    tau_alat = []       # initial positions (alat units) from header
    tau_species = []
    pos_blocks = []     # (unit, species, coords) from ATOMIC_POSITIONS blocks
    cell_blocks = []    # (unit, alatval, rows) from CELL_PARAMETERS blocks
    final_start = None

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
            res["has_final_coords"] = True
            final_start = i
        m = re.search(r"number of atoms/cell\s*=\s*(\d+)", ln)
        if m:
            nat = int(m.group(1))
        m = re.search(r"lattice parameter \(alat\)\s*=\s*(%s)" % _num, ln)
        if m and alat is None:
            alat = _f(m.group(1))
        m = re.match(r"^\s*a\((\d)\) = \(\s*(%s)\s+(%s)\s+(%s)\s*\)" % (_num, _num, _num), ln)
        if m and cell_alat[int(m.group(1)) - 1] is None:
            cell_alat[int(m.group(1)) - 1] = [_f(m.group(k)) for k in (2, 3, 4)]
        m = re.match(r"^\s*\d+\s+(\w+)\s+tau\(\s*\d+\)\s*=\s*\(\s*(%s)\s+(%s)\s+(%s)\s*\)"
                     % (_num, _num, _num), ln)
        if m and len(tau_alat) < (nat or 10 ** 9) and not pos_blocks:
            tau_species.append(re.sub(r"\d+$", "", m.group(1)))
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
            unit = "alat" if ("alat" in hdr) else ("angstrom" if "angstrom" in hdr.lower()
                                                   else "bohr")
            rows = [[_f(x) for x in lines[i + k].split()[:3]] for k in (1, 2, 3)]
            cell_blocks.append((unit, _f(am.group(1)) if am else alat, rows, i))
            i += 3
        elif ln.strip().startswith("ATOMIC_POSITIONS") and nat:
            hdr = ln.lower()
            unit = ("crystal" if "crystal" in hdr else "angstrom" if "angstrom" in hdr
                    else "bohr" if "bohr" in hdr else "alat")
            sp, co = [], []
            for k in range(1, nat + 1):
                t = lines[i + k].split()
                sp.append(re.sub(r"\d+$", "", t[0]))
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

    if alat is None or any(c is None for c in cell_alat):
        res["structure"] = None
        return res
    a_ang = alat * BOHR_TO_ANG
    cell = [[x * a_ang for x in r] for r in cell_alat]
    if cell_blocks:
        unit, aval, rows, _ = cell_blocks[-1]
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
        res["structure"] = None
        return res

    st = Structure(cell, sp, [[0, 0, 0]] * len(sp))
    if unit == "crystal":
        st.frac = [list(c) for c in co]
    else:
        scale = {"angstrom": 1.0, "bohr": BOHR_TO_ANG, "alat": a_ang}[unit]
        st.set_cart([[x * scale for x in c] for c in co])
    res["structure"] = st
    return res


def check_output(res, label, need_relax=False):
    """Print warnings for unfinished / unconverged runs. Returns True if OK."""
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
