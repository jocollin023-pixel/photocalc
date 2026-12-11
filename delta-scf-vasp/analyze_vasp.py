#!/usr/bin/env python3
"""
analyze_vasp.py -- post-process the VASP Delta-SCF exciton / self-trapped exciton
runs of any material and build the photoluminescence (PL) spectrum.

Inputs (step directories of the workflow; names are the defaults). Energies are
the last energy(sigma->0) of OUTCAR; geometries are CONTCAR:
  01_gs/          E_g(R_g)  + ground-state geometry R_g
  02_es/          E_e(R_e)  + excited-state geometry R_e
  03_es_at_gs/    E_e(R_g)  vertical absorption
  04_gs_at_es/    E_g(R_e)  vertical emission
SOC: with soc = "correction" in --config, the gap difference of 00_prim_soc/ and
00_prim/ (EIGENVAL) is added to E_abs/E_em/E_ZPL (or give --soc-sr/--soc-fr
directories). With soc = "full" the energies already contain SOC.
The exciton runs are also checked: total magnetisation, occupations of the
hole / electron levels (EIGENVAL) and the atoms with the largest local moment.

Results (in --outdir, default ./results):
  summary.txt / summary.json      energies, Delta Q, hbar*Omega, Huang-Rhys S, ...
  pl_spectra.csv                  PL(E) for every temperature, both line-shape models
  fwhm_vs_T.csv                   FWHM(T), both models
  displacements.csv               per-atom |Delta R| between R_g and R_e
  cc_diagram.csv                  1D-CC parabolas of fig_cc_diagram.png (Q, E_g, E_e)
  cc_points.csv                   the four Delta-SCF energies on the same axes
  fig_cc_diagram.png              1D configuration-coordinate diagram
  fig_pl_spectra.png              PL spectra vs temperature
  fig_fwhm_vs_T.png               PL line width vs temperature

Requires numpy + matplotlib; scipy is optional (needed only for the T > 0
quantum line shape, which uses modified Bessel functions).

Example
  python analyze_vasp.py --config my.cfg --temps 10 80 150 220 300 --exp exp_pl.dat
"""
import itertools
import argparse
import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cryst    # noqa: E402
import vasp_io  # noqa: E402

try:
    from scipy.special import ive
    HAVE_SCIPY = True
except ImportError:  # pragma: no cover
    HAVE_SCIPY = False

KB = 8.617333262e-5            # eV/K
HC = 1239.841984               # eV*nm
# hbar * sqrt(eV / (amu*A^2))  in eV  -> converts Omega in sqrt(eV/amu)/A to energy
HBAR_UNIT = 6.582119569e-16 * math.sqrt(1.602176634e-19 / (1.66053906660e-27 * 1e-20))
FWHM_FAC = 2.0 * math.sqrt(2.0 * math.log(2.0))

# colours (validated reference palette): blue = ground state, orange = excited state
C_GS, C_ES = "#257de0", "#f47230"
C_TXT, C_TXT2, C_GRID = "#191919", "#666666", "#e6e6e6"
BLUE_RAMP = ["#84b9f3", "#6aabf1", "#519ced", "#338ced", "#257de0",
             "#2370cd", "#1b64be", "#1757ac", "#0f4a96", "#0e3d7e"]


# =============================================================================
# geometry analysis
# =============================================================================
def to_np(st):
    return (np.array(st.cell), np.array(st.frac), list(st.species))


MASS_OVERRIDE = {}


def mass(s):
    return MASS_OVERRIDE.get(s, cryst.MASSES[s])


def displacement_analysis(st_g, st_e):
    cell_g, fg, sp_g = to_np(st_g)
    cell_e, fe, sp_e = to_np(st_e)
    if sp_g != sp_e:
        raise SystemExit("atom order differs between ground- and excited-state geometries")
    if np.max(np.abs(cell_g - cell_e)) > 1e-4:
        print("  [warn] cells differ between R_g and R_e (max %.2e A) -- using R_g cell"
              % np.max(np.abs(cell_g - cell_e)))
    df = fe - fg
    df -= np.round(df)                       # minimum image
    dR = df @ cell_g                          # A
    m = np.array([mass(s) for s in sp_g])
    dR -= (m[:, None] * dR).sum(0) / m.sum()  # remove rigid translation
    d2 = (dR ** 2).sum(1)
    dQ = math.sqrt((m * d2).sum())            # amu^1/2 A
    dRtot = math.sqrt(d2.sum())               # A
    pr = d2.sum() ** 2 / (d2 ** 2).sum() if d2.sum() > 0 else 0.0
    return {"dR": dR, "dQ": dQ, "dR_total": dRtot, "participation": pr,
            "species": sp_g, "masses": m}


def pair_distances(st):
    """All minimum-image distances (N x N, A), vectorised over 27 images."""
    cell, f, _ = to_np(st)
    df = f[None, :, :] - f[:, None, :]
    df -= np.round(df)
    shifts = np.array(list(itertools.product((-1, 0, 1), repeat=3)), dtype=float)
    v = (df[:, :, None, :] + shifts[None, None, :, :]) @ cell
    return np.linalg.norm(v, axis=-1).min(axis=2)


def coordination_analysis(st_g, st_e, shell_tol=0.15):
    """
    For every atom: its first coordination shell in R_g (neighbours within
    (1 + shell_tol) x nearest-neighbour distance) and the same bonds in R_e.
    Ranked by sum |d_e - d_g| -> where the exciton localised, and how.
    """
    dg, de = pair_distances(st_g), pair_distances(st_e)
    n = st_g.nat
    rows = []
    for i in range(n):
        d = dg[i].copy()
        d[i] = np.inf
        dnn = d.min()
        shell = np.where(d <= dnn * (1 + shell_tol))[0]
        shell = shell[np.argsort(d[shell])]
        bg, be = dg[i, shell], de[i, shell]
        rows.append({"site": st_g.species[i], "index": i + 1,
                     "neighbours": [st_g.species[j] for j in shell],
                     "neighbour_index": [int(j) + 1 for j in shell],
                     "d_gs": bg.tolist(), "d_es": be.tolist(),
                     "distortion": float(np.abs(be - bg).sum()),
                     "mean_change": float((be - bg).mean())})
    rows.sort(key=lambda r: -r["distortion"])
    return rows


# =============================================================================
# line shapes (1D configuration-coordinate model)
# =============================================================================
def nbar(hw, T):
    if T <= 0:
        return 0.0
    x = hw / (KB * T)
    return 0.0 if x > 700 else 1.0 / math.expm1(x)


def gauss(x, sigma):
    return np.exp(-0.5 * (x / sigma) ** 2) / (sigma * math.sqrt(2 * math.pi))


def quantum_lineshape(E, Ezpl, hw, S, T, sigma):
    """
    Huang-Rhys progression for one effective mode (equal frequencies hw in both
    states), finite temperature:
      W_p = exp[-S(2n+1)] ((n+1)/n)^(p/2) I_p(2S sqrt(n(n+1)))
    p = net number of phonons emitted; lines at Ezpl - p*hw, Gaussian broadened.
    """
    n = nbar(hw, T)
    spread = math.sqrt(S * (2 * n + 1))
    pmax = int(S + 10 * spread + 30)
    if n < 1e-12:
        p = np.arange(0, pmax + 1)
        logw = -S + p * math.log(max(S, 1e-300)) - np.array([math.lgamma(k + 1) for k in p])
    else:
        if not HAVE_SCIPY:
            return None
        pmin = -int(10 * spread + 30)
        p = np.arange(pmin, pmax + 1)
        x = 2 * S * math.sqrt(n * (n + 1))
        with np.errstate(divide="ignore"):
            logw = (-S * (2 * n + 1) + x + 0.5 * p * math.log((n + 1) / n)
                    + np.log(ive(np.abs(p), x)))
    logw = np.where(np.isfinite(logw), logw, -np.inf)
    w = np.exp(logw - logw.max())
    keep = w > 1e-10
    p, w = p[keep], w[keep]
    Ep = Ezpl - p * hw
    return (w[None, :] * gauss(E[:, None] - Ep[None, :], sigma)).sum(1)


def semiclassical_params(Ezpl, hw_g, hw_e, S_g, T):
    """
    Gaussian band from the thermal distribution of the excited-state mode
    projected on the ground-state parabola (allows hw_e != hw_g):
      sigma^2 = S_g hw_g^2 (hw_g/hw_e) coth(hw_e/2kT)
      centre  = Ezpl - S_g hw_g + (hw_e - hw_g^2/hw_e)/4 * coth(hw_e/2kT)
    """
    coth = 1.0 if T <= 0 else 1.0 / math.tanh(hw_e / (2 * KB * T))
    sigma = math.sqrt(S_g * hw_g ** 2 * (hw_g / hw_e) * coth)
    centre = Ezpl - S_g * hw_g + 0.25 * (hw_e - hw_g ** 2 / hw_e) * coth
    return centre, sigma


def semiclassical_lineshape(E, Ezpl, hw_g, hw_e, S_g, T, sigma_inh):
    c, s = semiclassical_params(Ezpl, hw_g, hw_e, S_g, T)
    return gauss(E - c, math.sqrt(s ** 2 + sigma_inh ** 2))


def numeric_fwhm(E, y):
    if y is None or not np.any(y > 0):
        return float("nan")
    y = y / y.max()
    above = np.where(y >= 0.5)[0]
    i0, i1 = above[0], above[-1]
    if i0 == 0 or i1 == len(E) - 1:
        return float("nan")

    def cross(a, b):
        return E[a] + (0.5 - y[a]) * (E[b] - E[a]) / (y[b] - y[a])
    return abs(cross(i1, i1 + 1) - cross(i0 - 1, i0))


def finalize(E, y, cubic):
    if y is None:
        return None
    y = y * E ** 3 if cubic else y
    return y / y.max() if y.max() > 0 else y


# =============================================================================
# plots
# =============================================================================
def style_axes(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(C_TXT2)
    ax.tick_params(colors=C_TXT2, labelcolor=C_TXT)
    ax.grid(True, color=C_GRID, lw=0.8)
    ax.set_axisbelow(True)


def ramp(n):
    if n == 1:
        return [BLUE_RAMP[5]]
    return [BLUE_RAMP[int(round(i * (len(BLUE_RAMP) - 1) / (n - 1)))] for i in range(n)]


def cc_curves(r, n=400):
    """Harmonic 1D-CC surfaces (fig_cc_diagram.png, cc_diagram.csv), eV relative to E_g(R_g)."""
    dQ, Ezpl = r["dQ_amu05A"], r["E_zpl_eV"]
    Wg = (r["hw_g_eV"] / HBAR_UNIT) ** 2   # Omega^2 in eV/(amu A^2)
    We = (r["hw_e_eV"] / HBAR_UNIT) ** 2
    Q = np.linspace(-0.6 * dQ, 1.6 * dQ, n)
    return Q, 0.5 * Wg * Q ** 2, Ezpl + 0.5 * We * (Q - dQ) ** 2


def write_cc_data(outdir, r, n=400):
    """
    cc_diagram.csv : Q, the two parabolas of fig_cc_diagram.png and their difference
                     (vertical transition energy at each Q)
    cc_points.csv  : the four Delta-SCF energies on the same axes (they lie on the curves)
    Without self-trapping (hbar*Omega undefined) only cc_points.csv is written.
    Energies are relative to E_g(R_g); the excited state includes the rigid (SOC) shift.
    """
    dQ = r["dQ_amu05A"]
    curves = os.path.join(outdir, "cc_diagram.csv")
    if r["hw_g_eV"] is None:            # not self-trapped: parabolas undefined, points only
        if os.path.exists(curves):
            os.remove(curves)
    else:
        Q, Eg, Ee = cc_curves(r, n)
        np.savetxt(curves, np.column_stack([Q, Q / dQ, Eg, Ee, Ee - Eg]),
                   delimiter=",", comments="", fmt="%.6e",
                   header="Q_amu05A,Q_over_dQ,E_ground_eV,E_excited_eV,E_vertical_eV")
    e0, sh = r["E_g_Rg_eV"], r["shift_eV"]
    rows = [("E_g(R_g)", "01", 0.0, 0.0, r["E_g_Rg_eV"], "ground state at R_g"),
            ("E_e(R_g)", "03", 0.0, r["E_e_Rg_eV"] - e0 + sh, r["E_e_Rg_eV"],
             "exciton at R_g: top of the absorption arrow (E_abs)"),
            ("E_e(R_e)", "02", dQ, r["E_e_Re_eV"] - e0 + sh, r["E_e_Re_eV"],
             "relaxed exciton = STE (E_ZPL)"),
            ("E_g(R_e)", "04", dQ, r["E_g_Re_eV"] - e0, r["E_g_Re_eV"],
             "ground state at R_e: bottom of the emission arrow (lambda_g)")]
    with open(os.path.join(outdir, "cc_points.csv"), "w") as fh:
        fh.write("point,step,Q_amu05A,E_rel_eV,E_total_eV_unshifted,description\n")
        for row in rows:
            fh.write("%s,%s,%.6f,%.6f,%.8f,%s\n" % row)


def plot_cc(path, r):
    import matplotlib.pyplot as plt
    dQ, Ezpl = r["dQ_amu05A"], r["E_zpl_eV"]
    Q, Eg, Ee = cc_curves(r)
    fig, ax = plt.subplots(figsize=(5.2, 4.2), dpi=150)
    style_axes(ax)
    ax.plot(Q, Eg, color=C_GS, lw=2, label="ground state")
    ax.plot(Q, Ee, color=C_ES, lw=2, label="exciton (Delta-SCF)")
    arrow = dict(arrowstyle="-|>", color=C_TXT, lw=1.4)
    ax.annotate("", xy=(0, r["E_abs_eV"]), xytext=(0, 0), arrowprops=arrow)
    ax.annotate("", xy=(dQ, r["E_g_Re_rel_eV"]), xytext=(dQ, Ezpl), arrowprops=arrow)
    ax.text(0.04 * dQ, 0.5 * r["E_abs_eV"], "absorption\n%.2f eV" % r["E_abs_eV"],
            color=C_TXT, fontsize=8, va="center")
    ax.text(1.04 * dQ, 0.5 * (Ezpl + r["E_g_Re_rel_eV"]), "emission\n%.2f eV" % r["E_em_eV"],
            color=C_TXT, fontsize=8, va="center")
    ax.set_xlabel(r"configuration coordinate $Q$ (amu$^{1/2}$ Å)", color=C_TXT)
    ax.set_ylabel("energy (eV)", color=C_TXT)
    ax.set_ylim(-0.1, max(Ee.min(), r["E_abs_eV"]) + 0.6)
    ax.set_title("1D configuration-coordinate diagram, %s" % r["formula"], color=C_TXT,
                 fontsize=10)
    ax.legend(frameon=False, fontsize=8, loc="upper center", labelcolor=C_TXT)
    fig.text(0.01, 0.005, "Harmonic fit to four Delta-SCF energies (%s); SOC/rigid shift %+.2f eV."
             % ("E_g(R_g), E_e(R_e), E_e(R_g), E_g(R_e)", r["shift_eV"]),
             fontsize=6, color=C_TXT2)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(path)
    plt.close(fig)


def plot_spectra(path, E, temps, sc, qm, exp=None, name=""):
    import matplotlib.pyplot as plt
    cols = ramp(len(temps))
    have_q = any(q is not None for q in qm)
    ncol = 2 if have_q else 1
    fig, axs = plt.subplots(1, ncol, figsize=(4.6 * ncol, 3.8), dpi=150, sharey=True,
                            squeeze=False)
    panels = [(axs[0][0], sc, "semiclassical (Gaussian, coth law)")]
    if have_q:
        panels.append((axs[0][1], qm, "quantum 1D Huang-Rhys progression"))
    for ax, data, title in panels:
        style_axes(ax)
        for T, y, c in zip(temps, data, cols):
            if y is not None:
                ax.plot(E, y, color=c, lw=2, label="%g K" % T)
        if exp is not None:
            ax.plot(exp[0], exp[1], color=C_TXT2, lw=1.2, ls="--", label="experiment")
        ax.set_title(title, color=C_TXT, fontsize=9, pad=28)
        ax.set_xlabel("photon energy (eV)", color=C_TXT)
        ax.set_xlim(E[0], E[-1])
        # wavelength ticks on top (same axis, labelled in nm)
        top = ax.twiny()
        top.set_xlim(ax.get_xlim())
        lo, hi = HC / E[-1], HC / E[0]
        raw = (hi - lo) / 6.0
        mag = 10 ** math.floor(math.log10(raw))
        step = next(m * mag for m in (1, 2, 2.5, 5, 10) if m * mag >= raw)
        nm = np.arange(math.ceil(lo / step) * step, hi + 1e-9, step)
        keep, last = [], None                # drop labels that crowd at low energy
        for x in nm:                          # (nm is ascending = energy descending)
            if last is None or abs(HC / last - HC / x) > 0.06 * (E[-1] - E[0]):
                keep.append(x)
                last = x
        nm = np.array(keep)
        top.set_xticks(HC / nm)
        top.set_xticklabels(["%g" % x for x in nm])
        top.set_xlabel("wavelength (nm)", color=C_TXT2, fontsize=8)
        top.tick_params(colors=C_TXT2, labelsize=7)
        for s in ("right", "left", "bottom"):
            top.spines[s].set_visible(False)
        top.spines["top"].set_color(C_TXT2)
    axs[0][0].set_ylabel("normalised PL intensity", color=C_TXT)
    axs[0][ncol - 1].legend(frameon=False, fontsize=7, labelcolor=C_TXT, title="T",
                            title_fontsize=7)
    fig.suptitle("Calculated Delta-SCF photoluminescence of %s" % name, color=C_TXT,
                 fontsize=10)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def plot_fwhm(path, Tgrid, f_sc, f_q):
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(4.8, 3.6), dpi=150)
    style_axes(ax)
    ax.plot(Tgrid, 1000 * np.array(f_sc), color=C_GS, lw=2, label="semiclassical")
    if np.any(np.isfinite(f_q)):
        ax.plot(Tgrid, 1000 * np.array(f_q), color=C_ES, lw=2, ls="--",
                label="quantum Huang-Rhys")
    ax.set_xlabel("temperature (K)", color=C_TXT)
    ax.set_ylabel("PL FWHM (meV)", color=C_TXT)
    ax.set_title("PL line width vs temperature", color=C_TXT, fontsize=10)
    ax.legend(frameon=False, fontsize=8, labelcolor=C_TXT)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


# =============================================================================
# VASP-specific checks
# =============================================================================
def prim_gap(path):
    """Band gap (eV) of a primitive-cell run: VASP directory / EIGENVAL, or a pw.x output."""
    ev_path = os.path.join(path, "EIGENVAL") if os.path.isdir(path) else path
    if os.path.basename(ev_path).startswith("EIGENVAL") and os.path.exists(ev_path):
        ev = vasp_io.parse_eigenval(ev_path)
        ncl = vasp_io.is_noncollinear_run(os.path.dirname(ev_path) or ".")
        ed = vasp_io.band_edges_eigenval(ev, ncl)
        return None if ed is None else ed["gap"]
    if os.path.isfile(path):
        g = cryst.parse_pw_output(path)["gap_ev"]
        return None if not g else g[1] - g[0]
    return None


def exciton_check(directory, res):
    """Magnetisation, hole/electron level occupations and local moments of an exciton run."""
    lines, info = [], {}
    st = res.get("structure")
    mag = res["mag"]
    if mag is not None:
        info["magnetization"] = mag
        m = mag if not isinstance(mag, list) else math.sqrt(sum(x * x for x in mag))
        lines.append("  %-12s total magnetisation %.3f mu_B" % (directory, m))
    ev_path = os.path.join(directory, "EIGENVAL")
    if os.path.exists(ev_path) and res["nelect"]:
        ev = vasp_io.parse_eigenval(ev_path)
        ncl = res["noncollinear"]
        n = int(round(res["nelect"])) if ncl else int(round(res["nelect"])) // 2
        eig, occ = ev["eig"][0], ev["occ"][0]
        rows = []
        for b in range(max(1, n - 1), min(len(eig[0]), n + 2) + 1):
            cells = []
            for s in range(ev["ispin"]):
                o = occ[s][b - 1] if occ[s] else float("nan")
                cells.append("%s %8.3f eV occ %.2f" % (("up", "dn")[s] if ev["ispin"] == 2 else "  ",
                                                      eig[s][b - 1], o))
            rows.append("    band %-5d %s" % (b, "   ".join(cells)))
        info["bands"] = rows
        lines.append("  %-12s Kohn-Sham levels at Gamma (HOMO = band %d of the ground state):" % (directory, n))
        lines.extend(rows)
        if all(occ[s] for s in range(ev["ispin"])):
            exc = sum(occ[s][n] for s in range(ev["ispin"]))       # band n+1
            if exc < 0.5:
                lines.append("    WARNING: band %d is empty -- the excitation was lost (variational "
                             "collapse or wrong occupations)" % (n + 1))
    if res["local_mag"] and st is not None and len(res["local_mag"]) == st.nat:
        lm = np.array(res["local_mag"])
        top = np.argsort(-np.abs(lm))[:6]
        info["largest_local_moments"] = [(int(i) + 1, st.species[i], float(lm[i])) for i in top]
        lines.append("    largest local moments (LORBIT=11): " +
                     "  ".join("%s#%d %+.3f" % (st.species[i], i + 1, lm[i]) for i in top))
    return lines, info


# =============================================================================
def load_exp(path, units):
    d = np.loadtxt(path, comments=("#", "%"), delimiter=None)
    x, y = d[:, 0], d[:, 1]
    if units == "nm":
        y = y * x ** 2 / HC          # Jacobian: I(E) = I(lambda) * lambda^2 / hc
        x = HC / x
    o = np.argsort(x)
    x, y = x[o], y[o]
    return x, y / y.max()


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gs-relax", default="01_gs")
    ap.add_argument("--es-relax", default="02_es")
    ap.add_argument("--es-at-gs", default="03_es_at_gs")
    ap.add_argument("--gs-at-es", default="04_gs_at_es")
    ap.add_argument("--soc-sr", help="scalar-relativistic primitive run (directory with EIGENVAL, "
                                     "or a pw.x output)")
    ap.add_argument("--soc-fr", help="spin-orbit primitive run (directory with EIGENVAL, or a pw.x output)")
    ap.add_argument("--mass", action="append", default=[], metavar="El=amu",
                    help="override an atomic mass, e.g. --mass H=2.014 (repeatable)")
    ap.add_argument("--shell-tol", type=float, default=0.15,
                    help="coordination shell = neighbours within (1+tol) x nearest distance")
    ap.add_argument("--name", help="material name for titles (default: formula)")
    ap.add_argument("--shift", type=float, default=0.0,
                    help="extra rigid shift (eV) added to all transition energies")
    ap.add_argument("--config", help="workflow config: with soc='correction' the 00_prim/00_prim_soc "
                                     "gap difference is added")
    ap.add_argument("--soc", choices=["none", "correction", "full"],
                    help="override the soc mode of --config")
    ap.add_argument("--temps", type=float, nargs="+", default=[10, 80, 150, 220, 300])
    ap.add_argument("--sigma", type=float, default=0.02,
                    help="extra (inhomogeneous) Gaussian broadening, eV (default 0.02)")
    ap.add_argument("--npts", type=int, default=3000)
    ap.add_argument("--emin", type=float)
    ap.add_argument("--emax", type=float)
    ap.add_argument("--no-cubic", action="store_true",
                    help="do not multiply the line shape by E^3")
    ap.add_argument("--exp", help="experimental PL, two columns (x, intensity)")
    ap.add_argument("--exp-units", choices=["eV", "nm"], default="eV")
    ap.add_argument("--outdir", default="results")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    for item in a.mass:
        el, val = item.split("=")
        MASS_OVERRIDE[cryst.element(el)] = float(val)

    print("== reading VASP outputs")
    R = {}
    for key, path, relax in (("gs", a.gs_relax, True), ("es", a.es_relax, True),
                             ("es_gs", a.es_at_gs, False), ("gs_es", a.gs_at_es, False)):
        if not os.path.isdir(path):
            raise SystemExit("missing directory %s" % path)
        R[key] = vasp_io.read_step(path, need_relax=relax)
        ok = vasp_io.check_step(R[key], path, need_relax=relax)
        if R[key]["energy_ev"] is None:
            raise SystemExit(1)
        print("  %-14s E = %.8f eV  NELECT %s NBANDS %s %s%s" % (
            path, R[key]["energy_ev"], "%g" % R[key]["nelect"] if R[key]["nelect"] else "?",
            R[key]["nbands"], "ncl " if R[key]["noncollinear"] else
            ("ISPIN=%s " % R[key]["ispin"] if R[key]["ispin"] else ""), "" if ok else "(see warnings)"))
    nel = {R[k]["nelect"] for k in R if R[k]["nelect"] is not None}
    if len(nel) > 1:
        raise SystemExit("NELECT differs between the four runs: %s" % sorted(nel))
    nb = {R[k]["nbands"] for k in ("es", "es_gs") if R[k]["nbands"] is not None}
    if len(nb) > 1:
        print("  [warn] NBANDS differs between 02 and 03 (%s): VASP changed NBANDS -- check that "
              "FERWE/FERDO still describe the intended occupation" % sorted(nb))
    exc_lines, exc_info = [], {}
    for key, path in (("es", a.es_relax), ("es_gs", a.es_at_gs)):
        lines, info = exciton_check(path, R[key])
        exc_lines += lines
        exc_info[path] = info

    # ---- energies ------------------------------------------------------
    Eg_Rg = R["gs"]["energy_ev"]
    Ee_Re = R["es"]["energy_ev"]
    Ee_Rg = R["es_gs"]["energy_ev"]
    Eg_Re = R["gs_es"]["energy_ev"]

    shift = a.shift
    soc = None
    soc_sr, soc_fr = a.soc_sr, a.soc_fr
    mode = a.soc
    if a.config and mode is None:
        import ast
        with open(a.config) as fh:
            mode = ast.literal_eval(fh.read()).get("soc", "none")
    if mode:
        if mode == "correction" and not (soc_sr and soc_fr):
            soc_sr, soc_fr = "00_prim", "00_prim_soc"
        elif mode == "full":
            print("  soc = full: the four energies already include spin-orbit coupling")
    if soc_sr and soc_fr:
        g_sr, g_fr = prim_gap(soc_sr), prim_gap(soc_fr)
        if g_sr is not None and g_fr is not None:
            soc = g_fr - g_sr
            shift += soc
            print("  SOC gap correction: Eg(SOC) - Eg(SR) = %.3f - %.3f = %+.3f eV" % (g_fr, g_sr, soc))
        else:
            raise SystemExit("SOC correction requested but the gap of %s or %s could not be read "
                             "(run step 00, or drop soc='correction')" % (soc_sr, soc_fr))

    E_abs = Ee_Rg - Eg_Rg + shift
    E_em = Ee_Re - Eg_Re + shift
    E_zpl = Ee_Re - Eg_Rg + shift
    lam_e = Ee_Rg - Ee_Re          # relaxation in the excited state (= self-trapping depth)
    lam_g = Eg_Re - Eg_Rg          # relaxation in the ground state (Franck-Condon)
    stokes = E_abs - E_em

    # ---- geometry --------------------------------------------------------
    st_g, st_e = R["gs"]["structure"], R["es"]["structure"]
    if st_g is None or st_e is None:
        raise SystemExit("could not read the relaxed geometries (CONTCAR of 01_gs / 02_es)")
    D = displacement_analysis(st_g, st_e)
    oct_rows = coordination_analysis(st_g, st_e, a.shell_tol)
    dQ = D["dQ"]
    name = a.name or st_g.formula()

    warn = []
    if lam_g < -1e-3:
        warn.append("lambda_g < 0: E_g(R_e) lies below E_g(R_g), so the ground-state relaxation "
                    "(01) is not converged or ended in another minimum -- relax 01 further.")
    if lam_e < -1e-3:
        warn.append("lambda_e < 0: E_e(R_g) lies below E_e(R_e), so 02 and 03 describe different "
                    "electronic states -- compare their occupations / magnetisation.")
    trapped = lam_e > 1e-3 and lam_g > 1e-3 and dQ > 1e-3
    if trapped:
        hw_g = HBAR_UNIT * math.sqrt(2 * lam_g) / dQ
        hw_e = HBAR_UNIT * math.sqrt(2 * lam_e) / dQ
        S_g = lam_g / hw_g
        S_e = lam_e / hw_e
    else:
        warn.append("Relaxation energies or Delta Q are ~0: the exciton did NOT self-trap "
                    "(delocalised). hbar*Omega and S are undefined, and the PL band is only the "
                    "inhomogeneous Gaussian (--sigma) at E_em. Use a hybrid functional / larger "
                    "exx_fraction, a different seed, or check that 02 started from the seeded geometry.")
        hw_g = hw_e = S_g = S_e = None
    if abs(E_zpl - (E_em + lam_g)) > 1e-6:   # identity check
        warn.append("internal inconsistency in the four-point energies")

    r = {
        "E_g_Rg_eV": Eg_Rg, "E_e_Re_eV": Ee_Re, "E_e_Rg_eV": Ee_Rg, "E_g_Re_eV": Eg_Re,
        "shift_eV": shift, "soc_correction_eV": soc,
        "E_abs_eV": E_abs, "E_em_eV": E_em, "E_zpl_eV": E_zpl, "stokes_shift_eV": stokes,
        "lambda_e_eV": lam_e, "lambda_g_eV": lam_g, "self_trapping_energy_eV": lam_e,
        "E_g_Re_rel_eV": lam_g,
        "dQ_amu05A": dQ, "dR_total_A": D["dR_total"],
        "displacement_participation_atoms": D["participation"],
        "hw_g_eV": hw_g, "hw_e_eV": hw_e, "S_em": S_g, "S_abs": S_e,
        "emission_nm": HC / E_em if E_em > 0 else None,
        "most_distorted_sites": oct_rows[:6], "warnings": warn, "formula": name,
        "exciton_checks": exc_info,
    }

    # ---- spectra -----------------------------------------------------------
    # without self-trapping there is no vibronic broadening: S = 0 band at E_em
    lsE, lsg, lse, lsS = (E_zpl, hw_g, hw_e, S_g) if trapped else (E_em, 0.01, 0.01, 0.0)
    sig = max(a.sigma, 1e-3)
    _, s300 = semiclassical_params(lsE, lsg, lse, lsS, max(a.temps))
    width = math.sqrt(s300 ** 2 + sig ** 2)
    emin = a.emin if a.emin is not None else max(0.4 * E_em, E_em - 5 * width)
    emax = a.emax if a.emax is not None else E_em + 5 * width
    E = np.linspace(emin, emax, a.npts)
    cubic = not a.no_cubic

    sc_list, q_list = [], []
    for T in a.temps:
        sc_list.append(finalize(E, semiclassical_lineshape(E, lsE, lsg, lse, lsS, T, sig),
                                cubic))
        q_list.append(finalize(E, quantum_lineshape(E, lsE, lsg, lsS, T, sig), cubic))
    if not HAVE_SCIPY:
        print("  [note] scipy not found: quantum line shape only at T -> 0")

    Tgrid = np.arange(0, max(400, max(a.temps)) + 1, 10.0)
    f_sc, f_q = [], []
    for T in Tgrid:
        _, s = semiclassical_params(lsE, lsg, lse, lsS, T)
        f_sc.append(FWHM_FAC * math.sqrt(s ** 2 + sig ** 2))
        f_q.append(numeric_fwhm(E, quantum_lineshape(E, lsE, lsg, lsS, T, sig)))
    r["fwhm_eV"] = {("%g K" % T): FWHM_FAC * math.sqrt(
        semiclassical_params(lsE, lsg, lse, lsS, T)[1] ** 2 + sig ** 2) for T in a.temps}
    r["pl_peak_eV"] = {("%g K" % T): float(E[np.argmax(y)]) for T, y in zip(a.temps, sc_list)}

    exp = load_exp(a.exp, a.exp_units) if a.exp else None

    # ---- write -------------------------------------------------------------
    hdr = ["E_eV", "wavelength_nm"] + ["semiclassical_%gK" % T for T in a.temps] + \
          ["quantum_%gK" % T for T in a.temps]
    cols = [E, HC / E] + sc_list + [q if q is not None else np.full_like(E, np.nan)
                                    for q in q_list]
    np.savetxt(os.path.join(a.outdir, "pl_spectra.csv"), np.column_stack(cols),
               delimiter=",", header=",".join(hdr), comments="", fmt="%.6e")
    np.savetxt(os.path.join(a.outdir, "fwhm_vs_T.csv"),
               np.column_stack([Tgrid, f_sc, f_q]), delimiter=",",
               header="T_K,fwhm_semiclassical_eV,fwhm_quantum_eV", comments="", fmt="%.6e")
    with open(os.path.join(a.outdir, "displacements.csv"), "w") as fh:
        fh.write("index,species,dx_A,dy_A,dz_A,abs_dR_A\n")
        for i, (s, d) in enumerate(zip(D["species"], D["dR"])):
            fh.write("%d,%s,%.6f,%.6f,%.6f,%.6f\n" % (i + 1, s, d[0], d[1], d[2],
                                                       np.linalg.norm(d)))
    with open(os.path.join(a.outdir, "summary.json"), "w") as fh:
        json.dump(r, fh, indent=2)
    write_cc_data(a.outdir, r)

    order = np.argsort(-np.linalg.norm(D["dR"], axis=1))[:8]
    L = []
    L.append("%s exciton -- Delta-SCF four-point analysis (%d atoms)" % (name, st_g.nat))
    L.append("=" * 66)
    L.append("Total energies (eV)")
    L.append("  E_g(R_g) ground state, GS geometry      %18.6f" % Eg_Rg)
    L.append("  E_e(R_g) exciton,      GS geometry      %18.6f" % Ee_Rg)
    L.append("  E_e(R_e) exciton,      ES geometry      %18.6f" % Ee_Re)
    L.append("  E_g(R_e) ground state, ES geometry      %18.6f" % Eg_Re)
    L.append("")
    L.append("Transition energies (eV)   [rigid shift applied: %+.3f eV]" % shift)
    L.append("  vertical absorption  E_abs = E_e(R_g)-E_g(R_g)  %8.3f" % E_abs)
    L.append("  zero-phonon line     E_ZPL = E_e(R_e)-E_g(R_g)  %8.3f" % E_zpl)
    L.append("  vertical emission    E_em  = E_e(R_e)-E_g(R_e)  %8.3f  (%.0f nm)"
             % (E_em, HC / E_em if E_em > 0 else float("nan")))
    L.append("  Stokes shift         E_abs - E_em               %8.3f" % stokes)
    L.append("")
    L.append("Relaxation energies (eV)")
    L.append("  excited state  lambda_e = E_e(R_g)-E_e(R_e)     %8.3f  (self-trapping depth)"
             % lam_e)
    L.append("  ground state   lambda_g = E_g(R_e)-E_g(R_g)     %8.3f" % lam_g)
    L.append("")
    L.append("1D configuration coordinate")
    L.append("  Delta Q  = %.3f amu^1/2 A     Delta R = %.3f A" % (dQ, D["dR_total"]))
    L.append("  atoms participating in the distortion (PR) ~ %.1f" % D["participation"])
    if trapped:
        L.append("  hbar*Omega_g = %.2f meV   hbar*Omega_e = %.2f meV" % (1e3 * hw_g, 1e3 * hw_e))
        L.append("  Huang-Rhys S_em = %.2f    S_abs = %.2f" % (S_g, S_e))
    else:
        L.append("  hbar*Omega, Huang-Rhys S: n/a (exciton not self-trapped)")
    L.append("")
    L.append("PL band (semiclassical; inhomogeneous sigma = %.0f meV)%s" % (
        1e3 * sig, "" if trapped else " -- NO vibronic broadening (not self-trapped)"))
    for T in a.temps:
        L.append("  T = %5g K   peak %.3f eV   FWHM %.0f meV"
                 % (T, r["pl_peak_eV"]["%g K" % T], 1e3 * r["fwhm_eV"]["%g K" % T]))
    L.append("")
    L.append("Most distorted coordination shells (bond lengths in A, R_g -> R_e)")
    for o in oct_rows[:6]:
        L.append("  %-2s #%-4d CN=%-2d sum|dd| = %.3f A  mean dd = %+.3f A"
                 % (o["site"], o["index"], len(o["d_gs"]), o["distortion"], o["mean_change"]))
        L.append("      " + "  ".join("%s %.3f->%.3f" % (s, g, e) for s, g, e in
                                      zip(o["neighbours"], o["d_gs"], o["d_es"])))
    L.append("")
    L.append("Largest atomic displacements |dR| (A)")
    for i in order:
        L.append("  #%-3d %-2s %.4f" % (i + 1, D["species"][i], np.linalg.norm(D["dR"][i])))
    if exc_lines:
        L.append("")
        L.append("Exciton state checks")
        L.extend(exc_lines)
    if warn:
        L.append("")
        L.extend("WARNING: " + w for w in warn)
    txt = "\n".join(L)
    print()
    print(txt)
    with open(os.path.join(a.outdir, "summary.txt"), "w") as fh:
        fh.write(txt + "\n")

    try:
        import matplotlib
        matplotlib.use("Agg")
        if trapped:
            plot_cc(os.path.join(a.outdir, "fig_cc_diagram.png"), r)
        else:
            stale = os.path.join(a.outdir, "fig_cc_diagram.png")
            if os.path.exists(stale):
                os.remove(stale)
            print("[note] no CC diagram: the exciton did not self-trap")
        plot_spectra(os.path.join(a.outdir, "fig_pl_spectra.png"), E, a.temps, sc_list,
                     q_list, exp, name)
        plot_fwhm(os.path.join(a.outdir, "fig_fwhm_vs_T.png"), Tgrid, f_sc, f_q)
        print("\nfigures written to %s/" % a.outdir)
    except ImportError:
        print("\n[note] matplotlib not available -- figures skipped (CSV files written)")


if __name__ == "__main__":
    main()
