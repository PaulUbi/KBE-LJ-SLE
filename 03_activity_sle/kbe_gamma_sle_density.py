#!/usr/bin/env python3
"""
kbe_gamma_sle_density.py -- KBE activity coefficients and SLE phase diagrams from the KBIs.

Paper items (output file in --out -> item in the paper; PNG and PDF are written):
  fig10_<F,H,J>        Fig. 9    activity coefficients, systems F, H, J
  fig11_<F,H,J>        Fig. 10   KBE liquidus vs binary direct coexistence (DC), F, H, J
  fig12_O              Fig. 11   same for system O
  figS9_<A,F-L>        Fig. S10  activity coefficients vs SAFT-VR Mie, systems A, F-L
  figS_kbe_ideal       Fig. S12  KBE vs ideal liquidus, F, H, J, O
  figS11_lnratio       Fig. S13  ln(gamma_1/gamma_2) vs x1, F, H, J
  figS13_<F,H,J>       Fig. S16  liquidus with and without Delta_m c_p
  figS_family_a/b      Fig. S17  KBE phase diagrams for increasing (1-k)
  results_gamma_sle.json         Tables 5, S8, S9 (Margules parameters, eutectic coordinates)
The Margules parameters (mean and 95 % credible interval) and eutectic coordinates are also printed.

Inputs: 02_kbi/kbi_recomputed.json (KBIs, method core_gvdv, and the MD number density N/V of each KBI run);
pure-component properties of Table 4 and the DC points of Figs. 10 and 11 (constants below).

Pipeline:
  Gamma = 1/(1 + rho(x2) x1 x2 (G11+G22-2G12))          [Eq. 13]
  ln gamma_i = int_1^xi (Gamma-1)/x dx  (trapezoid, Raoult reference)
  joint least-squares fit to the three-suffix Margules model
  Bayesian propagation (systems with 3 replicates): NIW posterior-
  predictive draw of the KBI triplet per composition, Margules
  parameters drawn from the Gaussian approximation of the fit, 1000
  realizations; eutectic equation with and without Delta_m c_p
  (Table 4 properties).

Density in the thermodynamic factor: the MD number density of each KBI run (default, --md-density, paper setting).
--no-md-density uses rho(x2) at 88 K and 1 atm from SAFT-VR Mie (sgtpy) instead; --density const uses a
constant 0.032 mol/cm^3 for comparison.

Usage (from the repository root):
  python3 03_activity_sle/kbe_gamma_sle_density.py                 # paper settings, writes to figures/
  python3 03_activity_sle/kbe_gamma_sle_density.py --kbi-only      # without the pure-component uncertainties
"""
import argparse, json, os
import numpy as np
from scipy.optimize import least_squares, brentq
from scipy.stats import wishart

R = 8.314462618
KB, NA = 1.380649e-23, 6.02214076e23
T_SIM, P_SIM = (
    88.0,
    1.01e5,
)  # KBI production runs at 88 K (02_kbi/simulation inputs); used only for the SAFT-VR Mie curves
RHO_CONST = 0.032  # mol/cm^3 (constant-density option, --density const)
EPS1 = 0.238122  # kcal/mol
SIG1, SIG2 = 3.405, 4.00588235  # A
# Table 4: (Tm [K], Delta_m h [J/mol], Delta_m c_p [J/(mol K)])
COMP1 = (82.5, 1102.82, 7.612)  # component 1: DC T_m; Delta_m h, Delta_m c_p = mean of 5 replicates
COMP2 = {1.0: (82.5, 1099.43, 7.771), 1.1: (75.5, 1003.50, 7.758)}
RHO_MD = {}  # {system label: array of rho(x2) on 0.1..0.9 grid}
# Pure-component uncertainties (Table 4): Tm = bracket midpoint +/- half-width (sampled uniform on the bracket),
# Delta_m h and Delta_m c_p = mean +/- SD over 5 replicates (sampled normal). Set PURE_UNC = False for KBI-only MC.
PURE_UNC = True
COMP1_U = (0.5, 0.1, 0.45)  # (Tm half-width K, SD dh J/mol, SD dcp J/(mol K))
COMP2_U = {1.0: (0.5, 0.2, 0.15), 1.1: (0.5, 0.1, 0.45)}

_PURE_RNG = [None]  # separate stream: KBI/Margules draws stay identical to the KBI-only run


def draw_pure(c, u):
    """One Monte Carlo draw of (T_m, Delta_m h, Delta_m c_p): T_m uniform on its bracket, the others normal."""
    if not PURE_UNC:
        return c
    g = _PURE_RNG[0]
    return (c[0] + g.uniform(-u[0], u[0]), c[1] + g.normal(0, u[1]), c[2] + g.normal(0, u[2]))


# DC points of Figs. 10 and 11 (04_binary_dc/dc_liquidus_brackets.csv): cry = temperature at which the crystal grew or the system
# crystallized completely, liq = temperature at which it melted, T = (cry + liq)/2; x2 = liquid composition at T from the density profiles
# (04_binary_dc/dc_liquidus_points.py)
# label: (KBI table, replicate tables, eps11/eps22, (1-k), DC data or None)
SYSTEMS = {
    "A": ("data1", ["data1_repA", "data1_repB", "data1_repC"], 1.0, 1.00, None),
    "F": (
        "data_E101",
        ["data_E101_repA", "data_E101_repB", "data_E101_repC"],
        1.0,
        1.01,
        dict(
            x2=[0.1148, 0.2109, 0.2964, 0.6826, 0.7927, 0.8844],
            T=[77.5, 71.5, 68, 69.5, 75, 79],
            liq=[81, 79, 74, 77, 79, 81],
            cry=[74, 64, 62, 62, 71, 77],
        ),
    ),
    "G": ("data_E102", [], 1.0, 1.02, None),
    "H": (
        "data_E103",
        ["data_E103_repA", "data_E103_repB", "data_E103_repC"],
        1.0,
        1.03,
        dict(
            x2=[0.1209, 0.2044, 0.2861, 0.6923, 0.7718, 0.8882],
            T=[76.5, 71.5, 68, 69.5, 73.5, 79],
            liq=[81, 79, 74, 77, 79, 81],
            cry=[72, 64, 62, 62, 68, 77],
        ),
    ),
    "I": ("data_E104", [], 1.0, 1.04, None),
    "J": (
        "data_E105",
        ["data_E105_repA", "data_E105_repB", "data_E105_repC"],
        1.0,
        1.05,
        dict(
            x2=[0.1217, 0.2015, 0.2782, 0.6963, 0.7717, 0.8988],
            T=[76, 71, 68, 69.5, 73.5, 79.5],
            liq=[82, 78, 74, 77, 79, 81],
            cry=[70, 64, 62, 62, 68, 78],
        ),
    ),
    "K": ("data_E11", [], 1.0, 1.1, None),
    "L": ("data2", [], 1.0, 1.2, None),
    "O": (
        "data_E17_eps11",
        ["data_repA", "data_repB", "data_repC"],
        1.1,
        1.07,
        dict(
            x2=[0.1225, 0.19, 0.2954, 0.7072, 0.79, 0.8921],
            T=[76, 71.5, 64, 65, 68.5, 72.5],
            liq=[80, 77, 69, 70, 72, 74],
            cry=[72, 66, 59, 60, 65, 71],
        ),
    ),
}
MAIN_GAMMA = ["F", "H", "J"]
SI_GAMMA = ["A", "F", "G", "H", "I", "J", "K", "L"]


# ---------------------------------------------------------------- data
def pad(d):
    """KBI set on x2 = 0.1..0.9 -> table on x2 = 0, 0.1..0.9, 1 (no KBIs at the pure-component ends)."""
    return {"X": [0.0] + list(d["X"]) + [1.0], **{k: [np.nan] + list(d[k]) + [np.nan] for k in ("G11", "G22", "G12")}}


def load_tables(kbi_json, method="core_gvdv", md_density=True):
    """KBI tables of every system in SYSTEMS from 02_kbi/kbi_recomputed.json.

    Returns {table key: table}; the first KBI set of a system is stored under its main key and the replicates under
    its replicate keys (SYSTEMS). With md_density, the mean MD number density of the replicates is stored in RHO_MD."""
    kj = json.load(open(kbi_json))
    tabs = {}
    for lab, (key, repkeys, *_r) in SYSTEMS.items():
        sets = kj[lab][method]
        tabs[key] = pad(sets[0])
        for k, d in zip(repkeys, sets):
            tabs[k] = pad(d)
        if md_density and "rho_md" in sets[0]:
            RHO_MD[lab] = np.mean([d["rho_md"] for d in sets], axis=0)
    return tabs


# ---------------------------------------------------------------- SAFT
def saft_eos(eps_ratio, omk):
    """SAFT-VR Mie (6-12) mixture of the two LJ components with eps12 = (1-k) sqrt(eps11 eps22); returns (eos, eps12).
    """
    from sgtpy import component, saftvrmie

    eps2 = EPS1 / eps_ratio
    c1 = component("c1", ms=1.0, sigma=SIG1, eps=EPS1 * 4184 / (KB * NA), lambda_r=12.0, lambda_a=6.0)
    c2 = component("c2", ms=1.0, sigma=SIG2, eps=eps2 * 4184 / (KB * NA), lambda_r=12.0, lambda_a=6.0)
    eos = saftvrmie(c1 + c2)
    e12 = omk * np.sqrt(EPS1 * eps2) * 4184 / NA
    eos.epsij[0, 1] = e12
    eos.epsij[1, 0] = e12
    return eos, omk * np.sqrt(EPS1 * eps2)


def saft_rho(eos, x2):
    return np.array([eos.density(np.array([1 - x, x]), T_SIM, P_SIM, "L") for x in x2]) / 1e6


def saft_gamma(eos, x2):
    lg = np.array([eos.get_lngamma(np.array([1 - x, x]), T_SIM, P_SIM) for x in x2])
    return np.exp(lg[:, 0]), np.exp(lg[:, 1])


# ---------------------------------------------------------------- KBI -> gamma
def gamma_from_kbi(x2, G11, G22, G12, rho):
    """ln gamma_1, ln gamma_2 from the KBIs via the thermodynamic factor, integrated from the pure-component limit."""
    x1 = 1 - x2
    d = G11 + G22 - 2 * G12
    Ga = 1 / (1 + x1 * (x2 * rho) * d)
    Gb = 1 / (1 + x2 * (x1 * rho) * d)

    def integrate(xs, G):
        """Trapezoidal int_1^x (Gamma - 1)/x dx at each composition (Raoult reference: zero at x = 1)."""
        xs = np.append(xs, 1.0)
        G = np.append(G, 1.0)
        o = np.argsort(xs)
        xs, G = xs[o], G[o]
        f = (G - 1) / xs
        cum = np.zeros_like(xs)
        cum[1:] = np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(xs))
        return (cum - cum[-1])[o.argsort()][:-1]

    return integrate(x1, Ga), integrate(x2, Gb)


def margules(x1, A12, A21):
    x2 = 1 - x1
    return x2**2 * (A12 + 2 * (A21 - A12) * x1), x1**2 * (A21 + 2 * (A12 - A21) * x2)


def fit_margules(x1, l1, l2):
    """Joint least-squares three-suffix Margules fit of ln gamma_1, ln gamma_2; returns (A12, A21) and their
    covariance.
    """
    f = least_squares(lambda p: np.hstack(margules(x1, *p)) - np.hstack([l1, l2]), [0.0, 0.0])
    J = f.jac
    s2 = (f.fun**2).sum() / max(len(f.fun) - 2, 1)
    return f.x, np.linalg.inv(J.T @ J) * s2 + 1e-12 * np.eye(2)


def niw_draw(data, kappa0=1e-3):
    """One posterior-predictive draw of the KBI triplet from a Normal-Inverse-Wishart posterior of the replicates."""
    n, d = data.shape
    xbar = data.mean(0)
    S = (data - xbar).T @ (data - xbar)
    kn, nun = kappa0 + n, d + 2 + n
    mun = n * xbar / kn
    Psin = np.eye(d) + S + (kappa0 * n / kn) * np.outer(xbar, xbar)
    Sigma = np.linalg.inv(wishart.rvs(df=nun, scale=np.linalg.inv(Psin)))
    return np.random.multivariate_normal(np.random.multivariate_normal(mun, Sigma / kn), Sigma)


# ---------------------------------------------------------------- SLE
def lnx_eq(T, Tm, H, cp):
    return -(H / R) * (1 / T - 1 / Tm) + (cp / R) * (Tm / T - np.log(Tm / T) - 1)


def liquidus(A12, A21, c1, c2, with_cp=True, x2=np.linspace(0.0, 1.0, 101)):
    """Liquidus of both branches on `x2` and the eutectic (x2e, Te) for Margules parameters A12, A21."""
    xx = np.clip(x2, 1e-6, 1 - 1e-6)
    l1, l2 = margules(1 - xx, A12, A21)

    def Tb(xi, lg, c):
        cc = c if with_cp else (c[0], c[1], 0.0)
        return brentq(lambda T: lnx_eq(T, *cc) - np.log(xi) - lg, 1.0, c[0] - 1e-9)

    T1 = np.array([Tb(1 - xi, g, c1) for xi, g in zip(xx, l1)])
    T2 = np.array([Tb(xi, g, c2) for xi, g in zip(xx, l2)])
    env = np.maximum(T1, T2)  # liquidus on the grid (for plotting)

    # eutectic: intersection of the two branches, solved exactly between the grid points that bracket it
    def branches(x):
        """Liquidus temperatures of the component-1 and component-2 branches at composition x2 = x."""
        x = min(max(x, 1e-6), 1 - 1e-6)
        g1, g2 = margules(np.array([1 - x]), A12, A21)
        return Tb(1 - x, g1[0], c1), Tb(x, g2[0], c2)

    d = T1 - T2
    k = np.nonzero(np.diff(np.sign(d)) != 0)[0]
    if len(k) == 0:  # no crossing on the grid: fall back to the grid minimum
        i = np.argmin(env)
        return env, x2[i], env[i]
    k = k[np.argmin(env[k])]
    xe = brentq(lambda x: np.subtract(*branches(x)), x2[k], x2[k + 1], xtol=1e-10)
    return env, xe, branches(xe)[0]


# ---------------------------------------------------------------- driver
def run_system(tabs, lab, density, nsamp=1000, seed=42):
    """Full KBE pipeline for system `lab`: activity coefficients, Margules fit, liquidus and eutectic.

    Systems with replicate KBI tables are propagated by `nsamp` Monte Carlo realizations (seeded with `seed`);
    the others use the least-squares fit and its covariance. Returns a dict with the fits, bands and eutectics."""
    key, repkeys, eps_ratio, omk, dc = SYSTEMS[lab]
    base = tabs[key]
    X = np.array(base["X"], float)
    m = np.isfinite(np.array(base["G11"], float))
    x2 = X[m]
    eos, eps12 = saft_eos(eps_ratio, omk)
    rho = np.full_like(x2, RHO_CONST) if density == "const" else RHO_MD.get(lab, saft_rho(eos, x2))
    reps = [tabs[k] for k in repkeys if k in tabs]
    c2 = COMP2[eps_ratio]
    xgrid = np.linspace(0.0, 1.0, 101)
    xfit = np.linspace(0.001, 0.999, 500)
    xs = np.linspace(0.0025, 0.9975, 400)
    g1s, g2s = saft_gamma(eos, xs)
    out = dict(
        lab=lab,
        x2=x2,
        rho=rho,
        eps12=eps12,
        omk=omk,
        dc=dc,
        saft=(xs, g1s, g2s),
        reps=len(reps),
        xgrid=xgrid,
        xfit=xfit,
    )
    np.random.seed(seed)
    _PURE_RNG[0] = np.random.default_rng(seed + 1)
    if not reps:  # deterministic (single simulation)
        G = np.column_stack([np.array(base[k], float)[m] for k in ("G11", "G22", "G12")])
        l1, l2 = gamma_from_kbi(x2, G[:, 0], G[:, 1], G[:, 2], rho)
        (a12, a21), cov = fit_margules(1 - x2, l1, l2)
        out.update(
            A=np.array([[a12, a21]]),
            A_err=np.sqrt(np.diag(cov)),
            kbi_g=(np.exp(l1), np.exp(l2)),
            kbi_err=None,
            gfit=np.exp(np.vstack(margules(1 - xfit, a12, a21))),
            band=None,
            lnratio=dict(pts=l1 - l2, pts_err=None, fit=np.subtract(*margules(1 - xfit, a12, a21)), lo=None, hi=None),
        )
        for tag, wc in (("cp", True), ("no", False)):
            env, xe, Te = liquidus(a12, a21, COMP1, c2, wc, xgrid)
            out[tag] = dict(T=env, lo=None, hi=None, xe=xe, Te=Te, xe_lo=xe, xe_hi=xe, Te_lo=Te, Te_hi=Te)
        return out
    A, L1, L2, Tcp, Tno, Ecp, Eno = [], [], [], [], [], [], []
    for _ in range(nsamp):
        G = np.array(
            [
                niw_draw(np.array([[r["G11"][i], r["G22"][i], r["G12"][i]] for r in reps], float))
                for i in np.nonzero(m)[0]
            ]
        )
        l1, l2 = gamma_from_kbi(x2, G[:, 0], G[:, 1], G[:, 2], rho)
        (a12, a21), cov = fit_margules(1 - x2, l1, l2)
        a12, a21 = np.random.multivariate_normal([a12, a21], cov)
        A.append((a12, a21))
        L1.append(l1)
        L2.append(l2)
        c1d, c2d = draw_pure(COMP1, COMP1_U), draw_pure(c2, COMP2_U[eps_ratio])
        e, xe, Te = liquidus(a12, a21, c1d, c2d, True, xgrid)
        Tcp.append(e)
        Ecp.append((xe, Te))
        e, xe, Te = liquidus(a12, a21, c1d, c2d, False, xgrid)
        Tno.append(e)
        Eno.append((xe, Te))
    A = np.array(A)
    L1 = np.array(L1)
    L2 = np.array(L2)
    LR = L1 - L2
    L1 = np.exp(L1)
    L2 = np.exp(L2)
    lr = np.array([np.subtract(*margules(1 - xfit, *a)) for a in A])
    out.update(
        lnratio=dict(
            pts=LR.mean(0),
            pts_err=LR.std(0, ddof=1),
            fit=lr.mean(0),
            lo=np.percentile(lr, 2.5, 0),
            hi=np.percentile(lr, 97.5, 0),
        )
    )
    g = np.array([np.exp(np.vstack(margules(1 - xfit, *a))) for a in A])
    out.update(
        A=A,
        A_err=A.std(0, ddof=1),
        kbi_g=(L1.mean(0), L2.mean(0)),
        kbi_err=(L1.std(0, ddof=1), L2.std(0, ddof=1)),
        gfit=g.mean(0),
        band=(np.percentile(g, 2.5, 0), np.percentile(g, 97.5, 0)),
    )
    for tag, Tc, E in (("cp", np.array(Tcp), np.array(Ecp)), ("no", np.array(Tno), np.array(Eno))):
        out[tag] = dict(
            T=Tc.mean(0),
            lo=np.percentile(Tc, 2.5, 0),
            hi=np.percentile(Tc, 97.5, 0),
            xe=E[:, 0].mean(),
            Te=E[:, 1].mean(),
            xe_lo=np.percentile(E[:, 0], 2.5),
            xe_hi=np.percentile(E[:, 0], 97.5),
            Te_lo=np.percentile(E[:, 1], 2.5),
            Te_hi=np.percentile(E[:, 1], 97.5),
        )
    return out


# ---------------------------------------------------------------- plots (paper style)
STYLE = {
    "text.usetex": False,
    "font.family": "serif",
    "mathtext.fontset": "cm",
    "axes.edgecolor": "black",
    "axes.linewidth": 3.0,
    "xtick.color": "black",
    "ytick.color": "black",
    "text.color": "black",
    "figure.dpi": 300,
}


def _axes_style(ax, ylabel, yticks=None):
    """Axis labels, ticks and spine widths of the paper style (x axis: x2 from 0 to 1)."""
    ax.set_xlabel(r"$x_{2}$", fontsize=35, labelpad=10)
    ax.set_ylabel(ylabel, fontsize=35, labelpad=10)
    ax.set_xlim(0.0, 1.0)
    ax.set_xticks(np.arange(0, 1.1, 0.2))
    if yticks is not None:
        ax.set_yticks(yticks)
    ax.grid(False)
    ax.tick_params(axis="both", which="major", labelsize=26, pad=8, direction="out", width=2.5, length=7)
    ax.tick_params(axis="both", which="minor", direction="out", width=1.5, length=4)
    for sp in ax.spines.values():
        sp.set_linewidth(2.5)
    for lb in ax.get_xticklabels() + ax.get_yticklabels():
        lb.set_fontweight("normal")


def plot_gamma(r, path, panel=None, legend=True):
    """Activity coefficients of one system (KBI points, Margules fit with band, SAFT-VR Mie) -> `path` (.png and .pdf).
    """
    import matplotlib.pyplot as plt

    plt.rcParams.update(STYLE)
    fig, ax = plt.subplots(figsize=(7, 5), dpi=300)
    x2f = r["xfit"]  # gfit was evaluated at x1 = 1 - xfit, i.e. x2 = xfit
    if r["band"] is not None:
        ax.fill_between(x2f, r["band"][0][0], r["band"][1][0], color="royalblue", alpha=0.18)
        ax.fill_between(x2f, r["band"][0][1], r["band"][1][1], color="crimson", alpha=0.18)
    ax.plot(
        x2f, r["gfit"][0], color="royalblue", linestyle="-", linewidth=3.0, label=r"$\gamma_{1}\ \mathrm{Margules}$"
    )
    ax.plot(x2f, r["gfit"][1], color="crimson", linestyle="-", linewidth=3.0, label=r"$\gamma_{2}\ \mathrm{Margules}$")
    xs, g1s, g2s = r["saft"]
    ax.plot(xs, g1s, color="royalblue", linestyle="--", linewidth=3.0, alpha=0.9, label=r"$\gamma_{1}\ \mathrm{SAFT}$")
    ax.plot(xs, g2s, color="crimson", linestyle="--", linewidth=3.0, alpha=0.9, label=r"$\gamma_{2}\ \mathrm{SAFT}$")
    g1, g2 = r["kbi_g"]
    if r["kbi_err"] is not None:
        ax.errorbar(
            r["x2"],
            g1,
            yerr=r["kbi_err"][0],
            fmt="o",
            markersize=8,
            markeredgewidth=1.8,
            markeredgecolor="black",
            markerfacecolor="royalblue",
            ecolor="royalblue",
            capsize=4,
            linestyle="None",
            label=r"$\gamma_{1}\ \mathrm{KBI}$",
        )
        ax.errorbar(
            r["x2"],
            g2,
            yerr=r["kbi_err"][1],
            fmt="s",
            markersize=8,
            markeredgewidth=1.8,
            markeredgecolor="black",
            markerfacecolor="crimson",
            ecolor="crimson",
            capsize=4,
            linestyle="None",
            label=r"$\gamma_{2}\ \mathrm{KBI}$",
        )
    else:
        ax.plot(
            r["x2"],
            g1,
            linestyle="None",
            marker="o",
            markersize=8,
            markeredgewidth=1.8,
            markeredgecolor="black",
            markerfacecolor="royalblue",
            label=r"$\gamma_{1}\ \mathrm{KBI}$",
        )
        ax.plot(
            r["x2"],
            g2,
            linestyle="None",
            marker="s",
            markersize=8,
            markeredgewidth=1.8,
            markeredgecolor="black",
            markerfacecolor="crimson",
            label=r"$\gamma_{2}\ \mathrm{KBI}$",
        )
    _axes_style(ax, r"$\gamma$")
    ax.set_ylim(0.0, 1.1)
    ax.set_yticks(np.arange(0, 1.01, 0.2))
    if legend:
        ax.legend(
            loc="lower center",
            bbox_to_anchor=(0.44, 0.02),
            fontsize=20,
            frameon=False,
            ncol=2,
            handlelength=1.6,
            handletextpad=0.4,
            labelspacing=0.25,
            columnspacing=0.8,
        )
    if panel:
        ax.text(
            0.95, 0.05, f"({panel})", transform=ax.transAxes, fontsize=28, fontweight="bold", va="bottom", ha="right"
        )
    fig.tight_layout()
    fig.savefig(path, dpi=300, bbox_inches="tight")
    fig.savefig(os.path.splitext(path)[0] + ".pdf", bbox_inches="tight")
    plt.close(fig)


def _dc_points(ax, dc):
    """Draw the DC liquidus estimates with their melt (upper) and growth (lower) bounds."""
    x = np.asarray(dc["x2"], float)
    T = np.asarray(dc["T"], float)
    liq = np.asarray(dc.get("liq", T + np.asarray(dc.get("err", 0), float)), float)
    cry = np.asarray(dc.get("cry", T - np.asarray(dc.get("err", 0), float)), float)
    ax.plot(
        x,
        T,
        linestyle="None",
        marker="x",
        color="black",
        markersize=10,
        markeredgewidth=2.5,
        label=r"$\mathrm{Liquidus\ estimate}$",
        zorder=12,
    )
    ax.plot(
        x,
        liq,
        linestyle="None",
        marker="o",
        markersize=9,
        markerfacecolor="white",
        markeredgecolor="black",
        markeredgewidth=2.0,
        label=r"$\mathrm{Crystal\ melts}$",
        zorder=11,
    )
    ax.plot(
        x,
        cry,
        linestyle="None",
        marker="o",
        markersize=9,
        markerfacecolor="black",
        markeredgecolor="black",
        markeredgewidth=1.5,
        label=r"$\mathrm{Crystal\ grows}$",
        zorder=11,
    )


def plot_sle(r, path, panel=None, both=False, yticks=(50, 60, 70, 80, 90, 100), ylim=(48, 102), dc=True, ideal=False):
    """KBE phase diagram of one system (liquidus, 95 % band, eutectic; optional DC points, ideal curve, no-Delta_m c_p
    curve).
    """
    import matplotlib.pyplot as plt

    plt.rcParams.update(STYLE)
    fig, ax = plt.subplots(figsize=(7, 5), dpi=300)
    x = r["xgrid"]
    series = (
        [("no", "royalblue", r"\mathrm{no}", 0.15), ("cp", "crimson", r"\mathrm{with}", 0.18)]
        if both
        else [("cp", "crimson", r"\mathrm{with}", 0.18)]
    )
    for tag, col, word, al in series:
        d = r[tag]
        if d["lo"] is not None:
            ax.fill_between(
                x, d["lo"], d["hi"], color=col, alpha=al, label=rf"$95\%\ \mathrm{{CI,}}\ {word}\ \Delta_m c_p$"
            )
        ax.plot(x, d["T"], color=col, linewidth=3.0, linestyle="-", label=rf"$\mathrm{{Mean,}}\ {word}\ \Delta_m c_p$")
        ax.plot(
            d["xe"],
            d["Te"],
            marker="o",
            markersize=9,
            markerfacecolor=col,
            markeredgecolor="black",
            linestyle="None",
            label=rf"$\mathrm{{Eutectic,}}\ {word}\ \Delta_m c_p$",
            zorder=10,
        )
    if ideal:  # ideal-solution liquidus (gamma_i = 1), same pure-component inputs
        env_id, xe_id, Te_id = liquidus(0.0, 0.0, COMP1, COMP2[SYSTEMS[r["lab"]][2]], True, x)
        ax.plot(
            x, env_id, color="black", linewidth=2.5, linestyle="--", label=r"$\mathrm{Ideal}\ (\gamma_i = 1)$", zorder=8
        )
    if dc and r["dc"]:
        _dc_points(ax, r["dc"])
    if panel:
        ax.text(
            0.95, 0.05, f"({panel})", transform=ax.transAxes, fontsize=28, fontweight="bold", va="bottom", ha="right"
        )
    _axes_style(ax, r"$T\ \mathrm{(K)}$", yticks)
    ax.set_ylim(*ylim)
    ax.minorticks_on()
    ax.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, 1.0),
        fontsize=(14 if both else 16),
        frameon=False,
        ncol=2,
        handlelength=1.6,
        handletextpad=0.4,
        labelspacing=0.3,
        columnspacing=0.8,
    )
    fig.tight_layout()
    fig.savefig(path, dpi=300, bbox_inches="tight")
    fig.savefig(os.path.splitext(path)[0] + ".pdf", bbox_inches="tight")
    plt.close(fig)


def plot_kbe_vs_ideal(res, labs, path):
    """SI figure: KBE liquidus (mean, 95% CI, with Delta_m c_p) vs the ideal liquidus (gamma_i = 1, same pure-component
    inputs) for the DC-validated systems, 2x2 panels; no DC points."""
    import matplotlib.pyplot as plt

    plt.rcParams.update(STYLE)
    fig, axs = plt.subplots(2, 2, figsize=(14, 10), dpi=300)
    axs = axs.ravel()
    for ax, lab, p in zip(axs, labs, "ABCD"):
        r = res[lab]
        x = r["xgrid"]
        d = r["cp"]
        c2 = COMP2[SYSTEMS[lab][2]]
        env_id, xe_id, Te_id = liquidus(0.0, 0.0, COMP1, c2, True, x)
        if d["lo"] is not None:
            ax.fill_between(x, d["lo"], d["hi"], color="crimson", alpha=0.18, lw=0, label=r"$\mathrm{KBE,\ 95\%\ CI}$")
        ax.plot(x, d["T"], color="crimson", lw=3.0, label=r"$\mathrm{KBE}$")
        ax.plot(x, env_id, color="black", lw=2.5, ls="--", label=r"$\mathrm{Ideal}\ (\gamma_i = 1)$")
        ax.plot(d["xe"], d["Te"], "o", ms=9, mfc="crimson", mec="black", ls="None", zorder=10)
        ax.plot(xe_id, Te_id, "o", ms=9, mfc="white", mec="black", ls="None", zorder=10)
        _axes_style(ax, r"$T\ \mathrm{(K)}$", (40, 50, 60, 70, 80, 90))
        ax.set_ylim(38, 92)
        ax.minorticks_on()
        ax.text(0.95, 0.05, f"({p})", transform=ax.transAxes, fontsize=28, fontweight="bold", va="bottom", ha="right")
        ax.text(
            0.5,
            0.97,
            rf"$(1-k) = {r['omk']}$"
            + (r", $\varepsilon_{11}/\varepsilon_{22} = 1.1$" if SYSTEMS[lab][2] != 1.0 else ""),
            transform=ax.transAxes,
            fontsize=20,
            ha="center",
            va="top",
        )
    axs[0].legend(
        loc="lower left", bbox_to_anchor=(0.0, 0.0), fontsize=17, frameon=False, handlelength=1.8, labelspacing=0.3
    )
    fig.tight_layout(w_pad=2.0, h_pad=1.5)
    fig.savefig(path, dpi=300, bbox_inches="tight")
    fig.savefig(os.path.splitext(path)[0] + ".pdf", bbox_inches="tight")
    plt.close(fig)


def plot_lnratio(res, labs, path):
    """SI Fig. S13: ln(gamma1/gamma2) vs x1 for the DC-validated systems (Prausnitz Ch. 6 comparison)."""
    import matplotlib.pyplot as plt

    plt.rcParams.update(STYLE)
    fig, ax = plt.subplots(figsize=(7, 5), dpi=300)
    ax.axhline(0.0, color="black", linestyle="--", linewidth=2.0, alpha=0.8, zorder=1, label="Ideal")
    sty = {"F": ("#1f77b4", "o"), "H": ("#2ca02c", "s"), "J": ("#d62728", "^"), "O": ("#9467bd", "D")}
    for lab in labs:
        r = res[lab]
        col, mk = sty[lab]
        x1 = 1 - r["x2"]
        x1f = 1 - r["xfit"]
        d = r["lnratio"]
        if d["lo"] is not None:
            ax.fill_between(x1f, d["lo"], d["hi"], color=col, alpha=0.18, linewidth=0)
        ax.plot(x1f, d["fit"], color=col, linewidth=3.0, label=rf"$(1-k)={r['omk']}$")
        if d["pts_err"] is not None:
            ax.errorbar(
                x1,
                d["pts"],
                yerr=d["pts_err"],
                fmt=mk,
                markersize=9,
                markeredgewidth=1.5,
                markeredgecolor="black",
                markerfacecolor=col,
                ecolor=col,
                capsize=3,
                linestyle="None",
            )
        else:
            ax.plot(
                x1,
                d["pts"],
                linestyle="None",
                marker=mk,
                markersize=9,
                markeredgewidth=1.5,
                markeredgecolor="black",
                markerfacecolor=col,
            )
    _axes_style(ax, r"$\ln(\gamma_{1}/\gamma_{2})$")
    ax.set_xlabel(r"$x_{1}$", fontsize=35, labelpad=10)
    ax.set_ylim(-1.0, 1.5)
    ax.set_yticks([-1.0, -0.5, 0.0, 0.5, 1.0, 1.5])
    ax.legend(loc="upper left", fontsize=20, frameon=False, handlelength=1.8, handletextpad=0.5, labelspacing=0.3)
    fig.tight_layout()
    fig.savefig(path, dpi=300, bbox_inches="tight")
    fig.savefig(os.path.splitext(path)[0] + ".pdf", bbox_inches="tight")
    plt.close(fig)


def plot_family(res, labs, path, panel, ideal_label=r"$\gamma_i = 1$", yticks=(40, 50, 60, 70, 80), ylim=(38, 90)):
    """SI Fig. S17: KBE phase diagrams (with Delta_m c_p) for a set of (1-k) values vs the ideal limit."""
    import matplotlib.pyplot as plt

    plt.rcParams.update(STYLE)
    fig, ax = plt.subplots(figsize=(7, 5), dpi=300)
    c2 = COMP2[1.0]
    xg = np.linspace(0.0, 1.0, 101)
    env, _, _ = liquidus(0.0, 0.0, COMP1, c2, True, xg)
    ax.plot(xg, env, color="black", linestyle="--", linewidth=3.5, label=ideal_label, zorder=3)
    cols = ["black", "royalblue", "crimson", "forestgreen", "mediumpurple"]
    mks = ["o", "s", "^", "D", "v"]
    for i, lab in enumerate(labs):
        r = res[lab]
        T = r["cp"]["T"]
        x = r["xgrid"]
        ax.plot(
            x,
            T,
            color=cols[i],
            linewidth=3.0,
            marker=mks[i],
            markevery=10,
            markersize=10,
            markeredgecolor="black",
            markeredgewidth=1.5,
            label=rf"$1-k={r['omk']}$",
            zorder=4,
        )
    _axes_style(ax, r"$T\ \mathrm{(K)}$", yticks)
    ax.set_ylim(*ylim)
    ax.minorticks_on()
    ax.text(0.05, 0.98, f"({panel})", transform=ax.transAxes, fontsize=28, fontweight="bold", va="top", ha="left")
    ax.legend(
        loc="lower left",
        bbox_to_anchor=(0.0, 0.0),
        fontsize=17,
        frameon=False,
        handlelength=2.0,
        handletextpad=0.5,
        labelspacing=0.25,
    )
    fig.tight_layout()
    fig.savefig(path, dpi=300, bbox_inches="tight")
    fig.savefig(os.path.splitext(path)[0] + ".pdf", bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------- main
if __name__ == "__main__":
    import matplotlib

    matplotlib.use("Agg")
    _HERE = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(_HERE, "..", "figures"))
    ap.add_argument("--kbi-only", action="store_true")
    ap.add_argument("--density", choices=["saft", "const"], default="saft")
    ap.add_argument("--nsamp", type=int, default=1000)
    ap.add_argument("--kbi-json", default=os.path.join(_HERE, "..", "02_kbi", "kbi_recomputed.json"))
    ap.add_argument(
        "--kbi-method", default="core_gvdv", choices=["original", "core", "core_gvdv", "core_sigma", "core_gvdv_sigma"]
    )
    ap.add_argument(
        "--md-density",
        action="store_true",
        default=True,
        help="use N/V of each KBI run (from the json) instead of the SAFT proxy (paper setting; default)",
    )
    ap.add_argument(
        "--no-md-density", dest="md_density", action="store_false", help="use the SAFT density proxy instead"
    )
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    PURE_UNC = not a.kbi_only
    tabs = load_tables(a.kbi_json, a.kbi_method, a.md_density)
    print(f"KBI tables read from {a.kbi_json} (method: {a.kbi_method}; MD densities: {bool(a.md_density)})")
    res = {}
    for lab in SYSTEMS:
        res[lab] = run_system(tabs, lab, a.density, nsamp=a.nsamp)
    print(f"\n=== number density in Gamma: {'MD N/V of the KBI runs' if a.md_density else a.density} ===\nMargules parameters (mean; 95% interval or LS error):")
    for lab, r in res.items():
        A = r["A"]
        if r["reps"]:
            q = np.percentile(A, [2.5, 97.5], axis=0)
            print(
                f"{lab}  (1-k)={r['omk']:<5} A12 = {A[:,0].mean():+.3f} [{q[0,0]:+.3f}, {q[1,0]:+.3f}]  A21 = {A[:,1].mean():+.3f} [{q[0,1]:+.3f}, {q[1,1]:+.3f}]  g1inf={np.exp(A[:,0].mean()):.2f} g2inf={np.exp(A[:,1].mean()):.2f}"
            )
        else:
            print(
                f"{lab}  (1-k)={r['omk']:<5} A12 = {A[0,0]:+.3f} ± {r['A_err'][0]:.3f}  A21 = {A[0,1]:+.3f} ± {r['A_err'][1]:.3f}  g1inf={np.exp(A[0,0]):.2f} g2inf={np.exp(A[0,1]):.2f}"
            )
    print("\nEutectic coordinates (with / without Delta_m c_p):")
    for lab in ["F", "H", "J", "O"]:
        r = res[lab]
        print(
            f"{lab}  with: x2e = {r['cp']['xe']:.3f} [{r['cp']['xe_lo']:.3f},{r['cp']['xe_hi']:.3f}]  Te = {r['cp']['Te']:.2f} [{r['cp']['Te_lo']:.2f},{r['cp']['Te_hi']:.2f}] K   "
            f"without: x2e = {r['no']['xe']:.3f}  Te = {r['no']['Te']:.2f} [{r['no']['Te_lo']:.2f},{r['no']['Te_hi']:.2f}] K"
        )
    print("\nrho(x2) used [mol/cm3], system F:", np.round(res["F"]["rho"], 4))
    for i, lab in enumerate(MAIN_GAMMA):
        plot_gamma(res[lab], f"{a.out}/fig10_{lab}.png", panel="ABC"[i])
        plot_sle(res[lab], f"{a.out}/fig11_{lab}.png", panel="ABC"[i])
        plot_sle(res[lab], f"{a.out}/figS13_{lab}.png", panel="ABC"[i], both=True, dc=False)
    plot_sle(res["O"], f"{a.out}/fig12_O.png", yticks=(40, 50, 60, 70, 80, 90, 100), ylim=(38, 102))
    for lab in SI_GAMMA:
        plot_gamma(res[lab], f"{a.out}/figS9_{lab}.png", legend=(lab == "A"))  # one legend for the grid (panel A)
    plot_lnratio(res, ["F", "H", "J"], f"{a.out}/figS11_lnratio.png")
    plot_family(
        res, ["A", "J", "K", "L"], f"{a.out}/figS_family_a.png", "A", yticks=(30, 40, 50, 60, 70, 80, 90), ylim=(22, 90)
    )
    plot_family(
        res,
        ["A", "F", "G", "H", "J"],
        f"{a.out}/figS_family_b.png",
        "B",
        yticks=(30, 40, 50, 60, 70, 80, 90),
        ylim=(22, 90),
    )
    for lab in ["A", "G", "I", "K", "L"]:
        r = res[lab]
        print(f"{lab} (1-k)={r['omk']}: x2e = {r['cp']['xe']:.3f}  Te = {r['cp']['Te']:.2f} K (with cp)")
    plot_kbe_vs_ideal(res, ["F", "H", "J", "O"], f"{a.out}/figS_kbe_ideal.png")  # SI Fig. S12 (KBE vs ideal)
    summary = {}  # Tables 5, S8, S9 in machine-readable form
    for lab, r in res.items():
        A = r["A"]
        e = {"one_minus_k": r["omk"], "replicates": bool(r["reps"])}
        if r["reps"]:
            q = np.percentile(A, [2.5, 97.5], axis=0)
            e.update(A12=A[:, 0].mean(), A12_ci=[q[0, 0], q[1, 0]], A21=A[:, 1].mean(), A21_ci=[q[0, 1], q[1, 1]])
        else:
            e.update(A12=A[0, 0], A12_err=r["A_err"][0], A21=A[0, 1], A21_err=r["A_err"][1])
        e.update(g1inf=float(np.exp(e["A12"])), g2inf=float(np.exp(e["A21"])))
        e["eutectic_with_cp"] = {
            k: r["cp"][k] for k in ("xe", "Te", "xe_lo", "xe_hi", "Te_lo", "Te_hi") if k in r["cp"]
        }
        e["eutectic_without_cp"] = {
            k: r["no"][k] for k in ("xe", "Te", "xe_lo", "xe_hi", "Te_lo", "Te_hi") if k in r["no"]
        }
        summary[lab] = e
    json.dump(summary, open(f"{a.out}/results_gamma_sle.json", "w"), indent=1, default=float)
    print("figures written to", a.out)
