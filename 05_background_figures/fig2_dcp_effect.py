#!/usr/bin/env python3
"""
fig2_dcp_effect.py -- Fig. 2 of the main text: effect of Delta_m c_p on the ideal
SLE phase diagram of the reference system of Fig. 1A (system A: Tm,1 = Tm,2 = 82.5 K,
Delta_m h,1 = 1102.8 J/mol, Delta_m h,2 = 1099.4 J/mol, the computed values of Table 4, gamma_i = 1), for
Delta_m c_p = 0, 1.0, 10.3 and 20.0 J/(mol K) applied to both components (illustrative values;
the computed LJ value, 7.61, is in Table S2).

Also prints the eutectic coordinates of SI Table S2.
Usage (from the repository root): python3 05_background_figures/fig2_dcp_effect.py --out figures/dcp_effect.pdf
"""
import argparse
import numpy as np
import sys as _sys, os as _os

_REPO = _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..")
_sys.path[:0] = [_os.path.join(_REPO, "02_kbi"), _os.path.join(_REPO, "03_activity_sle")]  # repo layout
import kbe_gamma_sle_density as K

TM1, DH1 = 82.5, 1102.82  # component 1 (Ar), Table 4 of the main text
TM2, DH2 = 82.5, 1099.4  # component 2, eps11/eps22 = 1.0 (system A), Table 4
CASES = [
    (0.0, "black", "--", r"$\Delta_m c_p = 0$"),
    (1.0, "royalblue", "-", r"$\Delta_m c_p = 1.0\ \mathrm{J\,mol^{-1}\,K^{-1}}$"),
    (10.3, "forestgreen", "-", r"$\Delta_m c_p = 10.3\ \mathrm{J\,mol^{-1}\,K^{-1}}$"),
    (20.0, "crimson", "-", r"$\Delta_m c_p = 20.0\ \mathrm{J\,mol^{-1}\,K^{-1}}$"),
]


def branch_T(xi, c):
    """Liquidus temperature of an ideal branch: first root of Eq. 1 below Tm (scanning downward), i.e. the root
    continuously connected to the Delta_m c_p = 0 solution; for large Delta_m c_p Eq. 1 has a second, lower root."""
    from scipy.optimize import brentq

    f = lambda T: K.lnx_eq(T, *c) - np.log(xi)
    Ts = np.arange(c[0] - 1e-6, 1.0, -0.05)
    v = np.array([f(T) for T in Ts])
    k = np.nonzero(np.sign(v[1:]) != np.sign(v[:-1]))[0][0]
    return brentq(f, Ts[k + 1], Ts[k])


def main():
    """Draw the ideal liquidus for each Delta_m c_p case, print the eutectics (Table S2), save `--out`."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="dcp_effect.png")
    a = ap.parse_args()
    plt.rcParams.update(K.STYLE)
    fig, ax = plt.subplots(figsize=(6.9, 4.9), dpi=300)
    x = np.linspace(0.0, 1.0, 401)
    for cp, col, ls, lab in CASES:
        from scipy.optimize import brentq

        c1, c2 = (TM1, DH1, cp), (TM2, DH2, cp)
        # component-1 branch: x1 = 1 - x2; component-2 branch: x2; liquidus = upper envelope
        b1 = lambda x2: branch_T(1 - x2, c1) if x2 > 0 else TM1
        b2 = lambda x2: branch_T(x2, c2) if x2 < 1 else TM2
        xe = brentq(lambda x2: b1(x2) - b2(x2), 0.4, 0.6, xtol=1e-10)
        Te = b1(xe)
        env = np.array([b1(xi) if xi <= xe else b2(xi) for xi in x])
        ax.plot(x, env, color=col, ls=ls, lw=3.0 if ls == "-" else 2.5, label=lab, zorder=3)
        ax.plot(xe, Te, "o", ms=9, mfc=col, mec="black", zorder=5)
        print(f"Delta_m c_p = {cp:5.2f}: x2e = {xe:.3f}, Te = {Te:.2f} K")
    K._axes_style(ax, r"$T\ \mathrm{(K)}$", (40, 50, 60, 70, 80, 90, 100))
    ax.set_ylim(38, 102)
    ax.legend(
        loc="upper center", bbox_to_anchor=(0.5, 1.0), fontsize=16, frameon=False, handlelength=1.8, labelspacing=0.3
    )
    fig.tight_layout()
    fig.savefig(a.out, dpi=300, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
