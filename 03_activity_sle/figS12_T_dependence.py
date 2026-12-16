#!/usr/bin/env python3
"""
figS12_T_dependence.py -- SI Fig. S11 (Constant_T_justify.png): SAFT-VR Mie (6-12) activity coefficients
gamma_1 and gamma_2 of the binary LJ mixture with sigma11/sigma22 = 0.85,
eps11 = eps22 = 0.238122 kcal/mol and (1-k) = 1.05 (system J), over x1 = 0-1 and T = 50-100 K at 1 atm.

T runs from 100 to 50 K in 20 steps. The figure uses the Arial font; on systems without Arial matplotlib
falls back to DejaVu Sans, which changes only the lettering.

Usage: python3 figS12_T_dependence.py [--out figures/Constant_T_justify.png]   (needs sgtpy; ~1 min)
Output: figures/Constant_T_justify.png (or --out).
"""
import argparse, os
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sgtpy import component, saftvrmie

KB, NA = 1.380649e-23, 6.02214076e23
SIG1 = 3.405
SIG2 = SIG1 / 0.85  # A
EPS1 = EPS2 = 0.238122 * 4184 / (KB * NA)  # kcal/mol -> K
KIJ = -0.05  # eps12 = (1 - kij) sqrt(eps11 eps22), (1-k) = 1.05
P = 1.01325e5  # Pa
T0, TF, NT, NX = 100.0, 50.0, 20, 100


def main():
    """Compute SAFT-VR Mie gamma_1, gamma_2 over x1 for T = 100-50 K and write Constant_T_justify.png."""
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--out",
        default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "figures", "Constant_T_justify.png"),
    )
    a = ap.parse_args()
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    c1 = component("comp1", ms=1.0, sigma=SIG1, eps=EPS1, lambda_r=12.0, lambda_a=6.0)
    c2 = component("comp2", ms=1.0, sigma=SIG2, eps=EPS2, lambda_r=12.0, lambda_a=6.0)
    mix = c1 + c2
    eos = saftvrmie(mix)
    e12 = np.sqrt(mix.eps[0] * mix.eps[1]) * (1 - KIJ)
    eos.epsij[0, 1] = eos.epsij[1, 0] = e12
    x1 = np.linspace(1e-10, 1 - 1e-10, NX)
    T = np.linspace(T0, TF, NT)
    g1, g2 = (np.zeros((NX, NT)) for _ in range(2))
    for i in range(NX):
        for j in range(NT):
            x = np.array([x1[i], 1 - x1[i]])
            lg = eos.get_lngamma(x, T[j], P)
            g1[i, j], g2[i, j] = np.exp(lg)
    plt.rc("font", weight="normal", size=12, family="arial")
    plt.rc("axes", titlesize=12)
    X, Y = np.meshgrid(x1, T)
    fig, axes = plt.subplots(1, 2, figsize=(3.93701 * 2, 3.1496), dpi=300, constrained_layout=True)
    for ax, (data, title, cmap) in zip(
        axes, [(g1, r"Activity coefficient $\gamma_1$", "viridis"), (g2, r"Activity coefficient $\gamma_2$", "viridis")]
    ):
        pcm = ax.pcolormesh(X, Y, data.T, cmap=cmap, shading="auto")
        ax.set_xlabel(r"Mole fraction $x_1$")
        ax.set_xlim(0, 1)
        ax.set_ylim(TF, T0)
        ax.set_xticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
        ax.set_ylabel("Temperature [K]")
        ax.set_title(title)
        fig.colorbar(pcm, ax=ax)
    fig.savefig(a.out, dpi=300, bbox_inches="tight")
    print("wrote", a.out)


if __name__ == "__main__":
    main()
