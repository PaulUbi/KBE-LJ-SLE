#!/usr/bin/env python3
"""
figS6_rdf_triptych.py -- SI Fig. S6: RDFs g11, g22, g12 at x2 = 0.1, 0.5 and 0.9 for (1-k) = 1.0-1.8
(systems A, L, M, N and P), from the TRAVIS RDF files in 02_kbi/data.

RDFs smoothed with gaussian_filter1d(g, 1); legend in (1-k), panel labels (A)-(C) as in the paper. The
(1-k) = 1.0 curves are from the single-run system A folder K=0 (x2 = 0.1, 0.5 and 0.9 are not affected by the
duplicated x2 = 0.7 files; see K=0/clean_replicates/README.md). The PNGs in the paper were cropped
after plotting, so they are not byte-identical to this output; the plotted data are the same.

Usage: python3 figS6_rdf_triptych.py [--data 02_kbi/data] [--out figures]
Writes si_rdf_x0p1.png, si_rdf_x0p5.png, si_rdf_x0p9.png.
"""
import argparse, os
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter1d

HERE = os.path.dirname(os.path.abspath(__file__))
SERIES = [  # (folder, 1-k, colour), drawn in this order (largest 1-k first, as in the paper legend)
    ("K=-0.8", 1.8, "black"),
    ("K=-0.6", 1.6, "tab:blue"),
    ("K=-0.4", 1.4, "tab:red"),
    ("K=-0.2", 1.2, "tab:green"),
    ("K=0", 1.0, "tab:purple"),
]
PAIRS = [("11", r"$g_{11}(r)$"), ("22", r"$g_{22}(r)$"), ("12", r"$g_{12}(r)$")]


def read_rdf(path):
    d = np.loadtxt(path, delimiter=";", comments="#")
    return d[:, 0] / 1000.0, gaussian_filter1d(d[:, 1], 1)  # pm -> nm


def main():
    """Write si_rdf_x0p1/0p5/0p9.png: g11, g22, g12 for (1-k) = 1.0-1.8 at one composition each."""
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default=os.path.join(HERE, "data"))
    ap.add_argument("--out", default=os.path.join(HERE, "..", "figures"))
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    base = os.path.join(a.data, "sig_ratio=0.85(eps_ratio=1)")
    plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "axes.linewidth": 3.0, "figure.dpi": 300})
    for comp, tag in ((1, "0p1"), (5, "0p5"), (9, "0p9")):
        fig, axes = plt.subplots(1, 3, figsize=(15, 5), sharey=True)
        for ax, (pair, ylab), lab in zip(axes, PAIRS, "ABC"):
            for folder, omk, col in SERIES:
                r, g = read_rdf(os.path.join(base, folder, f"rdf_{pair}({comp:02d}).csv"))
                ax.plot(r, g, color=col, lw=3.0, label=rf"$1-k = {omk:.1f}$")
            ax.set_xlabel(r"$r\ \mathrm{(nm)}$", fontsize=26)
            ax.set_ylabel(ylab, fontsize=26)
            ax.tick_params(labelsize=20, width=2.5, length=7)
            ax.text(
                0.95, 0.95, f"({lab})", transform=ax.transAxes, fontsize=24, fontweight="bold", ha="right", va="top"
            )
        axes[0].set_xlim(-0.1, 4.3)
        axes[1].legend(loc="upper center", fontsize=18, frameon=False, handlelength=2.5)
        fig.tight_layout(w_pad=2.0)
        fig.savefig(os.path.join(a.out, f"si_rdf_x{tag}.png"), dpi=300, bbox_inches="tight", facecolor="white")
        plt.close(fig)
    print("wrote si_rdf_x0p1/0p5/0p9.png to", a.out)


if __name__ == "__main__":
    main()
