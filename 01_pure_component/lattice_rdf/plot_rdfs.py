#!/usr/bin/env python3
"""
plot_rdfs.py -- SI Fig. S2 (fcc / bcc RDFs before and after NPT).

Inputs: data/rdf_{before,after}_{fcc,bcc}.csv, TRAVIS output (r in pm; g(r)) of the runs of
inputs/in.lmp.crystal_packing_{fcc,bcc}.txt (TRAVIS inputs in inputs/travis/).
"Before NPT" is the minimized perfect lattice; "after NPT" is the end of the 50 K, 1 atm NPT run.

Usage:  python3 plot_rdfs.py [--data data] [--out ../../figures]
"""
import argparse, os
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter1d

FILTER_LENGTH = 1
PM_TO_NM = 1000.0
plt.rcParams.update(
    {
        "text.usetex": False,
        "font.family": "serif",
        "mathtext.fontset": "cm",
        "axes.edgecolor": "black",
        "axes.linewidth": 2.5,
        "axes.facecolor": "white",
        "figure.facecolor": "white",
        "savefig.facecolor": "white",
        "xtick.color": "black",
        "ytick.color": "black",
        "text.color": "black",
        "figure.dpi": 300,
    }
)


def plot(files, labels, colors, out, legend_fs):
    """Plot the smoothed TRAVIS RDFs in `files` (r converted from pm to nm) into one figure `out`."""
    fig, ax = plt.subplots(figsize=(7, 5), dpi=300, facecolor="white")
    for f, lab, col in zip(files, labels, colors):
        df = pd.read_csv(f, sep=";", skipinitialspace=True)
        r = df.iloc[:, 0].to_numpy(dtype=float) / PM_TO_NM
        g = gaussian_filter1d(df.iloc[:, 1].to_numpy(dtype=float), FILTER_LENGTH)
        ax.plot(r, g, linewidth=3.0, color=col, label=lab)
    ax.set_xlabel(r"$r\ \mathrm{(nm)}$", fontsize=32, labelpad=10, fontweight="bold")
    ax.set_ylabel(r"$g(r)$", fontsize=32, labelpad=10, fontweight="bold")
    ax.tick_params(axis="both", which="major", labelsize=22, pad=8, direction="out", width=2.5, length=7)
    ax.tick_params(axis="both", which="minor", direction="out", width=1.5, length=4)
    ax.minorticks_on()
    for sp in ax.spines.values():
        sp.set_linewidth(2.5)
    ax.legend(loc="best", fontsize=legend_fs, frameon=False, handlelength=2.5, handletextpad=0.6, labelspacing=0.5)
    ax.grid(False)
    plt.tight_layout()
    fig.savefig(out, dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default=os.path.join(here, "data"))
    ap.add_argument("--out", default=os.path.join(here, "..", "..", "figures"))
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    D = lambda f: os.path.join(a.data, f)
    plot(
        [D("rdf_before_fcc.csv"), D("rdf_after_fcc.csv")],
        ["Before NPT (Perfect FCC)", r"After NPT ($T=50\ \mathrm{K}$)"],
        ["#1f77b4", "#d62728"],
        os.path.join(a.out, "si_rdf_fcc.png"),
        17,
    )
    plot(
        [D("rdf_before_bcc.csv"), D("rdf_after_bcc.csv")],
        ["Before NPT (Perfect BCC)", r"After NPT ($T=50\ \mathrm{K}$)"],
        ["#1f77b4", "#d62728"],
        os.path.join(a.out, "si_rdf_bcc.png"),
        17,
    )
    print("written: si_rdf_fcc.png, si_rdf_bcc.png ->", a.out)
