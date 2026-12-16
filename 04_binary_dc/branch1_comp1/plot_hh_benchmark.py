#!/usr/bin/env python3
"""
plot_hh_benchmark.py -- Hitchcock & Hall (GDI) vs. this work (DC) for the
reference system A: sigma11/sigma22 = 0.85, eps11/eps22 = 1.0, (1-k) = 1.0.

Reads the dc_sweep_summary CSV(s) produced by plot_dc_sweep.py (both
branches), derives the DC markers for (1-k) = 1.00 exactly as for the other
systems, and overlays them on the literature data in the manuscript style.

Markers (all with +/- 0.5 K from the 1 K temperature grid):
    filled blue squares  : T at which a liquid of composition x2 coexists
                           (the x2,liq crossing of the nominal composition)
    open circles         : fully liquid, plotted at the OVERALL cell composition
    filled black circles : crystal growth (branch 1) / fully frozen (branch 2)
Optionally the equilibrated two-phase runs within +/-1 K of each crossing
are added at their measured (x2,liq, T) as small squares.

Usage:
    python plot_hh_benchmark.py --csv <comp1>/figures/dc_sweep_summary.csv \\
                                --csv <comp2>/figures/dc_sweep_summary.csv \\
                                --out HH_benchmark_k1.00.png
    python plot_hh_benchmark.py ... --bounds        # add the o and . markers
    python plot_hh_benchmark.py ... --liquidus-pts  # add the +/-1 K two-phase runs
Output: the figure given by --out (PNG) and the DC markers, printed. Imported by ../make_figS5_hh.py for the
marker derivation and plot style.
"""

import argparse
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

plt.rcParams.update(
    {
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
)

EPS_OVER_KB = 119.83  # K  (epsilon = 0.238122 kcal/mol)

# ---------------------------------------------------------------- literature
# Hitchcock & Hall (1999), Gibbs-Duhem integration; reduced units
X1 = np.array(
    [
        0.0,
        0.10870181366125,
        0.193545128258374,
        0.22272703037174,
        0.240754200212712,
        0.302030862829065,
        0.329708629974379,
        0.425737545285407,
        0.446447463315663,
        0.535909819251244,
        0.557004189689379,
        0.6814910018493,
        0.773770804628021,
        0.782197889159845,
        0.812920407126681,
        0.882845845809328,
        0.92755176777952,
        1.00303913837761,
    ]
)
T1 = np.array(
    [
        0.687827871957705,
        0.63784007902321,
        0.604371392250899,
        0.589056155307548,
        0.574152310502847,
        0.561225729687864,
        0.530217538325976,
        0.500763993927336,
        0.470566239466144,
        0.499468080628369,
        0.524400801456991,
        0.575809665189659,
        0.608733383658247,
        0.617177305521803,
        0.622786381966095,
        0.650094289057699,
        0.660923499583276,
        0.685812443349394,
    ]
)


# ---------------------------------------------------------------- DC markers
def load_summary(paths, k):
    """Rows of the sweep summary CSV(s) for the given (1-k), duplicates removed."""
    d = pd.concat([pd.read_csv(p) for p in paths], ignore_index=True)
    d = d.drop_duplicates(subset=["branch", "one_minus_k", "x2_nominal", "T_K"])
    d = d[np.isclose(d["one_minus_k"].astype(float), float(k))]
    if d.empty:
        raise SystemExit(f"no rows with (1-k) = {k} in the given CSV(s)")
    return d


def derive_markers(d, near=1.0):
    """One row per (branch, x2): crossing, bounds, and near-crossing liquidus points."""
    rows, pts = [], []
    for (B, x), g in d.groupby(["branch", "x2_nominal"]):
        g = g.sort_values("T_K")
        T = g["T_K"].to_numpy(float)
        xl = g["x2_liquid"].to_numpy(float)
        ok = ~np.isnan(xl)
        Tv, xv = T[ok], xl[ok]
        overall = x / 2.0 if B == 1 else (1.0 + x) / 2.0
        # crossing of the nominal composition (x2,liq decreases with T on branch 1, increases on branch 2)
        j = np.where((xv[:-1] >= x) & (xv[1:] < x))[0] if B == 1 else np.where((xv[:-1] < x) & (xv[1:] >= x))[0]
        if len(j):
            j = j[0]
            Tc = Tv[j] + (x - xv[j]) / (xv[j + 1] - xv[j]) * (Tv[j + 1] - Tv[j])
        else:
            Tc = np.nan
        al = Tv[(np.abs(xv - overall) < 0.01) & (Tv > (Tc if not np.isnan(Tc) else -np.inf))]
        T_liq = al.min() if len(al) else np.nan
        if B == 1:
            gr = Tv[xv > x + 0.02]
            T_cry = gr.max() if len(gr) else np.nan
        else:
            fr = T[~ok]
            T_cry = fr.max() if len(fr) else np.nan
        rows.append(dict(branch=B, x2=x, overall=overall, T_cross=Tc, T_liquid=T_liq, T_crystal=T_cry))
        if not np.isnan(Tc):
            sel = np.abs(Tv - Tc) <= near
            pts += [(xv[i], Tv[i]) for i in np.where(sel)[0]]
    return pd.DataFrame(rows), np.array(pts)


# ---------------------------------------------------------------- figure
def make_figure(M, pts, out, bounds, liq_pts, k):
    """Literature (Hitchcock and Hall) and DC liquidus points of one (1-k), with optional diagnostic layers."""
    fig, ax = plt.subplots(figsize=(7, 5), dpi=300)

    ax.plot(
        X1,
        T1 * EPS_OVER_KB,
        ls="None",
        marker="s",
        ms=9,
        mfc="crimson",
        mec="black",
        mew=2.2,
        label=r"$\mathrm{Literature}$",
        zorder=5,
    )

    ok = M["T_cross"].notna()
    ax.errorbar(
        M.loc[ok, "x2"],
        M.loc[ok, "T_cross"],
        yerr=0.5,
        ls="None",
        marker="s",
        ms=9,
        mfc="royalblue",
        mec="black",
        mew=1.8,
        ecolor="black",
        elinewidth=1.5,
        capsize=3,
        label=r"$\mathrm{MD}$",
        zorder=6,
    )

    if liq_pts and len(pts):
        ax.plot(
            pts[:, 0],
            pts[:, 1],
            ls="None",
            marker="s",
            ms=4.5,
            mfc="royalblue",
            mec="none",
            alpha=0.8,
            label=r"$\mathrm{MD:}\ (x_{2,\mathrm{liq}},T)$",
            zorder=5,
        )

    if bounds:
        m = M["T_liquid"].notna()
        ax.plot(
            M.loc[m, "overall"],
            M.loc[m, "T_liquid"],
            ls="None",
            marker="o",
            ms=8,
            mfc="white",
            mec="black",
            mew=1.8,
            label=r"$\mathrm{MD:\ fully\ liquid}$",
            zorder=6,
        )
        m = M["T_crystal"].notna()
        ax.plot(
            M.loc[m, "x2"],
            M.loc[m, "T_crystal"],
            ls="None",
            marker="o",
            ms=7,
            mfc="black",
            mec="black",
            label=r"$\mathrm{MD:\ crystal}$",
            zorder=6,
        )

    ax.set_xlabel(r"$x_{2}$", fontsize=35, labelpad=10, fontweight="bold")
    ax.set_ylabel(r"$T\ \mathrm{(K)}$", fontsize=35, labelpad=10, fontweight="bold")
    ax.set_xlim(0.0, 1.0)
    ax.set_xticks(np.arange(0.0, 1.01, 0.2))
    ax.set_ylim(50, 90)
    ax.set_yticks([50, 60, 70, 80])
    ax.tick_params(axis="both", which="major", labelsize=20, pad=8, direction="out", width=2.5, length=7)
    ax.tick_params(axis="both", which="minor", direction="out", width=1.5, length=4)
    for t in ax.get_xticklabels() + ax.get_yticklabels():
        t.set_fontweight("normal")
    for sp in ax.spines.values():
        sp.set_linewidth(2.5)
    ax.grid(False)
    n_entries = len(ax.get_legend_handles_labels()[0])
    if n_entries <= 2:  # paper layout: Literature + MD
        ax.legend(
            loc="lower left", fontsize=15, frameon=False, ncol=1, handlelength=2.0, handletextpad=0.6, columnspacing=1.4
        )
    else:  # diagnostic layers on: use the empty region above the eutectic
        ax.legend(
            loc="upper center",
            fontsize=12,
            frameon=False,
            ncol=2,
            handlelength=1.8,
            handletextpad=0.5,
            columnspacing=1.0,
            bbox_to_anchor=(0.5, 1.0),
        )
    plt.tight_layout()
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)


def main():
    """Read the summaries, derive the DC markers, print them with their deviation from the literature, plot."""
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--csv", action="append", required=True, help="dc_sweep_summary.csv (repeat for both branches)")
    ap.add_argument("--k", default="1.00", help="(1-k) to plot (default 1.00)")
    ap.add_argument("--out", default="HH_benchmark_k1.00.png")
    ap.add_argument("--bounds", action="store_true", help="add fully-liquid (o) and crystal (.) markers")
    ap.add_argument("--liquidus-pts", action="store_true", help="add equilibrated runs within +/-1 K of each crossing")
    args = ap.parse_args()

    d = load_summary(args.csv, args.k)
    M, pts = derive_markers(d)
    print(f"(1-k) = {args.k}: DC markers")
    print(M.to_string(index=False, float_format=lambda v: f"{v:.2f}"))
    # deviation from the literature liquidus at the same x2 (interpolated)
    order = np.argsort(X1)
    lit = np.interp(M["x2"], X1[order], (T1 * EPS_OVER_KB)[order])
    print("\nDC crossing minus H&H liquidus at the same x2:")
    for (_, r), Tl in zip(M.iterrows(), lit):
        if not np.isnan(r.T_cross):
            print(f"  b{int(r.branch)} x2={r.x2}: DC {r.T_cross:.1f} K, H&H {Tl:.1f} K, diff {r.T_cross - Tl:+.1f} K")
    make_figure(M, pts, args.out, args.bounds, args.liquidus_pts, args.k)
    print("wrote", args.out)


if __name__ == "__main__":
    main()
