#!/usr/bin/env python3
"""
make_workflow_panels.py -- regenerate panels 3-6 of Fig. 3 (KBE workflow) from the data, at the size
they occupy in the assembled figure (so the font sizes are the printed ones), in the paper's style
with a full box frame (all four spines). System J [(1-k) = 1.05], replicate 1, x2 = 0.3 for the RDF/KBI panels;
panel 4 reproduces Fig. S7 row 2 (G22 running integral and Kruger 1/L extrapolation).

Writes figures/workflow_panels/{rdf,kbi,gamma,sle}_regen.png; fig_workflow_panels.py uses them.

Usage (from the repository root): python3 05_background_figures/make_workflow_panels.py --root 02_kbi/data \
           --json 02_kbi/kbi_recomputed.json
"""
import argparse, os
import numpy as np
from scipy.ndimage import gaussian_filter1d
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import sys as _sys, os as _os

_REPO = _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..")
_sys.path[:0] = [_os.path.join(_REPO, "02_kbi"), _os.path.join(_REPO, "03_activity_sle")]  # repo layout
import kbi_recompute_core as KR
import kbe_gamma_sle_density as K

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "figures", "workflow_panels")
os.makedirs(OUT, exist_ok=True)
FOLDER = "sig_ratio=0.85(eps_ratio=1)/K=-0.05/duplicate_1"
COMP = 3
# Panels are drawn at SHRINK x their final printed-canvas size and scaled up by fig_workflow_panels.py,
# so every font below appears 1/SHRINK larger on the 14-inch canvas (axis labels >= 18 pt).
SHRINK = 0.85
M = (14 / 12) * SHRINK  # figsize multiplier: sizes below are for the 12-inch layout
LAB, TICK, LEG = 15.5, 12.5, 11.5  # appear as ~18, ~15, ~13.5 pt
BLUE, RED, GRAY = "#4169E1", "#DC143C", "#444441"


def clean(ax):
    """Full box frame and tick style of the panels."""
    for sp in ax.spines.values():
        sp.set_visible(True)
        sp.set_linewidth(1.6)  # full box frame
    ax.tick_params(labelsize=TICK, width=1.2, length=4)


def boxfig(n=1, extra_top=0.0, extra_right=0.0):
    """Figure with n plot boxes of identical size (base inches, scaled by M): panels 3, 5, 6 have one box,
    panel 4 two narrower boxes of the same height; extra_top reserves room above for a legend."""
    L, B, H, R = 0.88, 0.62, 1.75, 0.22
    W, GAP = (2.73, 0.0) if n == 1 else (1.75, 1.12)
    fw = L + n * W + (n - 1) * GAP + R + extra_right
    fh = B + H + 0.13 + extra_top
    fig = plt.figure(figsize=(fw * M, fh * M), dpi=300)
    axs = [fig.add_axes([(L + i * (W + GAP)) / fw, B / fh, W / fw, H / fh]) for i in range(n)]
    return fig, (axs[0] if n == 1 else axs)


def main():
    """Draw panels 3-6 (RDFs, KBIs, activity coefficients, SLE) and the model-system image of Fig. 3."""
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True)
    ap.add_argument("--json", required=True)
    a = ap.parse_args()
    plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm"})
    folder = os.path.join(a.root, FOLDER)
    tri = KR.triplet(folder, COMP)
    n, V, cnt = KR.dump_info(folder, COMP)

    # ---- 3: RDFs ---------------------------------------------------------------------------
    fig, ax = boxfig()
    for ij, col, lab in (("11", BLUE, r"$g_{11}$"), ("22", RED, r"$g_{22}$"), ("12", GRAY, r"$g_{12}$")):
        d = np.loadtxt(tri[ij], delimiter=";")
        ax.plot(d[:, 0] / 1000, d[:, 1], color=col, lw=1.8, label=lab)
    ax.set_xlim(0, 1.5)
    ax.set_ylim(0, 3.2)
    ax.set_xticks([0, 0.5, 1.0, 1.5])
    ax.set_xlabel(r"$r$ (nm)", fontsize=LAB)
    ax.set_ylabel(r"$g_{ij}(r)$", fontsize=LAB)
    ax.legend(fontsize=LEG, frameon=False, loc="upper right", handlelength=1.2)
    clean(ax)
    fig.savefig(os.path.join(OUT, "rdf_regen.png"), dpi=300)
    plt.close(fig)

    # ---- 4: KBIs = Fig. S7 row 2 (G22): running integral with fit window, Kruger G(L) vs 1/L -----
    ij, c = "22", "#397DB7"  # same pair, colour and treatment as Fig. S7
    d = np.loadtxt(tri[ij], delimiter=";")
    r = d[:, 0] / 1000
    g = d[:, 1]
    s_ij = r[g != 0].min()
    m = r > 0
    r, g = r[m], g[m]
    g = gaussian_filter1d(KR.ganguly(r, g, cnt["He"], V, True), KR.FILTER)
    GR = (
        4
        * np.pi
        * np.concatenate([[0], np.cumsum(0.5 * ((g[1:] - 1) * r[1:] ** 2 + (g[:-1] - 1) * r[:-1] ** 2) * np.diff(r))])
        * KR.UNITS
    )
    GK = KR.kruger(r, g) * KR.UNITS
    lo, hi = 4 * s_ij, 8 * s_ij
    idx = (r >= lo) & (r <= hi)
    from scipy import stats

    fit = stats.linregress(1 / r[idx], GK[idx])
    fig, (a1, a2) = boxfig(2)
    a1.plot(r, GR, color=c, lw=1.2)
    a1.axhline(0, color="gray", lw=0.6)
    a1.axvspan(lo, hi, color=c, alpha=0.15, lw=0)
    a1.set_xlim(0, r.max())
    a1.set_xticks([0, 2, 4])
    a1.set_xlabel(r"$R$ (nm)", fontsize=LAB)
    a1.set_ylabel(r"$G_{22}(R)$", fontsize=LAB)
    sel = r > 0.3
    a2.plot(1 / r[sel], GK[sel], color=c, lw=1.3)
    xx = np.linspace(0, 1 / lo, 40)
    a2.plot(xx, fit.intercept + fit.slope * xx, "--", color="black", lw=1.1)
    a2.plot(0, fit.intercept, "o", ms=6, mfc=c, mec="black", clip_on=False, zorder=5)
    a2.axvspan(1 / hi, 1 / lo, color=c, alpha=0.15, lw=0)
    a2.set_xlim(0, 2.0)
    a2.set_xticks([0, 1, 2])
    a2.set_xlabel(r"$L^{-1}$ (nm$^{-1}$)", fontsize=LAB)
    a2.set_ylabel(r"$G_{22}^{\mathrm{Kr}}(L)$", fontsize=LAB)
    for ax in (a1, a2):
        clean(ax)
    fig.savefig(os.path.join(OUT, "kbi_regen.png"), dpi=300)
    plt.close(fig)
    print(f"G22_inf = {fit.intercept:.2f} (Fig. S7 shows -69.8)")

    # ---- 5 and 6: system J activity coefficients and SLE (current paper scheme) ---------------
    tabs = K.load_tables(a.json)  # KBIs (core_gvdv) and MD densities of every system
    rJ = K.run_system(tabs, "J", "saft", nsamp=1000)

    fig, ax = boxfig()
    x2f = rJ["xfit"]
    ax.fill_between(x2f, rJ["band"][0][0], rJ["band"][1][0], color=BLUE, alpha=0.18, lw=0)
    ax.fill_between(x2f, rJ["band"][0][1], rJ["band"][1][1], color=RED, alpha=0.18, lw=0)
    ax.plot(x2f, rJ["gfit"][0], color=BLUE, lw=1.8, label=r"$\gamma_1$ Margules")
    ax.plot(x2f, rJ["gfit"][1], color=RED, lw=1.8, label=r"$\gamma_2$ Margules")
    xs, s1, s2 = rJ["saft"]
    ax.plot(xs, s1, color=BLUE, ls="--", lw=1.2, label="SAFT")
    ax.plot(xs, s2, color=RED, ls="--", lw=1.2)
    g1, g2 = rJ["kbi_g"]
    e1, e2 = rJ["kbi_err"]
    ax.errorbar(
        rJ["x2"], g1, yerr=e1, fmt="o", ms=5, mfc=BLUE, mec="black", mew=0.7, ecolor=BLUE, capsize=2, label="KBI"
    )
    ax.errorbar(rJ["x2"], g2, yerr=e2, fmt="s", ms=5, mfc=RED, mec="black", mew=0.7, ecolor=RED, capsize=2)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1.08)
    ax.set_yticks([0, 0.5, 1.0])
    ax.set_xticks([0, 0.5, 1.0])
    ax.text(0.97, 0.40, r"$\gamma_1$", color=BLUE, fontsize=LAB, ha="right", va="top")
    ax.text(0.04, 0.12, r"$\gamma_2$", color=RED, fontsize=LAB, ha="left", va="bottom")
    ax.set_xlabel(r"$x_2$", fontsize=LAB)
    ax.set_ylabel(r"$\gamma_i$", fontsize=LAB)
    clean(ax)  # curves labelled directly; lines and symbols defined in the caption
    fig.savefig(os.path.join(OUT, "gamma_regen.png"), dpi=300)
    plt.close(fig)

    fig, ax = boxfig(extra_top=0.5, extra_right=0.2)
    c = rJ["cp"]
    x = rJ["xgrid"]
    ax.fill_between(x, c["lo"], c["hi"], color="crimson", alpha=0.2, lw=0)
    ax.plot(x, c["T"], color="crimson", lw=1.9, label="KBE")
    ax.plot(c["xe"], c["Te"], "o", ms=6, mfc="crimson", mec="black", zorder=6)
    dc = rJ["dc"]
    xd = np.asarray(dc["x2"])
    Td = np.asarray(dc["T"])
    if "liq" in dc:
        Tl, Tc = np.asarray(dc["liq"]), np.asarray(dc["cry"])  # DC bounds: melts / grows (T = midpoint)
    else:
        er = np.asarray(dc["err"])
        Tl, Tc = Td + er, Td - er  # symmetric +/- err form
    ax.plot(xd, Tl, "o", ms=5.5, mfc="white", mec="black", mew=1.1, ls="None", label="Crystal melts")
    ax.plot(xd, Td, "x", color="black", ms=6.5, mew=1.6, ls="None", label="Liquidus estimate")
    ax.plot(xd, Tc, "o", ms=5.5, mfc="black", mec="black", ls="None", label="Crystal grows")
    ax.set_xlim(0, 1)
    ax.set_ylim(45, 95)
    ax.set_yticks([50, 70, 90])
    ax.set_xticks([0, 0.5, 1.0])
    ax.set_xlabel(r"$x_2$", fontsize=LAB)
    ax.set_ylabel(r"$T$ (K)", fontsize=LAB)
    ax.legend(
        fontsize=LEG,
        frameon=False,
        loc="lower center",
        bbox_to_anchor=(0.5, 1.02),
        borderaxespad=0.0,
        ncol=2,
        columnspacing=1.0,
        handlelength=1.0,
        handletextpad=0.5,
    )  # centred above the plot box
    clean(ax)
    fig.savefig(os.path.join(OUT, "sle_regen.png"), dpi=300)
    plt.close(fig)
    # ---- centre: model system (large sigma/epsilon labels) ----------------------------------
    from matplotlib.patches import Circle

    fig = plt.figure(figsize=(2.4 * M, 1.25 * M), dpi=300)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 2.4)
    ax.set_ylim(0, 1.25)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.add_patch(Circle((0.55, 0.42), 0.30, fc="#4169E1", ec="black", lw=1.2))
    ax.add_patch(Circle((1.80, 0.45), 0.36, fc="#DC143C", ec="black", lw=1.2))
    ax.annotate(
        "",
        xy=(1.42, 0.43),
        xytext=(0.87, 0.43),
        arrowprops=dict(arrowstyle="<|-|>", lw=1.8, color="black", mutation_scale=12),
    )
    ax.text(0.55, 0.80, r"$\sigma_{11},\ \varepsilon_{11}$", ha="center", va="bottom", fontsize=15.5)
    ax.text(1.80, 0.86, r"$\sigma_{22},\ \varepsilon_{22}$", ha="center", va="bottom", fontsize=15.5)
    fig.savefig(os.path.join(OUT, "model_regen.png"), dpi=300)
    plt.close(fig)

    print("wrote rdf/kbi/gamma/sle/model _regen.png in", os.path.abspath(OUT))


if __name__ == "__main__":
    main()
