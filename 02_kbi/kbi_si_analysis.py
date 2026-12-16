"""
kbi_si_analysis.py -- KBI diagnostics for the KBE paper (Kruger method, core included).

Produces
  1. Fit-window sensitivity: Margules parameters and eutectic (with Delta_m c_p) for
     L = [3,6], [4,8] (production), [5,10], [6,12] s, systems F, H, J, O.
  2. Ganguly-van der Vegt comparison (same quantities, production window).
  3. Thermodynamic-consistency check: partial molar volumes from the KBIs vs. the
     composition derivative of the MD molar volume (N/V of each KBI run).
  4. Fig. 8 (KBIs vs x2 for (1-k) = 1.0-1.8), SI Fig. S7 (RDF / running integral /
     Kruger extrapolation), SI Fig. S8 (closed-system correction) and SI Fig. S9
     (symmetric mixtures), all with the core included.
Paper items: Fig. 8, SI Table S7 (items 1-2, window_table.json), SI Figs. S7-S9.
Inputs: 02_kbi/kbi_recomputed.json, the RDFs in 02_kbi/data.

Usage
  python3 02_kbi/kbi_si_analysis.py        (defaults: --root 02_kbi/data --json 02_kbi/kbi_recomputed.json --out figures)
"""

import argparse, json, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "03_activity_sle"))  # repo layout
import kbi_recompute_core as KR
import kbe_gamma_sle_density as K

NA = 6.02214076e23
R = 8.314462618


pad = K.pad


def run_with(tabs0, lab, sets, rho, nsamp):
    """Run the gamma/SLE pipeline of system `lab` with the given KBI sets and densities; return mean A12, A21, T_e,
    x_e.
    """
    tabs = dict(tabs0)
    key, reps, *_ = K.SYSTEMS[lab]
    tabs[key] = pad(sets[0])
    for k, d in zip(reps, sets):
        tabs[k] = pad(d)
    K.RHO_MD.clear()
    K.RHO_MD[lab] = rho
    r = K.run_system(tabs, lab, "saft", nsamp=nsamp)
    A = r["A"]
    return A[:, 0].mean(), A[:, 1].mean(), r["cp"]["Te"], r["cp"]["xe"]


def pmv_check(sets):
    """KB partial molar volumes (cm^3/mol) vs. finite-difference of the MD molar volume."""
    x2 = np.array(sets[0]["X"])
    rho = np.mean([d["rho_md"] for d in sets], axis=0)
    G11, G22, G12 = (np.mean([d[k] for d in sets], axis=0) for k in ("G11", "G22", "G12"))
    r1, r2 = rho * (1 - x2), rho * x2
    eta = r1 + r2 + r1 * r2 * (G11 + G22 - 2 * G12)
    V1kb = (1 + r2 * (G22 - G12)) / eta
    V2kb = (1 + r1 * (G11 - G12)) / eta
    Vm = 1 / rho
    c = np.polyfit(x2, Vm, 2)
    dV = np.polyval(np.polyder(c), x2)
    Vfit = np.polyval(c, x2)
    V1fd = Vfit - x2 * dV
    V2fd = Vfit + (1 - x2) * dV
    return x2, V1kb, V1fd, V2kb, V2fd, Vm


def fig8(res, out, method="core_gvdv"):
    """Fig. 8: KBIs vs x2 for (1-k) = 1.0-1.8.
    Layout: (A) G22, (B) G11, (C) G12, (D) Delta_12; C and D share the same y scale."""
    import matplotlib.pyplot as plt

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
    series = [
        ("A", r"$1-k = 1.0$", "o", "orange"),
        ("L", r"$1-k = 1.2$", "s", "white"),
        ("M", r"$1-k = 1.4$", "v", "purple"),
        ("N", r"$1-k = 1.6$", "D", "green"),
        ("P", r"$1-k = 1.8$", "^", "cyan"),
    ]
    kbi_grid({lab: res[lab][method][0] for lab, *_ in series}, series, out)


def fig8_lims(res, method="core_gvdv", labs=("A", "L", "M", "N", "P")):
    """Half-ranges of the Fig. 8 axes, so the SI symmetric figure can share them."""
    d = [res[l][method][0] for l in labs]
    top = 1.1 * max(np.nanmax(np.abs(x[k])) for x in d for k in ("G22", "G11"))
    bot = 1.1 * max(np.nanmax(np.abs(np.array(x["G11"]) + np.array(x["G22"]) - 2 * np.array(x["G12"]))) for x in d)
    bot = max(bot, 1.1 * max(np.nanmax(np.abs(x["G12"])) for x in d))
    return top, bot


def kbi_grid(raw, series, out, lims=None):
    """2x2 KBI figure in the Fig. 8 style; raw maps a series key to a dict with X, G11, G22, G12 (cm^3/mol).
    lims = (top-row, bottom-row) half-ranges; default from the data (as in Fig. 8)."""
    import matplotlib.pyplot as plt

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
    data = {}
    for lab, *_ in series:
        d = raw[lab]
        G11, G22, G12 = (np.array(d[k]) for k in ("G11", "G22", "G12"))
        data[lab] = (np.array(d["X"]), {"G22": G22, "G11": G11, "G12": G12, "D12": G11 + G22 - 2 * G12})
    panels = [
        ("G22", r"$G_{22}^{\infty}\ (\mathrm{cm^3\,mol^{-1}})$", "(A)"),
        ("G11", r"$G_{11}^{\infty}\ (\mathrm{cm^3\,mol^{-1}})$", "(B)"),
        ("G12", r"$G_{12}^{\infty}\ (\mathrm{cm^3\,mol^{-1}})$", "(C)"),
        ("D12", r"$\Delta_{12}\ (\mathrm{cm^3\,mol^{-1}})$", "(D)"),
    ]
    lim_top = 1.1 * max(np.nanmax(np.abs(v[1][k])) for v in data.values() for k in ("G22", "G11"))
    lim_bot = 1.1 * max(np.nanmax(np.abs(v[1][k])) for v in data.values() for k in ("G12", "D12"))
    if lims:
        lim_top, lim_bot = lims
    fig, axes = plt.subplots(2, 2, figsize=(15, 9), dpi=300)
    axes = axes.ravel()
    for ax, (key, ylabel, plab) in zip(axes, panels):
        for lab, leg, mk, fc in series:
            x, q = data[lab]
            ax.plot(x, q[key], linestyle="-", color="black", linewidth=2.0, zorder=1)
            ax.plot(
                x,
                q[key],
                marker=mk,
                markersize=9,
                markeredgewidth=1.6,
                markeredgecolor="black",
                markerfacecolor=fc,
                linestyle="None",
                label=leg if plab == "(C)" else None,
                zorder=2,
            )
        lim = lim_top if key in ("G22", "G11") else lim_bot
        ax.set_ylim(-lim, lim)
        ax.set_yticks([-200, 0, 200] if key in ("G22", "G11") else [-250, 0, 250])
        ax.set_xlim(0, 1)
        ax.set_xticks(np.arange(0, 1.1, 0.2))
        ax.set_xlabel(r"$x_{2}$", fontsize=40, labelpad=8)
        ax.set_ylabel(ylabel, fontsize=32, labelpad=8)
        ax.tick_params(axis="both", which="major", labelsize=20, pad=6, direction="out", width=2.0, length=6)
        ax.tick_params(axis="both", which="minor", direction="out", width=1.4, length=4)
        for sp in ax.spines.values():
            sp.set_linewidth(2.2)
        ax.grid(False)
        ax.text(0.03, 0.95, plab, transform=ax.transAxes, fontsize=35, fontweight="bold", va="top", ha="left")
    axes[2].legend(
        loc="lower center",
        bbox_to_anchor=(0.5, 0.03),
        fontsize=18,
        frameon=False,
        handlelength=1.0,
        handletextpad=0.3,
        labelspacing=0.4,
        columnspacing=0.7,
        ncol=3,
    )
    fig.tight_layout()
    fig.savefig(out, dpi=300, bbox_inches="tight")
    fig.savefig(os.path.splitext(out)[0] + ".pdf", bbox_inches="tight")
    plt.close(fig)


def figS7(root, out, folder="sig_ratio=0.85(eps_ratio=1)/K=-0.05/duplicate_1", comp=3, use_sigma=False, ganguly=True):
    """SI Fig. S7: RDF, running KBI with fit window, and Kruger G(L) vs 1/L for each pair of one run."""
    import matplotlib.pyplot as plt

    plt.rcParams.update(K.STYLE)
    from scipy.ndimage import gaussian_filter1d
    from scipy import stats

    f = KR.triplet(os.path.join(root, folder), comp)
    cols = {"11": "#292247", "22": "#397DB7", "12": "#46A678"}
    fig, axs = plt.subplots(3, 3, figsize=(15, 12.5), dpi=300)
    for row, ij in enumerate(("11", "22", "12")):
        d = np.loadtxt(f[ij], delimiter=";")
        r = d[:, 0] / 1000
        g = d[:, 1]
        s = KR.SIGMA_NM[ij] if use_sigma else r[g != 0].min()
        m = r > 0
        r, g = r[m], g[m]
        if ganguly:
            n, V, cnt = KR.dump_info(os.path.join(root, folder), comp)
            g = KR.ganguly(r, g, cnt["He"] if ij in ("22", "12") else cnt["Ar"], V, ij in ("11", "22"))
        g = gaussian_filter1d(g, KR.FILTER)
        GR = (
            4
            * np.pi
            * np.concatenate(
                [[0], np.cumsum(0.5 * ((g[1:] - 1) * r[1:] ** 2 + (g[:-1] - 1) * r[:-1] ** 2) * np.diff(r))]
            )
            * KR.UNITS
        )
        GK = KR.kruger(r, g) * KR.UNITS
        lo, hi = 4 * s, 8 * s
        idx = (r >= lo) & (r <= hi)
        fit = stats.linregress(1 / r[idx], GK[idx])
        c = cols[ij]
        ax = axs[row, 0]
        ax.plot(r, g, color=c, lw=1.6)
        ax.set_xlim(0, 2.0)
        ax.set_xlabel(r"$r$ (nm)", fontsize=22)
        ax.set_ylabel(rf"$g_{{{ij}}}(r)$", fontsize=22)
        ax = axs[row, 1]
        ax.plot(r, GR, color=c, lw=1.6)
        ax.axhline(0, color="gray", lw=0.8)
        ax.axvspan(lo, hi, color=c, alpha=0.12)
        ax.set_xlim(0, r.max())
        ax.set_xlabel(r"$R$ (nm)", fontsize=22)
        ax.set_ylabel(rf"$G_{{{ij}}}(R)$ $(\mathrm{{cm^3\,mol^{{-1}}}})$", fontsize=20)
        ax = axs[row, 2]
        sel = r > 0.3
        ax.plot(1 / r[sel], GK[sel], color=c, lw=1.6)
        xx = np.linspace(0, 1 / lo, 50)
        ax.plot(xx, fit.intercept + fit.slope * xx, "--", color="black", lw=1.4)
        ax.plot(0, fit.intercept, "o", ms=9, mfc=c, mec="black")
        ax.axvspan(1 / hi, 1 / lo, color=c, alpha=0.12)
        ax.set_xlim(0, 2.0)
        ax.set_xlabel(r"$L^{-1}$ (nm$^{-1}$)", fontsize=22)
        ax.set_ylabel(rf"$G_{{{ij}}}^{{\mathrm{{Kr}}}}(L)$ $(\mathrm{{cm^3\,mol^{{-1}}}})$", fontsize=20)
        ax.text(
            0.97,
            0.93,
            rf"$G_{{{ij}}}^{{\infty}}={fit.intercept:.1f}$",
            transform=ax.transAxes,
            ha="right",
            va="top",
            fontsize=17,
        )
        for a in axs[row]:
            a.tick_params(labelsize=16, width=2, length=5)
            for sp in a.spines.values():
                sp.set_linewidth(2)
    fig.tight_layout()
    fig.savefig(out, dpi=300, bbox_inches="tight")
    fig.savefig(os.path.splitext(out)[0] + ".pdf", bbox_inches="tight")
    plt.close(fig)


def sym_dataset(root, k, method, use_sigma):
    """Symmetric mixture (both components = Ar parameters): sigma_ij = 0.3405 nm for every pair."""
    folder = os.path.join(root, "sig_ratio=1.00(eps_ratio=1)", f"K={k}")
    out = {"X": [], "G11": [], "G22": [], "G12": []}
    for comp in range(1, 10):
        f = KR.triplet(folder, comp)
        out["X"].append(comp / 10)
        for ij in ("11", "22", "12"):
            box = KR.dump_info(folder, comp) if "gvdv" in method else None
            if (
                box is not None and "He" not in box[2]
            ):  # no He atoms found in the dump: use counts from x2
                nHe = int(round(box[0] * comp / 10))
                box = (box[0], box[1], {"He": nHe, "Ar": box[0] - nHe})
            out["G" + ij].append(
                round(KR.g_inf(f[ij], method, box, ij, (4, 8), use_sigma, sigma_override=0.3405)[0], 2)
            )
    return out


def figS8(sym, out, lims=None):
    """Symmetric-mixture KBIs (SI), drawn exactly like Fig. 8 (kbi_grid); sym maps K (e.g. "0", "-0.2") to sym_dataset
    output.
    """
    series = [
        ("0", r"$1-k = 1.0$", "o", "orange"),
        ("-0.2", r"$1-k = 1.2$", "s", "white"),
        ("-0.4", r"$1-k = 1.4$", "v", "purple"),
        ("-0.6", r"$1-k = 1.6$", "D", "green"),
        ("-0.8", r"$1-k = 1.8$", "^", "cyan"),
    ]
    kbi_grid(sym, [sr for sr in series if sr[0] in sym], out, lims)


def fig_ganguly(root, out, folder="sig_ratio=0.85(eps_ratio=1)/K=-0.05/duplicate_1", comp=3, window_table=None):
    """SI figure justifying the Ganguly-van der Vegt correction; sized for a full-width SI figure (~6.5 in).
    (A) running integral G_11(R) with/without the correction (J, x2 = 0.3, replicate 1);
    (B) T_e vs fit window, Kruger only vs Ganguly + Kruger (F, H, J, O), values of SI Table S7."""
    import matplotlib.pyplot as plt
    from scipy.ndimage import gaussian_filter1d

    plt.rcParams.update(
        {
            "text.usetex": False,
            "font.family": "serif",
            "mathtext.fontset": "cm",
            "axes.edgecolor": "black",
            "axes.linewidth": 1.6,
            "xtick.color": "black",
            "ytick.color": "black",
            "text.color": "black",
            "figure.dpi": 300,
        }
    )
    fig, axs = plt.subplots(1, 2, figsize=(10, 4.1), dpi=300)
    # (A)
    f = KR.triplet(os.path.join(root, folder), comp)["11"]
    n, V, cnt = KR.dump_info(os.path.join(root, folder), comp)
    d = np.loadtxt(f, delimiter=";")
    r = d[:, 0] / 1000
    g = d[:, 1]
    m = r > 0
    r, g = r[m], g[m]

    def run_int(gg):
        """Running integral 4 pi int (g - 1) r^2 dr (cm^3/mol) of the smoothed RDF, trapezoidal rule."""
        gg = gaussian_filter1d(gg, KR.FILTER)
        return (
            4
            * np.pi
            * np.concatenate(
                [[0], np.cumsum(0.5 * ((gg[1:] - 1) * r[1:] ** 2 + (gg[:-1] - 1) * r[:-1] ** 2) * np.diff(r))]
            )
            * KR.UNITS
        )

    ax = axs[0]
    ax.plot(r, run_int(g), color="crimson", lw=1.5, label="Uncorrected")
    ax.plot(r, run_int(KR.ganguly(r, g, cnt["Ar"], V, True)), color="royalblue", lw=1.5, label="Ganguly-corrected")
    ax.set_xlim(0, r.max())
    ax.set_ylim(-100, 50)
    ax.set_xlabel(r"$R$ (nm)", fontsize=16)
    ax.set_ylabel(r"$G_{11}(R)$ $(\mathrm{cm^3\,mol^{-1}})$", fontsize=15)
    ax.legend(loc="lower right", fontsize=13, frameon=False)
    # (B)
    ax = axs[1]
    wins = [6, 8, 10, 12]
    xt = ["3–6", "4–8", "5–10", "6–12"]
    cols = {"F": "#1f77b4", "H": "#2ca02c", "J": "#d62728", "O": "#9467bd"}
    mks = {"F": "o", "H": "s", "J": "^", "O": "D"}
    for lab, (kr, gv) in window_table.items():
        ax.plot(
            wins, kr, ls="--", color=cols[lab], lw=1.3, marker=mks[lab], ms=6.5, mfc="white", mec=cols[lab], mew=1.3
        )
        ax.plot(
            wins,
            gv,
            ls="-",
            color=cols[lab],
            lw=1.6,
            marker=mks[lab],
            ms=6.5,
            mfc=cols[lab],
            mec="black",
            mew=0.9,
            label=lab,
        )
    ax.plot([], [], ls="--", color="gray", marker="o", ms=6, mfc="white", mec="gray", label="Krüger only")
    ax.plot([], [], ls="-", color="gray", marker="o", ms=6, mfc="gray", mec="black", label="Ganguly + Krüger")
    ax.set_xticks(wins)
    ax.set_xticklabels(xt)
    ax.set_xlabel(r"Fit window, $L/s_{ij}$", fontsize=15)
    ax.set_ylabel(r"$T_e$ (K)", fontsize=16)
    ax.set_ylim(42, 60)
    ax.set_yticks(np.arange(42, 60.1, 3))
    ax.legend(
        fontsize=12, frameon=False, ncol=3, loc="lower center", columnspacing=0.8, handletextpad=0.3, handlelength=1.8
    )
    for a, p in zip(axs, "AB"):
        a.tick_params(labelsize=13, width=1.5, length=5)
        for sp in a.spines.values():
            sp.set_linewidth(1.6)
        a.text(0.97, 0.95, f"({p})", transform=a.transAxes, fontsize=16, fontweight="bold", va="top", ha="right")
    fig.tight_layout(w_pad=2)
    fig.savefig(out, dpi=300, bbox_inches="tight")
    fig.savefig(os.path.splitext(out)[0] + ".pdf", bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    import matplotlib

    matplotlib.use("Agg")
    HERE = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--root", default=os.path.join(HERE, "data"), help="folder holding the RDF CSVs and first-frame dumps"
    )
    ap.add_argument("--json", default=os.path.join(HERE, "kbi_recomputed.json"))
    ap.add_argument("--out", default=os.path.join(HERE, "..", "figures"))
    ap.add_argument("--nsamp", type=int, default=300)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    res = json.load(open(a.json))
    tabs0 = K.load_tables(a.json, md_density=False)  # densities are set per run in run_with
    K.PURE_UNC = False  # SI Table S7 / Fig. S8B: KBI and regression uncertainty only (as in the paper)
    print("=== 1/2. Fit-window and Ganguly sensitivity (SI Table S7; MD densities) ===")
    print(f"{'sys':4s}{'method':>11s}{'window':>18s}{'A12':>9s}{'A21':>9s}{'Te(K)':>8s}{'xe':>7s}")
    wins = ((3, 6), (4, 8), (5, 10), (6, 12))
    table = {}
    for lab in ("F", "H", "J", "O"):
        folders = [os.path.join(a.root, f) for f in KR.SETS[lab]]
        rho = np.mean([d["rho_md"] for d in res[lab]["core"]], axis=0)
        for method in ("core", "core_gvdv"):  # Kruger only / Ganguly + Kruger
            for win in wins:
                sets = res[lab][method] if win == (4, 8) else [KR.dataset(f, method, win) for f in folders]
                A12, A21, Te, xe = run_with(tabs0, lab, sets, rho, a.nsamp)
                table.setdefault(lab, {}).setdefault(method, {})[f"{win[0]}-{win[1]}"] = dict(
                    A12=A12, A21=A21, Te=Te, xe=xe
                )
                tag = f"L={win[0]}-{win[1]}s" + (" (prod.)" if win == (4, 8) else "")
                print(f"{lab:4s}{method:>11s}{tag:>18s}{A12:9.3f}{A21:9.3f}{Te:8.2f}{xe:7.3f}", flush=True)
    json.dump(table, open(os.path.join(a.out, "window_table.json"), "w"), indent=1, default=float)
    print("\n=== 3a. Partial molar volumes (cm^3/mol): KB vs d(V_m)/dx2 of MD densities ===")
    for lab in ("A", "F", "H", "J", "O", "K", "L"):
        x2, V1kb, V1fd, V2kb, V2fd, Vm = pmv_check(res[lab]["core_gvdv"])
        dev = 100 * np.max(np.abs(np.r_[V1kb / V1fd, V2kb / V2fd] - 1))
        print(f"{lab}: max deviation KB vs MD = {dev:.1f}%")
        print(f"{lab}: x2   " + " ".join(f"{v:6.1f}" for v in x2))
        print(f"   V1 KB  " + " ".join(f"{v:6.1f}" for v in V1kb))
        print(f"   V1 MD  " + " ".join(f"{v:6.1f}" for v in V1fd))
        print(f"   V2 KB  " + " ".join(f"{v:6.1f}" for v in V2kb))
        print(f"   V2 MD  " + " ".join(f"{v:6.1f}" for v in V2fd))
    # ---- figures with the arguments used for the paper
    fig8(res, os.path.join(a.out, "fig8_KBIs.png"), method="core_gvdv")  # Fig. 8
    figS7(
        a.root,
        os.path.join(a.out, "figS7_kruger.png"),
        folder="sig_ratio=0.85(eps_ratio=1)/K=-0.05/duplicate_1",
        comp=3,
        use_sigma=False,
        ganguly=True,
    )  # SI Fig. S7
    sym = {k: sym_dataset(a.root, k, "core_gvdv", False) for k in ("-0.2", "-0.4", "-0.6", "-0.8")}
    figS8(sym, os.path.join(a.out, "figS8_sym.png"), lims=fig8_lims(res))  # SI Fig. S9
    wt = {
        lab: (
            [table[lab]["core"][f"{w[0]}-{w[1]}"]["Te"] for w in wins],
            [table[lab]["core_gvdv"][f"{w[0]}-{w[1]}"]["Te"] for w in wins],
        )
        for lab in table
    }
    fig_ganguly(a.root, os.path.join(a.out, "figS_ganguly.png"), window_table=wt)  # SI Fig. S8
    print("\nfigures and window_table.json written to", a.out)
