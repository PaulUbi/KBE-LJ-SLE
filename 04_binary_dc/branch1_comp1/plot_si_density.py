#!/usr/bin/env python3
"""
plot_si_density.py -- Supporting-Information figures for the DC density
profiles. Reuses the readers, window detection and plot style of
plot_dc_sweep.py (must sit in the same directory).

Produces, in --out (default figures_SI/):

  SI_density_profiles.png
      2 x 3 composite. Rows: component-1 crystal (branch 1) and
      component-2 crystal (branch 2), one representative (1-k, x2) each.
      Columns: a run below the liquidus, a run at the liquidus crossing,
      and a run above it (fully liquid). Each panel shows the
      time-averaged total / component-1 / component-2 number-density
      profiles along z, with the liquid-averaging window shaded and the
      extracted x2,liq +/- sigma printed. A frozen run (branch 2 below
      threshold) is labelled as such and not shaded.

  SI_x2liq_convergence.png
      x2,liq versus time for the three displayed runs of each branch,
      computed per frame inside the FIXED window found from the
      time-averaged profile. A plateau over the second half of the run is
      the evidence that the reported composition has converged.

Representative systems and temperatures are chosen automatically from the
data (crossing bracket, all-liquid onset, growth / frozen run) and can be
overridden:

    python plot_si_density.py --root <comp1 root> --root <comp2 root>
    python plot_si_density.py ... --comp1 1.03 0.2 --comp2 1.03 0.8
    python plot_si_density.py ... --temps1 68 72 78 --temps2 70 75 79
    python plot_si_density.py ... --all-brackets     # extra figure: x2,liq(t)
                                                     # for the bracket runs of
                                                     # every system
    python plot_si_density.py ... --nbins 100 --smooth 5
        Both branches are shown at the same resolution (profiles with more
        bins are rebinned conservatively, default 100 = the comp-1 runs).
        The displayed curve is a 5-bin moving average, with the raw binned
        profile drawn faintly behind it; --smooth 0 shows the raw profile
        only.
Usage (from the repository root, as in the paper):
    python 04_binary_dc/branch1_comp1/plot_si_density.py --root 04_binary_dc/si_density_k1.01 --out figures/binary_dc_SI \
        --temps1 69 72 79 --temps2 69 75 79
"""

import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import plot_dc_sweep as dc  # noqa: E402  (style, readers, window logic)

plt = dc.plt
TIMESTEP_FS = dc.TIMESTEP_FS


# ============================================================
# Rebinning and smoothing
# ============================================================


def rebin_profile(coord, rho, nb):
    """
    Conservative rebinning of a number-density profile onto nb equal bins
    over z/Lz in [0,1]. The fine profile is integrated cumulatively and
    resampled at the coarse bin edges, so the number of atoms is conserved
    exactly (coarsening only; if nb >= len(coord) the profile is returned
    unchanged).
    """
    if rho is None or nb >= len(coord):
        return coord, rho
    n = len(coord)
    edges_f = np.linspace(0.0, 1.0, n + 1)  # fine edges (bin/1d ... units reduced)
    cum = np.concatenate([[0.0], np.cumsum(rho * np.diff(edges_f))])
    edges_c = np.linspace(0.0, 1.0, nb + 1)
    cum_c = np.interp(edges_c, edges_f, cum)
    rho_c = np.diff(cum_c) / np.diff(edges_c)
    coord_c = 0.5 * (edges_c[:-1] + edges_c[1:])
    return coord_c, rho_c


def smooth_profile(rho, n):
    """Centered moving average over n bins (n <= 1: no smoothing)."""
    if rho is None or n is None or n <= 1:
        return rho
    k = np.ones(n) / n
    pad = n // 2
    padded = np.pad(rho, pad, mode="edge")
    out = np.convolve(padded, k, mode="same")[pad : pad + len(rho)]
    return out


# ============================================================
# Data access
# ============================================================

NBINS = 100  # common bin count for both branches (set from --nbins)
SMOOTH = 5  # moving-average window in bins for the displayed curve (set from --smooth)


def load_group(runs, branch, k, x2, eq_frac):
    """All runs of one (branch, k, x2): profiles (rebinned to NBINS), x2liq, window, frames."""
    grp = [r for r in runs if r["branch"] == branch and float(r["k"]) == float(k) and abs(r["x2"] - x2) < 1e-6]
    grp = dc._dedupe_by_T(grp)
    out = []
    tmap = dc.TYPE_TO_COMPONENT[branch]
    for r in grp:
        if not all(os.path.isfile(f) for f in r["rho_files"]):
            continue
        coord, ftot = dc.read_chunk_profile(r["rho_files"][0])
        _, f1 = dc.read_chunk_profile(r["rho_files"][1])
        _, f2 = dc.read_chunk_profile(r["rho_files"][2])
        if coord is None or not (ftot and f1 and f2):
            continue
        rho_tot, _ = dc.time_average_profile(ftot, eq_frac)
        rho_t1, _ = dc.time_average_profile(f1, eq_frac)
        rho_t2, _ = dc.time_average_profile(f2, eq_frac)
        by_comp = {tmap[1]: (rho_t1, f1), tmap[2]: (rho_t2, f2)}
        rho_c1, fr_c1 = by_comp[1]
        rho_c2, fr_c2 = by_comp[2]
        # common resolution for both branches
        coord_fine = coord
        coord_r, rho_tot = rebin_profile(coord_fine, rho_tot, NBINS)
        _, rho_c1 = rebin_profile(coord_fine, rho_c1, NBINS)
        _, rho_c2 = rebin_profile(coord_fine, rho_c2, NBINS)
        x2m, x2s, zwin = dc.liquid_composition(coord_r, rho_c1, rho_c2, dc.CRYSTAL_COMPONENT[branch])
        out.append(
            dict(
                run=r,
                T=r["T"],
                coord=coord_r,
                coord_fine=coord_fine,
                rho_tot=rho_tot,
                rho_c1=rho_c1,
                rho_c2=rho_c2,
                fr_c1=fr_c1,
                fr_c2=fr_c2,
                x2=x2m,
                x2s=x2s,
                zwin=zwin,
            )
        )
    out.sort(key=lambda e: e["T"])
    return out


def overall_x2(branch, x2):
    return x2 / 2.0 if branch == 1 else (1.0 + x2) / 2.0


def pick_temperatures(group, branch, x2):
    """(T_below, T_cross, T_above) chosen from the data."""
    T = np.array([e["T"] for e in group])
    xl = np.array([e["x2"] for e in group])
    ok = ~np.isnan(xl)
    Tv, xv = T[ok], xl[ok]
    if branch == 1:
        j = np.where((xv[:-1] >= x2) & (xv[1:] < x2))[0]
    else:
        j = np.where((xv[:-1] < x2) & (xv[1:] >= x2))[0]
    if len(j):
        j = j[0]
        Tc = Tv[j] if abs(xv[j] - x2) <= abs(xv[j + 1] - x2) else Tv[j + 1]
    else:
        Tc = Tv[np.argmin(np.abs(xv - x2))]
    ov = overall_x2(branch, x2)
    al = Tv[(np.abs(xv - ov) < 0.01) & (Tv > Tc)]  # fully liquid, above the crossing
    Ta = al.min() if len(al) else Tv.max()
    frozen = T[~ok & (T < Tc)]
    if branch == 2 and len(frozen):
        Tb = frozen.max()  # highest fully-frozen run
    else:
        cands = Tv[Tv <= Tc - 3]
        Tb = cands.max() if len(cands) else Tv[Tv < Tc].min()
    return float(Tb), float(Tc), float(Ta)


def entry_at(group, T):
    """The run of `group` at temperature T (exits with a message if there is none)."""
    e = [g for g in group if abs(g["T"] - T) < 1e-6]
    if not e:
        sys.exit(f"no run at T = {T:g} K in this group (available: {[g['T'] for g in group]})")
    return e[0]


# ============================================================
# Per-frame x2,liq inside a fixed window
# ============================================================


def x2liq_vs_time(entry, timestep_fs=TIMESTEP_FS):
    """Liquid composition x2 per saved frame inside the fixed liquid window of the run; (None, None) without a window.
    """
    if entry["zwin"] is None:
        return None, None
    coord = entry["coord_fine"]
    zlo, zhi = entry["zwin"]
    sel = (coord >= zlo) & (coord <= zhi)
    ts = sorted(set(entry["fr_c1"]) & set(entry["fr_c2"]))
    t_ns = np.array(ts) * timestep_fs * 1e-6
    x2 = []
    for t in ts:
        r1 = entry["fr_c1"][t][sel].sum()
        r2 = entry["fr_c2"][t][sel].sum()
        x2.append(r2 / (r1 + r2) if (r1 + r2) > 0 else np.nan)
    return t_ns, np.array(x2)


# ============================================================
# Figure 1: 2 x 3 density-profile composite
# ============================================================


def profile_panel(ax, entry, branch, x2nom, state_label, show_ylabel):
    """One panel of the SI composite: density profiles, liquid window and x2,liq of one run."""
    c = entry["coord"]
    series = (
        ("total", entry["rho_tot"], r"$\mathrm{Total}$"),
        (1, entry["rho_c1"], r"$\mathrm{Component\ 1}$"),
        (2, entry["rho_c2"], r"$\mathrm{Component\ 2}$"),
    )
    for key, rho, lab in series:
        col = dc.DENSITY_COLORS[key]
        if SMOOTH > 1:
            ax.plot(c, rho, lw=1.0, color=col, alpha=0.30)  # raw (binned) profile
            ax.plot(c, smooth_profile(rho, SMOOTH), lw=2.5, color=col, label=lab)  # smoothed
        else:
            ax.plot(c, rho, lw=2.5, color=col, label=lab)
    if entry["zwin"] is not None:
        ax.axvspan(entry["zwin"][0], entry["zwin"][1], color="gold", alpha=0.25, lw=0)
        txt = rf"$x_{{2,\mathrm{{liq}}}} = {entry['x2']:.3f} \pm {entry['x2s']:.3f}$"
    else:
        txt = r"$\mathrm{fully\ crystalline}$"
    dc.style_axes(ax, r"$z/L_z$", r"$\rho\ (\mathrm{\AA^{-3}})$" if show_ylabel else "", xfs=24, yfs=22)
    if not show_ylabel:
        ax.set_ylabel("")
    ax.set_xlim(0, 1)
    ax.set_ylim(bottom=0)
    suffix = "" if state_label == "at crossing" else f" ({state_label})"  # middle column: temperature only
    ax.set_title(rf"$T = {entry['T']:g}\ \mathrm{{K}}$" + suffix, fontsize=16, pad=8)
    ax.text(
        0.03,
        0.05,
        txt,
        transform=ax.transAxes,
        fontsize=14,
        ha="left",
        va="bottom",
        bbox=dict(facecolor="white", edgecolor="none", alpha=0.85, pad=2),
    )


def make_profile_composite(g1, g2, sel1, sel2, k1, x1, k2, x2, out, show):
    """2 x 3 composite of density profiles (rows: branches; columns: below, at and above the liquidus)."""
    fig, axes = plt.subplots(2, 3, figsize=(18, 10.5), dpi=300, facecolor="white")
    labels = ("below liquidus", "at crossing", "above liquidus")
    for j, (T, lab) in enumerate(zip(sel1, labels)):
        profile_panel(axes[0, j], entry_at(g1, T), 1, x1, lab, j == 0)
    for j, (T, lab) in enumerate(zip(sel2, labels)):
        profile_panel(axes[1, j], entry_at(g2, T), 2, x2, lab, j == 0)
    fig.tight_layout(rect=(0, 0.05, 1, 0.95), h_pad=4.0)
    # row headers centred above each row (placed after layout so positions are final)
    for row, (br, k, xn) in enumerate(((1, k1, x1), (2, k2, x2))):
        pos = axes[row, 1].get_position()
        fig.text(
            0.5,
            pos.y1 + 0.045,
            rf"Component-{br} crystal branch: $(1-k) = {k}$, liquid $x_2 = {xn}$",
            ha="center",
            va="bottom",
            fontsize=17,
            fontweight="bold",
        )
    # one figure-level legend
    h, l = axes[0, 0].get_legend_handles_labels()
    fig.legend(
        h, l, loc="lower center", ncol=3, fontsize=15, frameon=False, handlelength=2.5, bbox_to_anchor=(0.5, 0.0)
    )
    path = os.path.join(out, "SI_density_profiles.png")
    fig.savefig(path, dpi=300, bbox_inches="tight")
    if show:
        plt.show()
    plt.close(fig)
    return path


# ============================================================
# Figure 2: x2,liq(t) convergence
# ============================================================


def make_convergence(g1, g2, sel1, sel2, k1, x1, k2, x2, out, show):
    """x2,liq vs time for the displayed runs of each branch (convergence check)."""
    fig, axes = plt.subplots(1, 2, figsize=(14, 5), dpi=300, facecolor="white")
    for ax, grp, sel, br, k, xn in ((axes[0], g1, sel1, 1, k1, x1), (axes[1], g2, sel2, 2, k2, x2)):
        for T, ls in zip(sel, ("--", "-", ":")):
            e = entry_at(grp, T)
            t, xx = x2liq_vs_time(e)
            if t is None:
                continue
            ax.plot(t, xx, lw=2.5, ls=ls, label=rf"${T:g}\ \mathrm{{K}}$")
        ax.axhline(xn, color="k", lw=1.2, ls="-", alpha=0.6)
        ax.axhline(overall_x2(br, xn), color="k", lw=1.2, ls="-.", alpha=0.6)
        dc.style_axes(ax, r"$\mathrm{Time}\ \mathrm{(ns)}$", r"$x_{2,\mathrm{liq}}$", xfs=26, yfs=24)
        ax.set_title(rf"component-{br} crystal, $(1-k)={k}$, $x_2={xn}$", fontsize=15, pad=8)
        dc.style_legend(ax)
    fig.tight_layout()
    path = os.path.join(out, "SI_x2liq_convergence.png")
    fig.savefig(path, dpi=300, bbox_inches="tight")
    if show:
        plt.show()
    plt.close(fig)
    return path


def make_all_brackets(runs, eq_frac, out, show):
    """x2,liq(t) for the two bracket runs of every (branch, k, x2): 2 x 3 grid (branch x k)."""
    ks = sorted({float(r["k"]) for r in runs})
    fig, axes = plt.subplots(2, len(ks), figsize=(6 * len(ks), 9), dpi=300, facecolor="white", squeeze=False)
    for i, br in enumerate((1, 2)):
        for j, k in enumerate(ks):
            ax = axes[i, j]
            xs = sorted({r["x2"] for r in runs if r["branch"] == br and float(r["k"]) == k})
            for xn in xs:
                grp = load_group(runs, br, k, xn, eq_frac)
                if not grp:
                    continue
                Tb, Tc, Ta = pick_temperatures(grp, br, xn)
                T = np.array([e["T"] for e in grp])
                xl = np.array([e["x2"] for e in grp])
                ok = ~np.isnan(xl)
                # bracket = Tc and its neighbour on the other side of the crossing
                order = np.argsort(np.abs(T[ok] - Tc))
                Tv = T[ok][order]
                for TT, ls in zip(Tv[:2], ("-", "--")):
                    t, xx = x2liq_vs_time(entry_at(grp, TT))
                    if t is None:
                        continue
                    ax.plot(t, xx, lw=2.0, ls=ls, label=rf"$x_2={xn}$, ${TT:g}$ K")
                ax.axhline(xn, color="k", lw=0.8, alpha=0.4)
            dc.style_axes(
                ax,
                r"$\mathrm{Time}\ \mathrm{(ns)}$" if i == 1 else "",
                r"$x_{2,\mathrm{liq}}$" if j == 0 else "",
                xfs=22,
                yfs=20,
            )
            ax.set_title(rf"component-{br} crystal, $(1-k)={k}$", fontsize=14, pad=6)
            ax.legend(fontsize=10, frameon=False, ncol=2)
    fig.tight_layout()
    path = os.path.join(out, "SI_x2liq_convergence_all.png")
    fig.savefig(path, dpi=300, bbox_inches="tight")
    if show:
        plt.show()
    plt.close(fig)
    return path


# ============================================================
# Main
# ============================================================


def main():
    """Load the runs, choose the representative temperatures and write the SI density figures."""
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", action="append", default=None, help="sweep root(s); may be repeated")
    ap.add_argument("--out", default="figures_SI")
    ap.add_argument("--eq-frac", type=float, default=0.5)
    ap.add_argument(
        "--comp1",
        nargs=2,
        type=float,
        default=(1.01, 0.2),
        metavar=("K", "X2"),
        help="representative (1-k, x2) for the component-1 branch",
    )
    ap.add_argument(
        "--comp2",
        nargs=2,
        type=float,
        default=(1.01, 0.8),
        metavar=("K", "X2"),
        help="representative (1-k, x2) for the component-2 branch",
    )
    ap.add_argument("--temps1", nargs=3, type=float, metavar=("T_BELOW", "T_CROSS", "T_ABOVE"))
    ap.add_argument("--temps2", nargs=3, type=float, metavar=("T_BELOW", "T_CROSS", "T_ABOVE"))
    ap.add_argument(
        "--all-brackets", action="store_true", help="also write x2,liq(t) for the bracket runs of every system"
    )
    ap.add_argument(
        "--nbins",
        type=int,
        default=100,
        help="common number of z-bins for both branches (profiles with more bins are rebinned "
        "conservatively; default 100 = the comp-1 resolution)",
    )
    ap.add_argument(
        "--smooth",
        type=int,
        default=5,
        help="moving-average window (bins) for the displayed curve; the raw binned profile is "
        "drawn faintly behind it. 0 or 1 disables smoothing. Default 5.",
    )
    ap.add_argument("--show", action="store_true")
    args = ap.parse_args()

    global NBINS, SMOOTH
    NBINS, SMOOTH = args.nbins, args.smooth
    roots = args.root or ["."]
    print("Searching:")
    runs = dc.discover_runs(roots)
    if not runs:
        sys.exit("No runs found.")
    for r in runs:
        r["n_atoms"] = dc.n_atoms_from_datafile(r["dir"])
    os.makedirs(args.out, exist_ok=True)

    k1, x1 = args.comp1
    k2, x2 = args.comp2
    g1 = load_group(runs, 1, k1, x1, args.eq_frac)
    g2 = load_group(runs, 2, k2, x2, args.eq_frac)
    if not g1:
        sys.exit(f"no branch-1 runs for (1-k)={k1}, x2={x1}")
    if not g2:
        sys.exit(f"no branch-2 runs for (1-k)={k2}, x2={x2}")

    sel1 = tuple(args.temps1) if args.temps1 else pick_temperatures(g1, 1, x1)
    sel2 = tuple(args.temps2) if args.temps2 else pick_temperatures(g2, 2, x2)
    print(f"branch 1: (1-k)={k1}, x2={x1}: T below/cross/above = {sel1}")
    print(f"branch 2: (1-k)={k2}, x2={x2}: T below/cross/above = {sel2}")
    for lab, g, sel in (("branch 1", g1, sel1), ("branch 2", g2, sel2)):
        for T in sel:
            e = entry_at(g, T)
            print(
                f"   {lab} T={T:g}: x2,liq = {e['x2']:.4f} +/- {e['x2s']:.4f}"
                if not np.isnan(e['x2'])
                else f"   {lab} T={T:g}: fully crystalline"
            )

    p1 = make_profile_composite(g1, g2, sel1, sel2, k1, x1, k2, x2, args.out, args.show)
    p2 = make_convergence(g1, g2, sel1, sel2, k1, x1, k2, x2, args.out, args.show)
    print("wrote", p1)
    print("wrote", p2)
    if args.all_brackets:
        print("wrote", make_all_brackets(runs, args.eq_frac, args.out, args.show))


if __name__ == "__main__":
    main()
