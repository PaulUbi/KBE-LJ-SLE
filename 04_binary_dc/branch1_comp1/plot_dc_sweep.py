#!/usr/bin/env python3
"""
plot_dc_sweep.py -- post-process the binary direct-coexistence sweep.

Walks the directory tree produced by run_dc_sweep.sh,

    comp<B>/k<1-k>/x<xx>/T<T>/
        ar_simulation_<T>.txt
        density_<T>.txt  density_1_<T>.txt  density_2_<T>.txt
        data_file_<xx>.data

and produces (with --alt: the panels of SI Fig. S14):

  1. PE_c<B>_k<k>_x<xx>.png
        Potential energy per atom (kJ/mol) vs time (ns), all temperatures
        of one (branch, 1-k, x) overlaid.  One figure per (B, k, x).

  2. rho_c<B>_k<k>_x<xx>_T<T>.png
        Time-averaged number-density profiles along z (total, component 1,
        component 2).  One figure per run.

  3. rhoT_c<B>_k<k>_x<xx>.png
        Profile of the LIQUID-ONLY species across all temperatures of one
        (B, k, x), so the solid-slab boundaries can be seen moving with T.
        One figure per (B, k, x).

  4. dc_sweep_summary.csv
        Per run: mean PE per atom over the analysis window
        and the liquid-phase composition x2 estimated from the density
        profiles (mean +/- std over three sub-windows of the liquid region).

Atom-type convention (from the two LAMMPS templates):
    branch 1 : type 1 = sigma 3.405 (paper component 1), type 2 = sigma 4.006
    branch 2 : type 1 = sigma 4.006 (paper component 2), type 2 = sigma 3.405
The script maps LAMMPS types back to PAPER components, so every label and
the reported x2 refer to the paper's component 2 (sigma = 4.006 A).

Usage:
    python plot_dc_sweep.py                       # root = ., out = ./figures_dc
    python plot_dc_sweep.py --root /path/to/sweep --root /path/to/other/sweep --out figures
        (several --root flags may be given; both comp<B>/k*/x*/T* and bare
         k*/x*/T* layouts are recognized, branch inferred from x if needed)
    python plot_dc_sweep.py --eq-frac 0.5         # discard first 50% of frames
    python plot_dc_sweep.py --show                # display interactively
    python plot_dc_sweep.py --alt                 # alternative representation (temperature colorbar
                                                  # instead of a legend for sweeps with > 8 temperatures),
                                                  # written to figure_alternative/ -- the default --out
                                                  # figures are left untouched
"""

import argparse
import glob
import os
import re
import sys

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.cm  # noqa: E402
import matplotlib.colors  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402


# ============================================================
# CONFIGURATION
# ============================================================

TIMESTEP_FS = 1.0  # LAMMPS timestep, fs
KCAL_TO_KJ = 4.184
N_ATOMS_FALLBACK = 9072  # used only if the data file cannot be read

# LAMMPS type -> paper component, per branch
TYPE_TO_COMPONENT = {
    1: {1: 1, 2: 2},
    2: {1: 2, 2: 1},
}
# which paper component forms the crystal on each branch
CRYSTAL_COMPONENT = {1: 1, 2: 2}

# colours for the three density curves (total, comp 1, comp 2)
DENSITY_COLORS = {"total": "black", 1: "tab:red", 2: "tab:blue"}


# ============================================================
# Publication-ready plotting style (identical to the PE template)
# ============================================================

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
        "figure.dpi": 300,
    }
)


def style_axes(ax, xlabel, ylabel, xfs=32, yfs=27):
    """Apply the template's axis styling to an Axes object."""
    ax.set_xlabel(xlabel, fontsize=xfs, labelpad=10, fontweight="bold")
    ax.set_ylabel(ylabel, fontsize=yfs, labelpad=10, fontweight="bold")
    ax.tick_params(axis="both", which="major", labelsize=20, pad=8, direction="out", width=2.5, length=7)
    ax.tick_params(axis="both", which="minor", direction="out", width=1.5, length=4)
    ax.minorticks_on()
    for tick in ax.get_xticklabels() + ax.get_yticklabels():
        tick.set_fontweight("normal")
    for spine in ax.spines.values():
        spine.set_linewidth(2.5)
    ax.grid(False)


def style_legend(ax, ncol=1, loc="best", fontsize=16):
    """Legend in the common plot style."""
    ax.legend(
        loc=loc, fontsize=fontsize, frameon=False, handlelength=2.5, handletextpad=0.6, labelspacing=0.4, ncol=ncol
    )


def finish(fig, path, show):
    """Tight layout, save at 300 dpi, optionally show, close."""
    fig.tight_layout()
    fig.savefig(path, dpi=300, bbox_inches="tight")
    if show:
        plt.show()
    plt.close(fig)


# ============================================================
# Discovery
# ============================================================

RUN_RE_COMP = re.compile(r"comp(?P<B>[12])[/\\]k(?P<k>[\d.]+)[/\\]x(?P<x>\d+)[/\\]T(?P<T>[\d.]+)$")
RUN_RE_BARE = re.compile(r"k(?P<k>[\d.]+)[/\\]x(?P<x>\d+)[/\\]T(?P<T>[\d.]+)$")


def discover_runs(roots, strict=False):
    """
    Return a list of dicts describing every run directory under the given
    roots. Two layouts are accepted in each root:

        <root>/comp<B>/k<k>/x<xx>/T<T>/     (branch taken from comp<B>)
        <root>/k<k>/x<xx>/T<T>/             (branch inferred from x:
                                             x <= 0.5 -> branch 1, else 2)
    """
    runs, seen = [], set()
    for root in roots:
        found_here = 0
        cands = glob.glob(os.path.join(root, "comp*", "k*", "x*", "T*")) + glob.glob(
            os.path.join(root, "k*", "x*", "T*")
        )
        for d in cands:
            d = os.path.normpath(d)
            if not os.path.isdir(d) or d in seen:
                continue
            m = RUN_RE_COMP.search(d)
            if m:
                B = int(m["B"])
            else:
                m = RUN_RE_BARE.search(d)
                if not m:
                    continue
                B = 1 if int(m["x"]) <= 5 else 2
            k = m["k"]
            x = m["x"]
            T = float(m["T"])
            pe_file = os.path.join(d, f"ar_simulation_{m['T']}.txt")
            if not (os.path.isfile(pe_file) or os.path.isfile(os.path.join(d, f"density_{m['T']}.txt"))):
                continue  # a run needs its thermo output, or (time-averaged) density profiles only
            seen.add(d)
            found_here += 1
            runs.append(
                dict(
                    dir=d,
                    branch=B,
                    k=k,
                    x=x,
                    x2=int(x) / 10.0,
                    T=T,
                    Tstr=m["T"],
                    pe_file=pe_file,
                    rho_files=[
                        os.path.join(d, f"density_{m['T']}.txt"),
                        os.path.join(d, f"density_1_{m['T']}.txt"),
                        os.path.join(d, f"density_2_{m['T']}.txt"),
                    ],
                )
            )
        print(f"  {root}: {found_here} runs")

    # ---- duplicate detection: same (branch, k, x, T) in more than one dir ----
    by_key = {}
    for r in runs:
        by_key.setdefault((r["branch"], r["k"], r["x"], r["T"]), []).append(r)
    dups = {key: rs for key, rs in by_key.items() if len(rs) > 1}
    if dups and strict:
        for key, rs in dups.items():
            print(f"[DUPLICATE] branch {key[0]}, (1-k)={key[1]}, x={key[2]}, T={key[3]:g}:")
            for r in rs:
                print(f"             {r['dir']}")
        sys.exit(f"{len(dups)} duplicated runs found; remove one copy and run again (--strict).")
    if dups:
        print(f"\n[WARN] {len(dups)} (branch,k,x,T) combinations appear in more than one directory.")
        print("       Keeping, for each, the copy whose ar_simulation file has the most lines")
        print("       (i.e. the most complete run); the others are ignored. Dropped copies:")
        kept = []
        for key, rs in by_key.items():
            if len(rs) == 1:
                kept.append(rs[0])
                continue

            def nlines(r):
                """Number of lines of the run's thermo file (-1 if unreadable); used to keep the longer of duplicated
                runs.
                """
                try:
                    with open(r["pe_file"]) as fh:
                        return sum(1 for _ in fh)
                except OSError:
                    return -1

            rs.sort(key=nlines, reverse=True)
            kept.append(rs[0])
            for r in rs[1:]:
                print(f"         dropped {r['dir']}  ({nlines(r)} lines; kept {rs[0]['dir']} with {nlines(rs[0])})")
        runs = kept
        print("       Use --strict to abort instead, then remove the duplicate tree.\n")

    runs.sort(key=lambda r: (r["branch"], float(r["k"]), r["x"], r["T"]))
    return runs


def n_atoms_from_datafile(run_dir):
    """Read 'N atoms' from the LAMMPS data file in the run directory."""
    for f in glob.glob(os.path.join(run_dir, "*.data")):
        with open(f) as fh:
            for line in fh:
                m = re.match(r"\s*(\d+)\s+atoms\b", line)
                if m:
                    return int(m.group(1))
    return N_ATOMS_FALLBACK


# ============================================================
# Readers
# ============================================================

PE_COLUMNS = ["Step", "V", "Dens", "T", "P", "KE", "PE", "U", "H"]


def read_pe(pe_file, n_atoms, timestep_fs=TIMESTEP_FS):
    """Return (time_ns, PE_kJ_per_mol_per_atom) arrays."""
    df = pd.read_csv(pe_file, sep=r"\s+", names=PE_COLUMNS, comment="#")
    df = df.apply(pd.to_numeric, errors="coerce").dropna(subset=["Step", "PE"])
    if df.empty:
        return None, None
    t_ns = (df["Step"] - df["Step"].iloc[0]).to_numpy() * timestep_fs * 1e-6
    pe = df["PE"].to_numpy() * KCAL_TO_KJ / n_atoms
    return t_ns, pe


def read_chunk_profile(path):
    """
    Parse a LAMMPS fix ave/chunk file (density/number along z).
    Returns (coord, frames) where coord is the sorted array of Coord1 values
    (reduced z) and frames is a dict {timestep: np.array(density per coord)}.
    """
    coord = None
    frames = {}
    with open(path) as fh:
        lines = fh.readlines()
    i, n = 0, len(lines)
    while i < n:
        s = lines[i].strip()
        if not s or s.startswith("#"):
            i += 1
            continue
        parts = s.split()
        try:
            ts, nchunk = int(float(parts[0])), int(float(parts[1]))
        except (ValueError, IndexError):
            i += 1
            continue
        i += 1
        c, v = [], []
        for _ in range(nchunk):
            if i >= n:
                break
            p = lines[i].split()
            i += 1
            if len(p) < 4:
                continue
            try:
                c.append(float(p[1]))
                v.append(float(p[3]))
            except ValueError:
                continue
        if c:
            c = np.asarray(c)
            v = np.asarray(v)
            order = np.argsort(c)
            c, v = c[order], v[order]
            if coord is None:
                coord = c
            frames[ts] = v
    return coord, frames


def time_average_profile(frames, eq_frac):
    """Average frames whose timestep is beyond eq_frac of the last timestep."""
    if not frames:
        return None
    ts = np.array(sorted(frames))
    keep = ts[ts >= eq_frac * ts[-1]]
    if len(keep) == 0:
        keep = ts[-1:]
    return np.mean([frames[t] for t in keep], axis=0), len(keep)


# ============================================================
# Liquid-phase composition from the profiles
# ============================================================


def liquid_composition(coord, rho_c1, rho_c2, crystal_component, trim=0.15, thresh=0.5):
    """
    Estimate the liquid-phase x2 (paper component 2) from time-averaged
    profiles. The liquid region is where the LIQUID-ONLY species (the one
    not forming the crystal) exceeds `thresh` of its plateau value; its
    inner (1-2*trim) fraction is used. x2 = rho2/(rho1+rho2), with the std
    taken over three equal sub-windows.
    Returns (x2_mean, x2_std, (z_lo, z_hi)) or (nan, nan, None).
    """
    liquid_only = rho_c2 if crystal_component == 1 else rho_c1
    plateau = np.percentile(liquid_only, 90)
    if plateau <= 0:
        return np.nan, np.nan, None
    mask = liquid_only > thresh * plateau
    if mask.sum() < 6:
        return np.nan, np.nan, None
    # largest contiguous block of the mask (the liquid slab may wrap the box;
    # take the longest run)
    idx = np.where(mask)[0]
    splits = np.split(idx, np.where(np.diff(idx) != 1)[0] + 1)
    block = max(splits, key=len)
    lo_i, hi_i = block[0], block[-1]
    width = hi_i - lo_i
    lo_i2 = int(lo_i + trim * width)
    hi_i2 = int(hi_i - trim * width)
    if hi_i2 - lo_i2 < 3:
        return np.nan, np.nan, None
    sel = slice(lo_i2, hi_i2 + 1)
    r1, r2 = rho_c1[sel], rho_c2[sel]
    edges = np.linspace(0, len(r1), 4).astype(int)
    xs = []
    for j in range(3):
        a, b = edges[j], edges[j + 1]
        tot = r1[a:b].sum() + r2[a:b].sum()
        if tot > 0:
            xs.append(r2[a:b].sum() / tot)
    if not xs:
        return np.nan, np.nan, None
    return float(np.mean(xs)), float(np.std(xs, ddof=1) if len(xs) > 1 else 0.0), (coord[lo_i2], coord[hi_i2])


# ============================================================
# Plot 1: PE vs time, all T of one (B, k, x)
# ============================================================


def _dedupe_by_T(group):
    """One run per temperature: keep the copy with the longest PE file."""
    best = {}
    for r in group:
        try:
            n = sum(1 for _ in open(r["pe_file"]))
        except OSError:
            n = -1
        if r["T"] not in best or n > best[r["T"]][0]:
            best[r["T"]] = (n, r)
    return [v[1] for v in sorted(best.values(), key=lambda v: v[1]["T"])]


def _temperature_colors(group, cmap="coolwarm"):
    """Sequential colors by temperature, plus a ScalarMappable for a colorbar."""
    Ts = np.array([r["T"] for r in group])
    norm = matplotlib.colors.Normalize(vmin=Ts.min(), vmax=Ts.max())
    cm = plt.get_cmap(cmap)
    sm = matplotlib.cm.ScalarMappable(norm=norm, cmap=cm)
    sm.set_array([])
    return {r["T"]: cm(norm(r["T"])) for r in group}, sm


def add_T_colorbar(fig, ax, sm, Ts):
    """Temperature colour bar with integer ticks (thinned for long sweeps)."""
    cb = fig.colorbar(sm, ax=ax, pad=0.02, aspect=25)
    cb.set_label(r"$T\ \mathrm{(K)}$", fontsize=22, labelpad=10)
    cb.ax.tick_params(labelsize=16, width=2, length=6)
    cb.outline.set_linewidth(2.0)
    # integer ticks only, thinned if the sweep is long
    ticks = np.arange(np.ceil(Ts.min()), np.floor(Ts.max()) + 1)
    step = max(1, int(np.ceil(len(ticks) / 8)))
    cb.set_ticks(ticks[::step])


LEGEND_MAX = 8  # in "alternative" mode: above this many curves use a colorbar
STYLE = "legend"  # "legend" (default representation) or "colorbar" (alternative); set from --alt


def plot_pe_group(group, out, show):
    """PE per atom vs time of all temperatures of one (branch, 1-k, x2) -> PE_c<B>_k<k>_x<xx>.png."""
    group = _dedupe_by_T(group)
    fig, ax = plt.subplots(figsize=(7, 5), dpi=300, facecolor="white")
    use_cbar = (STYLE == "colorbar") and len(group) > LEGEND_MAX
    colors, sm = _temperature_colors(group) if use_cbar else ({}, None)
    for r in group:
        t, pe = read_pe(r["pe_file"], r["n_atoms"])
        if t is None:
            print(f"[WARN] no PE data in {r['pe_file']}")
            continue
        kw = dict(color=colors[r["T"]]) if use_cbar else dict(label=rf"${r['T']:g}\ \mathrm{{K}}$")
        ax.plot(t, pe, linewidth=2.0 if use_cbar else 2.5, **kw)
    style_axes(ax, r"$\mathrm{Time}\ \mathrm{(ns)}$", r"$\mathrm{PE}\ \mathrm{(kJ/mol)}$")
    if use_cbar:
        add_T_colorbar(fig, ax, sm, np.array([r["T"] for r in group]))
    else:
        style_legend(ax, ncol=1 if len(group) <= 6 else 2)
    B, k, x = group[0]["branch"], group[0]["k"], group[0]["x"]
    finish(fig, os.path.join(out, f"PE_c{B}_k{k}_x{x}.png"), show)


# ============================================================
# Plot 2: density profiles of one run (total, comp 1, comp 2)
# ============================================================


def plot_density_run(r, prof, out, show):
    """Time-averaged density profiles (total, component 1, component 2) of one run."""
    coord, rho_tot, rho_c1, rho_c2 = prof
    fig, ax = plt.subplots(figsize=(7, 5), dpi=300, facecolor="white")
    ax.plot(coord, rho_tot, linewidth=2.5, color=DENSITY_COLORS["total"], label=r"$\mathrm{Total}$")
    ax.plot(coord, rho_c1, linewidth=2.5, color=DENSITY_COLORS[1], label=r"$\mathrm{Component\ 1}$")
    ax.plot(coord, rho_c2, linewidth=2.5, color=DENSITY_COLORS[2], label=r"$\mathrm{Component\ 2}$")
    style_axes(ax, r"$z/L_z$", r"$\rho\ (\mathrm{\AA^{-3}})$")
    ax.set_xlim(0, 1)
    leg = ax.legend(
        loc="best",
        fontsize=16,
        frameon=False,
        handlelength=2.5,
        handletextpad=0.6,
        labelspacing=0.4,
        ncol=1,
        title=rf"$T = {r['T']:g}\ \mathrm{{K}}$",
        title_fontsize=16,
    )
    leg._legend_box.align = "left"
    finish(fig, os.path.join(out, f"rho_c{r['branch']}_k{r['k']}_x{r['x']}_T{r['Tstr']}.png"), show)


# ============================================================
# Plot 3: liquid-only species profile across T, one (B, k, x)
# ============================================================


def plot_density_vs_T(group, profiles, out, show):
    """Profile of the liquid-only species for all temperatures of one (branch, 1-k, x2)."""
    group = _dedupe_by_T(group)
    B, k, x = group[0]["branch"], group[0]["k"], group[0]["x"]
    liquid_comp = 2 if CRYSTAL_COMPONENT[B] == 1 else 1
    fig, ax = plt.subplots(figsize=(7, 5), dpi=300, facecolor="white")
    use_cbar = (STYLE == "colorbar") and len(group) > LEGEND_MAX
    colors, sm = _temperature_colors(group) if use_cbar else ({}, None)
    for r in group:
        prof = profiles.get(r["dir"])
        if prof is None:
            continue
        coord, _, rho_c1, rho_c2 = prof
        rho = rho_c2 if liquid_comp == 2 else rho_c1
        kw = dict(color=colors[r["T"]]) if use_cbar else dict(label=rf"${r['T']:g}\ \mathrm{{K}}$")
        ax.plot(coord, rho, linewidth=2.0 if use_cbar else 2.5, **kw)
    style_axes(ax, r"$z/L_z$", rf"$\rho_{liquid_comp}\ (\mathrm{{\AA^{{-3}}}})$")
    ax.set_xlim(0, 1)
    if use_cbar:
        add_T_colorbar(fig, ax, sm, np.array([r["T"] for r in group]))
    else:
        style_legend(ax, ncol=1 if len(group) <= 6 else 2)
    finish(fig, os.path.join(out, f"rhoT_c{B}_k{k}_x{x}.png"), show)


# ============================================================
# Main
# ============================================================


def main():
    """Find all runs under --root, analyse them, write the figures and dc_sweep_summary.csv."""
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument(
        "--root",
        action="append",
        default=None,
        help="directory containing comp1/, comp2/, or k*/x*/T* trees; may be given more than once",
    )
    ap.add_argument("--out", default="figures_dc", help="output directory for figures and CSV")
    ap.add_argument(
        "--eq-frac",
        type=float,
        default=0.5,
        help="fraction of the trajectory to discard before time-averaging profiles and PE (default 0.5)",
    )
    ap.add_argument("--show", action="store_true", help="also display figures interactively")
    ap.add_argument("--no-per-run", action="store_true", help="skip the per-run density figures")
    ap.add_argument(
        "--strict", action="store_true", help="abort if the same (branch,k,x,T) is found in more than one directory"
    )
    ap.add_argument(
        "--alt",
        action="store_true",
        help="ALTERNATIVE representation: temperature encoded by a colorbar instead of a legend for dense sweeps; "
        "written to the figure_alternative/ directory (next to --out) instead of --out",
    )
    args = ap.parse_args()
    global STYLE
    if args.alt:
        STYLE = "colorbar"
        args.out = os.path.join(
            os.path.dirname(os.path.abspath(args.out)) if os.path.basename(args.out) else args.out, "figure_alternative"
        )

    roots = args.root or ["."]
    print("Searching:")
    runs = discover_runs(roots, strict=args.strict)
    if not runs:
        for root in roots:
            tree = sorted(os.path.basename(p) for p in glob.glob(os.path.join(root, "*")) if os.path.isdir(p))
            print(f"  {os.path.abspath(root)}: top-level directories = {tree}")
        sys.exit(
            "No runs found. Expected <root>/comp<B>/k*/x*/T*/ or <root>/k*/x*/T*/, "
            "each containing ar_simulation_<T>.txt"
        )
    os.makedirs(args.out, exist_ok=True)
    print(f"Found {len(runs)} runs.")

    # ---- per-run: N atoms, density profiles, summary metrics ----
    profiles, rows = {}, []
    for r in runs:
        r["n_atoms"] = n_atoms_from_datafile(r["dir"])
        B = r["branch"]
        tmap = TYPE_TO_COMPONENT[B]

        # PE metrics over the analysis window
        t, pe = read_pe(r["pe_file"], r["n_atoms"])
        pe_mean = np.nan
        if t is not None and len(t) > 10:
            keep = t >= args.eq_frac * t[-1]
            pe_mean = float(pe[keep].mean())

        # density profiles (LAMMPS type -> paper component)
        prof_ok = all(os.path.isfile(f) for f in r["rho_files"])
        x2m = x2s = np.nan
        zwin = None
        if prof_ok:
            coord, ftot = read_chunk_profile(r["rho_files"][0])
            _, f1 = read_chunk_profile(r["rho_files"][1])  # LAMMPS type 1
            _, f2 = read_chunk_profile(r["rho_files"][2])  # LAMMPS type 2
            if coord is not None and ftot and f1 and f2:
                rho_tot, nfr = time_average_profile(ftot, args.eq_frac)
                rho_t1, _ = time_average_profile(f1, args.eq_frac)
                rho_t2, _ = time_average_profile(f2, args.eq_frac)
                by_comp = {tmap[1]: rho_t1, tmap[2]: rho_t2}
                rho_c1, rho_c2 = by_comp[1], by_comp[2]
                profiles[r["dir"]] = (coord, rho_tot, rho_c1, rho_c2)
                x2m, x2s, zwin = liquid_composition(coord, rho_c1, rho_c2, CRYSTAL_COMPONENT[B])
                if not args.no_per_run:
                    plot_density_run(r, profiles[r["dir"]], args.out, args.show)
        else:
            print(f"[WARN] density files missing in {r['dir']}")

        rows.append(
            dict(
                branch=B,
                one_minus_k=r["k"],
                x2_nominal=r["x2"],
                T_K=r["T"],
                n_atoms=r["n_atoms"],
                PE_mean_kJmol=pe_mean,
                x2_liquid=x2m,
                x2_liquid_std=x2s,
                liquid_window_zlo=None if zwin is None else zwin[0],
                liquid_window_zhi=None if zwin is None else zwin[1],
            )
        )
        print(
            f"  c{B} k={r['k']} x={r['x']} T={r['T']:g}: PE={pe_mean:.4f} kJ/mol  x2_liq={x2m:.4f}"
        )

    # ---- per-(B,k,x): PE overlay and liquid-species profile overlay ----
    groups = {}
    for r in runs:
        groups.setdefault((r["branch"], r["k"], r["x"]), []).append(r)
    for key, group in sorted(groups.items()):
        plot_pe_group(group, args.out, args.show)
        plot_density_vs_T(group, profiles, args.out, args.show)

    # ---- summary CSV ----
    summ = pd.DataFrame(rows)
    csv = os.path.join(args.out, "dc_sweep_summary.csv")
    summ.to_csv(csv, index=False, float_format="%.6g")
    print(
        f"\nWrote {len(groups)} PE figures, {len(groups)} profile-vs-T figures,"
        f" {len(profiles) if not args.no_per_run else 0} per-run profile figures, and {csv}"
    )


if __name__ == "__main__":
    main()
