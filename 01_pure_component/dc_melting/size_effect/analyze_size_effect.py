#!/usr/bin/env python3
"""
analyze_size_effect.py -- Tm of pure Ar vs box size (finite-size study, SI Table S4).

For every box size (the base 9 x 9 x 14 case in base_9x9x14/ plus each case folder
listed in sizes.txt) this script reads the DC potential-energy traces ar_simulation_<T>.txt and finds Tm in
two ways:

  bracket   highest T whose run crystallized and lowest T whose run melted (from the PE at the end)
  rate fit  slope dPE/dt of each trace while the interface moves (from 0.05 ns until the run is
            halfway to its final plateau), fitted linearly against T; Tm is where the line crosses zero

All boxes use the same protocol: prepared at 82.5 K, 1 atm, LJ sigma = 3.405 A, eps = 0.238122 kcal/mol,
rc = 10 A with tail corrections, 10 ns NPT (z only) DC runs at 80-85 K.

Inputs: ar_simulation_<T>.txt (80-85 K) and dc_start.data of each case folder, placed next to this script as
        base_9x9x14/, A1_6x6x14/, A2_12x12x14/, A3_16x16x14/, B1_9x9x28/ (raw DC output, not in this repository;
        see Raw data in the top-level README).
Outputs (in this folder), written only when all five case folders are present, so that a partial run never
overwrites the published results:
  Tm_size_effect.csv           one row per box size (the rate-fit T_m is a secondary estimate, not used in the paper)
  Tm_size_effect.pdf / .png    Tm vs 1/N, with the rate-fit uncertainty

Usage:  python3 analyze_size_effect.py
"""
import os
import re
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
KCAL_TO_KJ = 4.184
TIMESTEP_FS = 1.0


def read_box(path):
    """Atom count and box lengths (A) from a LAMMPS data file."""
    n, L = None, {}
    with open(path) as fh:
        for line in fh:
            s = line.split("#")[0].split()
            if len(s) == 2 and s[1] == "atoms":
                n = int(s[0])
            elif len(s) == 4 and s[2] in ("xlo", "ylo", "zlo"):
                L[s[2][0]] = float(s[1]) - float(s[0])
            elif s[:1] == ["Atoms"]:
                break
    return n, L


def load_trace(path, n_atoms):
    """Time (ns) and potential energy per atom (kJ/mol) of one DC run, without the minimized step 0."""
    d = np.loadtxt(path)
    t = (d[:, 0] - d[0, 0]) * TIMESTEP_FS * 1e-6  # ns
    pe = d[:, 6] * KCAL_TO_KJ / n_atoms  # kJ/mol per atom
    return t[1:], pe[1:]  # drop step 0 (energy-minimized structure)


def interface_rate(t, pe):
    """Slope dPE/dt (kJ/mol/ns) while the interface moves: from 0.05 ns until the run is halfway to its plateau."""
    p0 = pe[(t >= 0.02) & (t < 0.06)].mean()
    pend = pe[t >= t[-1] - 0.5].mean()
    frac = (pe - p0) / (pend - p0)
    i_end = np.argmax(frac > 0.5) if (frac > 0.5).any() else len(t) - 1
    m = (t >= 0.05) & (t <= t[i_end])
    if m.sum() < 20:
        m = (t >= 0.05) & (t <= 0.25)
    return np.polyfit(t[m], pe[m], 1)[0]


RATEFIT_NOTE = "# Tm_ratefit and Tm_ratefit_err: secondary estimate (zero crossing of the interface-motion rate dPE/dt vs T), not used in the paper. The paper uses the bracket: crystal grows at T_crystal, melts at T_liquid (T_m = 82.5 +- 0.5 K for every box size; SI Table S4)."


def analyze(folder, label):
    """T_m of one box size from its DC traces (crystal/melt bracket and rate fit); None if the runs are missing."""
    data = os.path.join(folder, "dc_start.data")
    files = {}
    if not os.path.isdir(folder):
        print(f"{label:<14} not submitted yet, skipped")
        return None
    for f in os.listdir(folder):
        m = re.fullmatch(r"ar_simulation_(\d+(?:\.\d+)?)\.txt", f)
        if m:
            files[float(m.group(1))] = os.path.join(folder, f)
    if not os.path.exists(data) or len(files) < 3:
        print(f"{label:<14} not ready ({len(files)} runs found), skipped")
        return None
    n, L = read_box(data)
    temps, rates, finals = [], [], []
    for T in sorted(files):
        t, pe = load_trace(files[T], n)
        temps.append(T)
        rates.append(interface_rate(t, pe))
        finals.append(pe[t >= t[-1] - 0.5].mean())
    temps, rates, finals = map(np.array, (temps, rates, finals))
    mid = 0.5 * (finals.min() + finals.max())
    crystal, liquid = temps[finals < mid], temps[finals >= mid]
    t_c = crystal.max() if crystal.size else np.nan
    t_l = liquid.min() if liquid.size else np.nan
    (a, b), cov = np.polyfit(temps, rates, 1, cov=True)
    tm = -b / a
    jac = np.array([b / a**2, -1.0 / a])
    err = float(np.sqrt(jac @ cov @ jac))
    print(
        f"{label:<14} N = {n:6d}  Lx = {L['x']:6.2f} A  Lz = {L['z']:6.1f} A  "
        f"bracket {t_c:g}-{t_l:g} K  rate fit Tm = {tm:.2f} ± {err:.2f} K"
    )
    return dict(
        case=label,
        N=n,
        Lx=L["x"],
        Lz=L["z"],
        T_crystal=t_c,
        T_liquid=t_l,
        Tm=tm,
        Tm_err=err,
        temps=" ".join(f"{x:g}" for x in temps),
    )


def main():
    """Analyze the base case and every case in sizes.txt; write Tm_size_effect.csv/.pdf/.png."""
    cases = [(os.path.join(HERE, "base_9x9x14"), "base_9x9x14")]
    with open(os.path.join(HERE, "sizes.txt")) as fh:
        for line in fh:
            f = line.split()
            if not f or f[0].startswith("#"):
                continue
            case, nx, nz = f[0], f[1], f[2]
            name = f"{case}_{nx}x{nx}x{nz}"
            cases.append((os.path.join(HERE, name), name))

    rows = [r for r in (analyze(folder, label) for folder, label in cases) if r]
    if len(rows) < len(cases):
        found = {r["case"] for r in rows}
        missing = [label for _, label in cases if label not in found]
        raise SystemExit(
            f"case folders missing or incomplete: {', '.join(missing)}; Tm_size_effect.csv/.pdf/.png not written "
            "(they hold the results of all five box sizes)"
        )
    rows.sort(key=lambda r: r["N"])

    keys = ["case", "N", "Lx", "Lz", "T_crystal", "T_liquid", "Tm", "Tm_err", "temps"]
    header = ["case", "N", "Lx", "Lz", "T_crystal", "T_liquid", "Tm_ratefit", "Tm_ratefit_err", "temps"]
    with open(os.path.join(HERE, "Tm_size_effect.csv"), "w") as fh:
        fh.write(RATEFIT_NOTE + "\n")
        fh.write(",".join(header) + "\n")
        for r in rows:
            fh.write(",".join(f"{r[k]:.4f}" if isinstance(r[k], float) else str(r[k]) for k in keys) + "\n")

    plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "axes.linewidth": 2.0})
    fig, ax = plt.subplots(figsize=(7, 5), dpi=300)
    inv_n = np.array([1.0 / r["N"] for r in rows])
    tm = np.array([r["Tm"] for r in rows])
    err = np.array([r["Tm_err"] for r in rows])
    ax.errorbar(inv_n * 1e4, tm, yerr=err, fmt="o", ms=8, color="blue", capsize=5, lw=2)
    for r, x in zip(rows, inv_n * 1e4):
        ax.annotate(f"{r['N']:,}", (x, r["Tm"]), textcoords="offset points", xytext=(8, -14), fontsize=11)
    if len(rows) >= 3:
        w = 1.0 / err**2
        p, cov = np.polyfit(inv_n, tm, 1, w=np.sqrt(w), cov="unscaled")
        xx = np.linspace(0, inv_n.max() * 1.05, 50)
        ax.plot(
            xx * 1e4,
            np.polyval(p, xx),
            "--",
            color="gray",
            lw=1.5,
            label=rf"$T_m(N\to\infty) = {p[1]:.2f} \pm {np.sqrt(cov[1, 1]):.2f}$ K",
        )
        ax.legend(frameon=False, fontsize=13, loc="best")
        print(
            f"\nlinear fit in 1/N: Tm(N -> infinity) = {p[1]:.2f} ± {np.sqrt(cov[1, 1]):.2f} K, "
            f"slope = {p[0]:.1f} ± {np.sqrt(cov[0, 0]):.1f} K"
        )
    ax.set_xlim(left=0)
    ax.set_xlabel(r"$10^4 / N$", fontsize=22)
    ax.set_ylabel(r"$T_m$ (K)", fontsize=22)
    ax.tick_params(direction="out", width=2.0, length=6, labelsize=16)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(HERE, f"Tm_size_effect.{ext}"))
    print("\nSaved Tm_size_effect.csv, Tm_size_effect.pdf, Tm_size_effect.png")


if __name__ == "__main__":
    main()
