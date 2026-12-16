#!/usr/bin/env python3
"""
analyze_replicates.py -- Delta_m h and Delta_m c_p with uncertainties from independent replicates.

For each replicate r (files cp_fluctuations_liquid_<comp>_r<r>.txt and
cp_fluctuations_crystal_<comp>_r<r>.txt written by in.cp_liquid.lmp / in.cp_crystal.lmp):

  Delta_m h_r   = ( <H_conf>_liq - <H_conf>_sol ) / N                 (kinetic part cancels at equal T)
  Delta_m cp_r  = Cp_res(liq) - Cp_res(sol),  Cp_res from Eq. 9 of the paper (Aimoli et al. 2014, Eq. 5)

H_conf = U_conf + P V is rebuilt from the U and V columns with the set-point pressure.
Liquid replicate r is paired with crystal replicate r; the pairing is arbitrary because the
runs are independent.

Reported for n replicates:  mean, sample standard deviation s, standard error s/sqrt(n),
and the 95 % confidence half-width t(0.975, n-1) * s/sqrt(n).

The first 10 % of each production trajectory is discarded (--skip 0.1), as in the paper.
Paper items: Table 4 and SI Table S5 (mean +/- sample standard deviation of the replicates).
The raw cp_fluctuations_* files are not in this repository (see Raw data in the top-level README); per-replicate results are in Table4_replicates.csv.

Usage:  python3 analyze_replicates.py --comp comp1 --T 82.5 [--reps 5] [--N 6912] [--P 1.0] [--dir .] [--skip 0.1]
"""
import argparse, os
import numpy as np
from scipy.stats import t as tdist

R_KCAL = 1.9872e-3  # kcal/(mol K)
CONV = 1.4584e-5  # atm*A^3 -> kcal/mol
KCAL2J = 4184.0


def load(path, skip=0.1):
    """U (kcal/mol, extensive) and V (A^3) columns of one fluctuation file, first `skip` fraction removed."""
    d = np.loadtxt(path, comments="#")
    d = d[int(skip * len(d)) :]  # discard the first fraction of the production samples
    return d[:, 1], d[:, 3]  # U (kcal/mol, extensive), V (A^3)


def cp_res(U, V, T, P, N):
    """Residual Cp, J/(mol K) per mole of atoms (Eq. 9 of the paper; Aimoli Eq. 5)."""
    H = U + P * V * CONV
    covUH = np.mean(U * H) - np.mean(U) * np.mean(H)
    covVH = np.mean(V * H) - np.mean(V) * np.mean(H)
    return ((covUH + P * CONV * covVH) / (R_KCAL * T**2) - N * R_KCAL) / N * KCAL2J


def h_conf(U, V, P, N):
    """Mean configurational enthalpy, kJ/mol per mole of atoms."""
    return np.mean(U + P * V * CONV) / N * KCAL2J / 1000.0


def stats(x):
    """Mean, sample SD, standard error and 95 % t-interval half-width of the replicate values."""
    x = np.asarray(x)
    n = len(x)
    m = x.mean()
    s = x.std(ddof=1)
    return m, s, s / np.sqrt(n), tdist.ppf(0.975, n - 1) * s / np.sqrt(n)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--comp", default="comp1")
    ap.add_argument("--T", type=float, required=True)
    ap.add_argument("--reps", type=int, default=5)
    ap.add_argument("--N", type=int, default=6912)
    ap.add_argument("--P", type=float, default=1.0)
    ap.add_argument("--dir", default=".")
    ap.add_argument(
        "--skip", type=float, default=0.1, help="fraction of production samples discarded (paper: first 10 %%)"
    )
    a = ap.parse_args()

    rows = []
    for r in range(1, a.reps + 1):
        fl = os.path.join(a.dir, f"cp_fluctuations_liquid_{a.comp}_r{r}.txt")
        fs = os.path.join(a.dir, f"cp_fluctuations_crystal_{a.comp}_r{r}.txt")
        if not (os.path.exists(fl) and os.path.exists(fs)):
            print(f"replicate {r}: files missing, skipped")
            continue
        Ul, Vl = load(fl, a.skip)
        Us, Vs = load(fs, a.skip)
        rows.append(
            (
                r,
                len(Ul),
                len(Us),
                h_conf(Ul, Vl, a.P, a.N) - h_conf(Us, Vs, a.P, a.N),
                cp_res(Ul, Vl, a.T, a.P, a.N),
                cp_res(Us, Vs, a.T, a.P, a.N),
                a.N / np.mean(Vl),
                a.N / np.mean(Vs),
            )
        )
    if len(rows) < 2:
        raise SystemExit("need at least 2 complete replicates")

    print(f"\n{a.comp}   T = {a.T} K   P = {a.P} atm   N = {a.N}   first {100 * a.skip:g} % of samples discarded")
    print(
        " rep  samples(l/s)   dmh (kJ/mol)   cp_res liq   cp_res sol   dmcp (J/mol/K)   rho_liq   rho_sol (atoms/A^3)"
    )
    for r, nl, ns, dh, cl, cs, rl, rs in rows:
        print(
            f"  {r}   {nl:6d}/{ns:<6d}   {dh:10.5f}   {cl:9.3f}   {cs:9.3f}   {cl - cs:10.3f}      {rl:.5f}   {rs:.5f}"
        )
    for name, vals, unit, fmt in (
        ("Delta_m h ", [x[3] for x in rows], "kJ/mol", ".5f"),
        ("Delta_m cp", [x[4] - x[5] for x in rows], "J/(mol K)", ".3f"),
    ):
        m, s, se, ci = stats(vals)
        print(f"\n{name} = {m:{fmt}} {unit}   (n = {len(vals)})")
        print(f"    sample std dev        s        = {s:{fmt}}")
        print(f"    standard error        s/sqrt(n) = {se:{fmt}}")
        print(f"    95 % confidence half-width      = {ci:{fmt}}")
