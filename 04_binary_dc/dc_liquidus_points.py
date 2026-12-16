#!/usr/bin/env python3
"""
dc_liquidus_points.py -- liquid-phase compositions of the binary DC points of Figs. 10 and 11.

For every point in dc_liquidus_brackets.csv (bounds T_grow_K / T_melt_K read from the potential-energy traces,
T_liquidus_K their midpoint) the liquid composition x2_liquid at T_liquidus_K is interpolated linearly in T between
the runs whose number-density profiles show a coexisting liquid layer (linear extrapolation from the two nearest
runs where T_liquidus_K lies outside them, only system O at x2 = 0.1):
  F, H, J: branch1_comp1/ and branch2_comp2/summaries/figures_dc_dc_sweep_summary.csv
  O:       system_O/liquid_composition_summary.csv
The result is compared with the x2_liquid column of dc_liquidus_brackets.csv (the values in
03_activity_sle/kbe_gamma_sle_density.py, SYSTEMS[...]["x2"]).

Usage:  python 04_binary_dc/dc_liquidus_points.py
Output: a table of recomputed vs listed x2_liquid, printed (no files written).
"""
import os
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
OMK = {"F": 1.01, "H": 1.03, "J": 1.05}


def summaries():
    """Sweep summaries of systems F, H, J (both branches) and the system O liquid compositions."""
    s = pd.concat(
        [
            pd.read_csv(os.path.join(HERE, f"branch{b}_comp{b}", "summaries", "figures_dc_dc_sweep_summary.csv"))
            for b in (1, 2)
        ]
    )
    o = pd.read_csv(os.path.join(HERE, "system_O", "liquid_composition_summary.csv"), comment="#")
    return s, o


def main():
    """Recompute x2_liquid at each DC liquidus temperature and compare with dc_liquidus_brackets.csv."""
    pts = pd.read_csv(os.path.join(HERE, "dc_liquidus_brackets.csv"), comment="#")
    s, o = summaries()
    worst = 0.0
    print(f"{'sys':4s}{'x2 nom':>7s}{'T (K)':>7s}{'x2_liquid':>11s}{'listed':>9s}")
    for _, p in pts.iterrows():
        if p.system == "O":
            c = o[np.isclose(o.x2_nominal, p.x2_nominal)]
        else:
            c = s[np.isclose(s.one_minus_k, OMK[p.system]) & np.isclose(s.x2_nominal, p.x2_nominal)]
        c = c[c.x2_liquid.notna()].sort_values("T_K")
        T, X = c.T_K.values, c.x2_liquid.values
        if T[0] <= p.T_liquidus_K <= T[-1]:
            x = float(np.interp(p.T_liquidus_K, T, X))
        else:  # outside the coexisting runs (O, x2 = 0.1): linear extrapolation from the two nearest runs
            i = [0, 1] if p.T_liquidus_K < T[0] else [-2, -1]
            x = float(np.polyval(np.polyfit(T[i], X[i], 1), p.T_liquidus_K))
        worst = max(worst, abs(x - p.x2_liquid))
        print(f"{p.system:4s}{p.x2_nominal:7.1f}{p.T_liquidus_K:7.1f}{x:11.4f}{p.x2_liquid:9.4f}")
    print(f"\nlargest difference from the listed x2_liquid: {worst:.1e}")


if __name__ == "__main__":
    main()
