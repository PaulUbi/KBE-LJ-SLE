#!/usr/bin/env python3
"""
3_join.py -- stack a crystal slab and a liquid slab along z into one direct-coexistence cell.

Crystal in the lower half, liquid in the upper half, 2 A between the slabs (step 3 of the
pure-component DC protocol; see ../README.md). Both slabs must have the same x-y cross-section.

Layout along z (periodic):   | gap/2 | crystal | gap | liquid | gap/2 |
so each of the two crystal-liquid interfaces has the same empty gap, which the energy
minimisation at the start of the DC run closes.

Usage:  python3 3_join.py crystal.data liquid.data -o dc_start.data --gap 2.0
Inputs: crystal.data (1_in.crystal.lmp) and liquid.data (2_in.liquid.lmp). Output: dc_start.data, the starting
cell of the DC runs (4_in.dc.lmp; Fig. 4, Fig. 5, T_m in Table 4).
"""
import argparse
import numpy as np


def read_data(path):
    """Minimal reader for a LAMMPS data file with atom_style atomic (orthogonal box)."""
    with open(path) as f:
        lines = f.read().split("\n")
    box, n, start = {}, None, None
    for i, l in enumerate(lines):
        s = l.split("#")[0].split()
        if len(s) == 2 and s[1] == "atoms":
            n = int(s[0])
        elif len(s) == 4 and s[2] in ("xlo", "ylo", "zlo"):
            box[s[2][0]] = (float(s[0]), float(s[1]))
        elif s[:1] == ["Atoms"]:
            start = i + 2
            break
    rows = [l.split() for l in lines[start : start + n]]
    xyz = np.array([[float(r[2]), float(r[3]), float(r[4])] for r in rows])
    lo = np.array([box[k][0] for k in "xyz"])
    L = np.array([box[k][1] - box[k][0] for k in "xyz"])
    return (xyz - lo) % L, L  # coordinates wrapped into [0, L)


def main():
    """Read both slabs, check the cross-sections, stack them along z and write the DC cell."""
    ap = argparse.ArgumentParser()
    ap.add_argument("crystal")
    ap.add_argument("liquid")
    ap.add_argument("-o", "--out", default="dc_start.data")
    ap.add_argument("--gap", type=float, default=2.0, help="empty gap at each interface (A)")
    ap.add_argument("--mass", type=float, default=39.948)
    a = ap.parse_args()

    xc, Lc = read_data(a.crystal)
    xl, Ll = read_data(a.liquid)
    if np.abs(Lc[:2] - Ll[:2]).max() > 1e-3:
        raise SystemExit(f"x-y cross-sections differ: crystal {Lc[:2]}, liquid {Ll[:2]}")

    xc[:, 2] += a.gap / 2
    xl[:, 2] += a.gap / 2 + Lc[2] + a.gap
    xyz = np.vstack([xc, xl])
    Lz = Lc[2] + Ll[2] + 2 * a.gap
    n = len(xyz)

    with open(a.out, "w") as f:
        f.write(
            f"LAMMPS data file: Ar direct-coexistence cell, crystal ({len(xc)}) + liquid ({len(xl)}), gap {a.gap} A\n\n"
        )
        f.write(f"{n} atoms\n1 atom types\n\n")
        f.write(f"0.0 {Lc[0]:.10f} xlo xhi\n0.0 {Lc[1]:.10f} ylo yhi\n0.0 {Lz:.10f} zlo zhi\n\n")
        f.write(f"Masses\n\n1 {a.mass}\n\nAtoms # atomic\n\n")
        for i, (x, y, z) in enumerate(xyz, 1):
            f.write(f"{i} 1 {x:.8f} {y:.8f} {z:.8f}\n")

    V = Lc[0] * Lc[1]
    print(f"crystal: {len(xc)} atoms, Lz = {Lc[2]:.3f} A, density = {len(xc) / (V * Lc[2]):.5f} atoms/A^3")
    print(f"liquid : {len(xl)} atoms, Lz = {Ll[2]:.3f} A, density = {len(xl) / (V * Ll[2]):.5f} atoms/A^3")
    print(f"written {a.out}: {n} atoms, box {Lc[0]:.3f} x {Lc[1]:.3f} x {Lz:.3f} A")
    print(
        f"crystal occupies z = {a.gap / 2:.2f} to {a.gap / 2 + Lc[2]:.2f} A; liquid z = {1.5 * a.gap + Lc[2]:.2f} to {Lz - a.gap / 2:.2f} A"
    )


if __name__ == "__main__":
    main()
