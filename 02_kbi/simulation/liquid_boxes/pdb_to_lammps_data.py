#!/usr/bin/env python3
"""
pdb_to_lammps_data.py -- convert a PACKMOL mixture (PDB) into the LAMMPS data file used as the start of a KBI run
(LJ_liquid_XX.data, 10,000 atoms in a 140 A cubic box).

Same steps as the section "Pdb to data file xyz" of Processing.ipynb, followed by the data-file header used for all
nine boxes: HETATM lines -> atom name Ar1 -> type 1, He1 -> type 2 (component 2), atom IDs in file order, coordinates
as written by PACKMOL. The header line "# 4536 LJ_FLUID molecules" is a PACKMOL leftover and does not describe these boxes;
it is kept so that the output matches LJ_liquid_01.data ... LJ_liquid_09.data byte for byte. The pair coefficients
in the header are those of eps11/eps22 = 1 and are overridden by the LAMMPS input of each run.

Usage:  python3 pdb_to_lammps_data.py LJ_liquid.pdb LJ_liquid_05.data
Paper item: starting configurations of the KBI simulations (10,000 atoms; KBIs of Fig. 8 and Figs. 9-11).
"""
import sys
import pandas as pd

HEADER = """LAMMPS data file
# 4536 LJ_FLUID molecules

2 atom types

{n} atoms

0.0 140.0 xlo xhi
0.0 140.0 ylo yhi
0.0 140.0 zlo zhi

Masses

1    39.9548  # ar TYPE_1
2    39.9548  # he TYPE_2

Pair Coeffs

1 0.238122 3.405  # ar TYPE_1
2 0.238122 4.00588235 # he TYPE_2

Atoms

"""


def read_hetatm(path):
    """Atom table (ID, type, x, y, z) from the HETATM lines of a PACKMOL PDB file (Ar1 -> 1, He1 -> 2)."""
    rows = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("HETATM"):
                rows.append([line[12:16].strip(), float(line[30:38]), float(line[38:46]), float(line[46:54])])
    df = pd.DataFrame(rows, columns=["Atom Type", "x", "y", "z"])
    df["Atom Type"] = df["Atom Type"].map({"Ar1": 1, "He1": 2})
    df["Atom ID"] = df.index + 1
    return df[["Atom ID", "Atom Type", "x", "y", "z"]]


def main():
    """Convert the PDB given as the first argument into the LAMMPS data file given as the second."""
    pdb, out = sys.argv[1], sys.argv[2]
    df = read_hetatm(pdb)
    body = df.to_csv(sep=" ", index=False, header=False)
    with open(out, "w") as fh:
        fh.write(HEADER.format(n=len(df)) + body)
    print(
        f"wrote {out}: {len(df)} atoms, "
        + ", ".join(f"type {k}: {v}" for k, v in df["Atom Type"].value_counts().sort_index().items())
    )


if __name__ == "__main__":
    main()
