#!/usr/bin/env python3
"""
5_check_order.py -- how crystalline is each part of a configuration?

Uses OVITO's polyhedral template matching to label every atom as crystalline (fcc/hcp/bcc) or
disordered, and prints the crystalline fraction in slabs along z. A crystal at ~85 K gives
roughly 0.7-0.9 (thermal motion hides some atoms); a liquid gives below about 0.05.
Run this on liquid.data and dc_start.data before starting the DC runs (requires OVITO).

Usage:  python 5_check_order.py dc_start.data [--slabs 8]
Input: a LAMMPS data or dump file. Output: crystalline fraction per slab, printed.
"""
import argparse, warnings

warnings.filterwarnings("ignore")
import numpy as np
from ovito.io import import_file
from ovito.modifiers import PolyhedralTemplateMatchingModifier

ap = argparse.ArgumentParser()
ap.add_argument("file")
ap.add_argument("--slabs", type=int, default=8)
a = ap.parse_args()
kw = {"atom_style": "atomic"} if a.file.endswith(".data") else {}
p = import_file(a.file, **kw)
p.modifiers.append(PolyhedralTemplateMatchingModifier())
d = p.compute(p.source.num_frames - 1)
z = np.asarray(d.particles.positions[:, 2])
s = np.asarray(d.particles["Structure Type"])
zlo = d.cell[2, 3]
Lz = d.cell[2, 2]
z = zlo + (z - zlo) % Lz
cryst = np.isin(s, [1, 2, 3])
print(f"{a.file}: {len(z)} atoms, overall crystalline fraction = {cryst.mean():.3f}")
edges = np.linspace(zlo, zlo + Lz, a.slabs + 1)
for lo, hi in zip(edges[:-1], edges[1:]):
    m = (z >= lo) & (z < hi)
    print(f"  z = {lo:7.2f} to {hi:7.2f} A   atoms = {m.sum():5d}   crystalline fraction = {cryst[m].mean():.3f}")
