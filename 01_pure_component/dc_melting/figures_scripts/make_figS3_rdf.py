"""SI Fig. S3 (rdf_82.pdf, rdf_83.pdf): RDFs of the pure-Ar DC runs at 82 K (crystal grows) and 83 K (crystal melts),
cell prepared at 82.5 K (49.29 x 49.29 x 167.6 A, 9,072 atoms).

Method: whole-box g(r), minimum-image distances in the orthogonal periodic
box, dr = 0.05 A up to 24 A (2.4 nm; half box = 24.6 A), averaged over the frames of snap_<T>.lammpstrj saved after the
run had settled (82 K: t >= 2.0 ns; 83 K: t >= 4.5 ns; both runs reach their plateaus by ~3 ns, Fig. 5).
With --final the end states dc_final_<T>.data are used instead (single frame each).

Usage:  python make_figS3_rdf.py [--data DIR] [--out DIR] [--final]
Outputs (in --out, default figures/): rdf_82.pdf/.png, rdf_83.pdf/.png and the g(r) values rdf_Ar_82K.csv, rdf_Ar_83K.csv.
"""

import argparse, os
import numpy as np, matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.spatial import cKDTree

RUNS = {82: 2.0, 83: 4.5}  # T (K): first time (ns) used
R_MAX, DR, DT_FS = 24.0, 0.05, 1.0  # A, A, fs
COLORS = {82: "blue", 83: "red"}
STYLE = {
    "text.usetex": False,
    "font.family": "serif",
    "mathtext.fontset": "cm",
    "axes.edgecolor": "black",
    "axes.linewidth": 2.5,
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
    "figure.dpi": 300,
}


def dump_frames(path):
    """(timestep, box lengths, wrapped positions) for each frame of a LAMMPS dump."""
    with open(path) as fh:
        while fh.readline():
            step = int(fh.readline())
            fh.readline()
            n = int(fh.readline())
            fh.readline()
            lo_hi = np.array([fh.readline().split()[:2] for _ in range(3)], float)
            cols = fh.readline().split()[2:]
            data = np.loadtxt(fh, max_rows=n)
            box = lo_hi[:, 1] - lo_hi[:, 0]
            yield step, box, np.mod(data[:, [cols.index(c) for c in ("x", "y", "z")]] - lo_hi[:, 0], box)


def data_frame(path):
    """Box lengths and wrapped positions from a LAMMPS data file (atom_style atomic)."""
    lines = open(path).read().splitlines()
    lo = {}
    for l in lines[:20]:
        for ax in "xyz":
            if l.strip().endswith(f"{ax}lo {ax}hi"):
                lo[ax] = list(map(float, l.split()[:2]))
    i = next(k for k, l in enumerate(lines) if l.startswith("Atoms")) + 2
    rows = []
    while i < len(lines) and lines[i].strip():
        rows.append(lines[i].split()[2:5])
        i += 1
    lo_hi = np.array([lo["x"], lo["y"], lo["z"]])
    box = lo_hi[:, 1] - lo_hi[:, 0]
    return box, np.mod(np.array(rows, float) - lo_hi[:, 0], box)


def rdf(pos, box, edges):
    """Whole-box g(r) of one configuration (minimum-image distances, histogram over `edges`)."""
    pairs = cKDTree(pos, boxsize=box).query_pairs(edges[-1], output_type="ndarray")
    d = pos[pairs[:, 0]] - pos[pairs[:, 1]]
    d -= box * np.round(d / box)
    counts, _ = np.histogram(np.linalg.norm(d, axis=1), bins=edges)
    n = len(pos)
    rho = n / np.prod(box)
    return 2.0 * counts / (n * rho * 4.0 / 3.0 * np.pi * (edges[1:] ** 3 - edges[:-1] ** 3))


def main():
    """Average g(r) over the settled frames of each run; write rdf_<T>.pdf/.png and rdf_Ar_<T>K.csv."""
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default=os.path.join(here, "..", "data"))
    ap.add_argument("--out", default=os.path.join(here, "..", "..", "..", "figures"))
    ap.add_argument("--final", action="store_true", help="use dc_final_<T>.data instead of the snapshot frames")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    plt.rcParams.update(STYLE)
    edges = np.arange(0.0, R_MAX + DR, DR)
    r = 0.5 * (edges[1:] + edges[:-1])
    for T, t0 in RUNS.items():
        if a.final:
            box, pos = data_frame(os.path.join(a.data, f"dc_final_{T}.data"))
            gs = [rdf(pos, box, edges)]
        else:
            gs = [
                rdf(pos, box, edges)
                for step, box, pos in dump_frames(os.path.join(a.data, f"snap_{T}.lammpstrj"))
                if step * DT_FS * 1e-6 >= t0 - 1e-9
            ]
        g = np.mean(gs, axis=0)
        np.savetxt(
            os.path.join(a.out, f"rdf_Ar_{T}K.csv"), np.c_[r / 10.0, g], delimiter=",", header="r_nm,g", comments=""
        )
        print(f"{T} K: {len(gs)} frame(s), first peak g = {g.max():.2f} at r = {r[g.argmax()] / 10:.3f} nm")
        fig, ax = plt.subplots(figsize=(7, 5), dpi=300, facecolor="white")
        ax.plot(r / 10.0, g, linewidth=2.0, color=COLORS[T], label=rf"$T = {T}\ \mathrm{{K}}$")
        ax.set_xlabel(r"$r\ (\mathrm{nm})$", fontsize=32, labelpad=10)
        ax.set_ylabel(r"$g(r)$", fontsize=27, labelpad=10)
        ax.set_xlim(0, R_MAX / 10.0)
        ax.tick_params(axis="both", which="major", labelsize=20, pad=8, direction="out", width=2.5, length=7)
        for sp in ax.spines.values():
            sp.set_linewidth(2.5)
        ax.legend(loc="upper right", fontsize=14, frameon=False, handlelength=2.5, handletextpad=0.6, labelspacing=0.4)
        plt.tight_layout()
        fig.savefig(os.path.join(a.out, f"rdf_{T}.pdf"))
        fig.savefig(os.path.join(a.out, f"rdf_{T}.png"), dpi=300)
        plt.close(fig)


if __name__ == "__main__":
    main()
