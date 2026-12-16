"""
kbi_recompute_core.py -- extrapolated Kirkwood-Buff integrals G_ij^inf of every system from the TRAVIS RDF CSV files.

Output: 02_kbi/kbi_recomputed.json (KBIs in cm^3/mol and MD number densities rho_md in mol/cm^3 for each system,
replicate and method), the KBI input of 03_activity_sle/kbe_gamma_sle_density.py, 02_kbi/kbi_si_analysis.py and
05_background_figures/make_workflow_panels.py. Paper items: KBIs of all systems (Fig. 8, Figs. 9-11 and the SI).
Inputs: the RDF CSVs and first-frame trajectory dumps (rdf_dump_KBI0_<comp>.lmp) in 02_kbi/data (folders in SETS below).

Methods (each runs a Kruger running KBI on gaussian_filter1d(g, 0.5) and a linear fit vs 1/R over R in [4 s, 8 s],
s = first r with g > 0; the *_sigma variants use s = sigma_ij instead):
  core_gvdv: paper method. Integral from r = 0 (the g = 0 core bins are kept), with the Ganguly-van der Vegt
             closed-system RDF correction (JCTC 2013, 9, 1347) applied before the Kruger weighting, using the
             NVT box volume and species counts read from the matching trajectory dump.
  core     : as core_gvdv without the closed-system correction (Kruger only; SI Table S7, Fig. S8).
  original : as core, but the g = 0 bins are removed before integrating. This drops the excluded-core
             contribution -(4 pi / 3) r_core^3 N_A (about -60 to -100 cm^3/mol) from every G_ij; kept for
             comparison only.
The MD number density N/V of every run is also recorded (rho_md, mol/cm^3).

Usage (from the repository root):
  python3 02_kbi/kbi_recompute_core.py --root 02_kbi/data --out 02_kbi/kbi_recomputed.json
"""

import argparse, json, os, re, itertools
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy import stats
from scipy.stats import t as tdist

UNITS = 6.02214e23 / 1e21  # nm^3/molecule -> cm^3/mol
FILTER = 0.5


def kruger(r, g):
    """Kruger finite-volume running KBI G(L) (nm^3) with the weight w(x) = 1 - 3x/2 + x^3/2, x = r/L."""
    n = len(r)
    out = np.zeros(n)
    h = g - 1.0
    c = 4 * np.pi * r**2
    for i in range(2, n):
        rv = r[:i]
        x = rv / rv[-1]
        w = 1 - 1.5 * x + 0.5 * x**3
        out[i] = np.trapz(h[:i] * c[:i] * w, rv)
    return out


def _read_dump(path):
    """Atom count, box volume (nm^3) and species counts from the first frame of a LAMMPS custom dump."""
    with open(path) as f:
        L = list(itertools.islice(f, 20009))
    n = int(L[3])
    V = 1.0
    for i in (5, 6, 7):
        lo, hi = map(float, L[i].split()[:2])
        V *= (hi - lo) / 10.0
    cnt = {}
    for l in L[9 : 9 + n]:
        e = l.split()[1]
        cnt[e] = cnt.get(e, 0) + 1
    return n, V, cnt


_DUMPS = {}


def dump_info(folder, comp):
    """N, box volume (nm^3), species counts of the KBI dump in `folder` whose composition is x2 = comp/10.
    The dump is matched by its He count. Where no dump of that composition exists (system K, which has no dumps, and a
    few single compositions in other folders), N/V is interpolated in x2 from the other dumps of the folder."""
    if folder not in _DUMPS:
        _DUMPS[folder] = [
            _read_dump(os.path.join(folder, f))
            for f in sorted(os.listdir(folder))
            if f.startswith("rdf_dump_KBI0_") and f.endswith(".lmp")
        ]
    hits = [d for d in _DUMPS[folder] if abs(d[2].get("He", 0) / d[0] - comp / 10) < 1e-6]
    if hits:
        return hits[0]
    # no dumps kept for this folder (system K): use the stored box volumes (see box_volumes.csv in the folder)
    table = os.path.join(folder, "box_volumes.csv")
    if os.path.exists(table):
        rows = [l.split(",") for l in open(table) if l[0].isdigit()]
        for x2, n, V in rows:
            if abs(float(x2) - comp / 10) < 1e-6:
                n = int(n)
                nHe = int(round(n * comp / 10))
                return n, float(V), {"He": nHe, "Ar": n - nHe}
    # fallback: interpolate N/V linearly in x2 from the other dumps of this folder
    pool = _DUMPS[folder]
    if not pool:
        raise FileNotFoundError(f"{folder}: no first-frame dumps and no box_volumes.csv")
    xs = np.array([d[2].get("He", 0) / d[0] for d in pool])
    rh = np.array([d[0] / d[1] for d in pool])
    o = np.argsort(xs)
    n = 10000
    rho = np.interp(comp / 10, xs[o], rh[o])
    print(f"  [note] x2 = {comp/10} in {folder}: box volume interpolated from {len(xs)} dumps", flush=True)
    nHe = int(round(n * comp / 10))
    return n, n / rho, {"He": nHe, "Ar": n - nHe}


def ganguly(r, g, Nj, V, same):
    """Ganguly-van der Vegt correction of a closed-system RDF (r in nm, V in nm^3)."""
    GR = (
        4
        * np.pi
        * np.concatenate([[0.0], np.cumsum(0.5 * ((g[1:] - 1) * r[1:] ** 2 + (g[:-1] - 1) * r[:-1] ** 2) * np.diff(r))])
    )
    f = 1 - 4 * np.pi * r**3 / (3 * V)
    return g * Nj * f / (Nj * f - (Nj / V) * GR - (1.0 if same else 0.0))


SIGMA_NM = {"11": 0.3405, "22": 0.400588235, "12": 0.370544118}  # LJ sigma_ij (Lorentz rule)


def g_inf(path, method, box=None, ij=None, win=(4, 8), use_sigma=False, return_fit=False, sigma_override=None):
    """Extrapolated KBI G_ij^inf (cm^3/mol) of one RDF file: linear fit of G(L) vs 1/L over L = win[0]-win[1] s.

    Returns (G_ij^inf, 95 % half-width of the intercept); with return_fit the scipy linregress result and the
    fitted 1/L and G values instead. The 'original' method drops the g = 0 core bins before integrating."""
    d = np.loadtxt(path, delimiter=";")
    r = d[:, 0] / 1000.0
    g = d[:, 1]
    first_nonzero = r[g != 0].min()
    if method == "original":
        m = g != 0
        r, g = r[m], g[m]
    elif method in ("core", "core_gvdv"):
        m = r > 0
        r, g = r[m], g[m]
    else:
        raise ValueError(method)
    if method == "core_gvdv":
        n, V, cnt = box
        Nj = cnt["He"] if ij in ("22", "12") else cnt["Ar"]
        g = ganguly(r, g, Nj, V, ij in ("11", "22"))
    gs = gaussian_filter1d(g, FILTER)
    s = (sigma_override or SIGMA_NM[ij]) if use_sigma else first_nonzero
    lo, hi = 1 / (win[1] * s), 1 / (win[0] * s)
    G = kruger(r, gs) * UNITS
    inv = 1 / r
    idx = (inv >= lo) & (inv <= hi)
    res = stats.linregress(inv[idx], G[idx])
    if return_fit:
        return res, inv[idx], G[idx]
    return res.intercept, tdist.ppf(0.975, idx.sum() - 2) * res.stderr


def triplet(folder, comp):
    """Paths of the g11, g22 and g12 CSV files of composition x2 = comp/10 in `folder`."""
    tag = f"({comp:02d})"
    f = {}
    for name in os.listdir(folder):
        if not name.endswith(".csv") or tag not in name:
            continue
        for ij in ("11", "22", "12"):
            if name.startswith(f"rdf_{ij}"):
                f[ij] = os.path.join(folder, name)
    return f


def dataset(folder, method, win=(4, 8), use_sigma=False):
    """KBIs (cm^3/mol, rounded to 0.01) and MD number densities (mol/cm^3) of one replicate folder, x2 = 0.1-0.9."""
    out = {"X": [], "G11": [], "G22": [], "G12": [], "rho_md": []}
    for comp in range(1, 10):
        f = triplet(folder, comp)
        if len(f) < 3:
            raise FileNotFoundError(f"{folder} comp {comp}: {f}")
        box = dump_info(folder, comp)
        n, V, cnt = box
        out["X"].append(comp / 10)
        out["rho_md"].append(round(n / V / 602.214076, 6))
        for ij in ("11", "22", "12"):
            out["G" + ij].append(round(g_inf(f[ij], method, box, ij, win, use_sigma)[0], 2))
    return out


SETS = {  # paper label -> list of folders (replicates) relative to root
    "A": [
        f"sig_ratio=0.85(eps_ratio=1)/K=0/clean_replicates/rep{i}" for i in (1, 2, 3)
    ],  # not K=0 top level (x2 = 0.7 duplicated; see K=0/clean_replicates/README.md)
    "F": [f"sig_ratio=0.85(eps_ratio=1)/K=-0.01/duplicate_{i}" for i in (1, 2, 3)],
    "G": ["sig_ratio=0.85(eps_ratio=1)/K=-0.02"],
    "H": [f"sig_ratio=0.85(eps_ratio=1)/K=-0.03/duplicate_{i}" for i in (1, 2, 3)],
    "I": ["sig_ratio=0.85(eps_ratio=1)/K=-0.04"],
    "J": [f"sig_ratio=0.85(eps_ratio=1)/K=-0.05/duplicate_{i}" for i in (1, 2, 3)],
    "K": ["sig_ratio=0.85(eps_ratio=1)/K=-0.1"],
    "L": ["sig_ratio=0.85(eps_ratio=1)/K=-0.2"],
    "M": ["sig_ratio=0.85(eps_ratio=1)/K=-0.4"],
    "N": ["sig_ratio=0.85(eps_ratio=1)/K=-0.6"],
    "P": ["sig_ratio=0.85(eps_ratio=1)/K=-0.8"],
    "O": [f"Final_SLE_Validation/duplicate_{i}" for i in (1, 2, 3)],
}

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True)
    ap.add_argument("--out", default="kbi_recomputed.json")
    ap.add_argument("--only", default="")
    a = ap.parse_args()
    res = {}
    for lab, folders in SETS.items():
        if a.only and lab not in a.only.split(","):
            continue
        res[lab] = {}
        for method in ("original", "core", "core_gvdv"):
            res[lab][method] = [dataset(os.path.join(a.root, f), method) for f in folders]
        for method in ("core", "core_gvdv"):  # window from the LJ sigma_ij
            res[lab][method + "_sigma"] = [dataset(os.path.join(a.root, f), method, use_sigma=True) for f in folders]
        print("done", lab, flush=True)
    json.dump(res, open(a.out, "w"), indent=1)
    print("written", a.out)
