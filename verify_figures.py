#!/usr/bin/env python3
"""
verify_figures.py -- compare the regenerated figures (figures/) with the figure files of the paper
(reference_figures/, copied unchanged from the manuscript; the files listed in
reference_figures/PUBLISHED_FIGURES.txt). Run after reproduce_paper.ipynb (or the scripts listed in README.md).

For each reference file the matching output is looked up in figures/ (same name, or the script output
name listed in ALIAS). Result per figure:
  IDENTICAL        same bytes
  PIXEL-IDENTICAL  PDF/PNG/JPG that renders to the same pixels (PDFs differ only in metadata such as
                   the creation date); PDFs are rendered at 200 dpi with PyMuPDF
  DIFF             rendered pixels differ (max channel difference and fraction of differing pixels)
  MISSING          no regenerated file (see the README for figures that need data not in this repository)

Usage: python3 verify_figures.py [--fig figures] [--ref reference_figures]
"""
import argparse, hashlib, os
import numpy as np

# paper file name -> name written by the script (when different)
ALIAS = {
    "KBE_workflow_v20.pdf": "KBE_workflow_v20.pdf",
    "dc_slab_3d.jpg": "fig4_final_marker_B.jpg",
    # Fig. S14 panels: plot_dc_sweep.py --alt output (the paper panels were cropped and resized after plotting)
    "si_pe_k1p01_x0p1.png": "figure_alternative/PE_c1_k1.01_x01.png",
    "si_pe_k1p01_x0p9.png": "figure_alternative/PE_c2_k1.01_x09.png",
    "si_pe_k1p03_x0p2.png": "figure_alternative/PE_c1_k1.03_x02.png",
    "si_pe_k1p03_x0p8.png": "figure_alternative/PE_c2_k1.03_x08.png",
    "si_pe_k1p05_x0p3.png": "figure_alternative/PE_c1_k1.05_x03.png",
    "si_pe_k1p05_x0p7.png": "figure_alternative/PE_c2_k1.05_x07.png",
    "si_ndens_k1p01.png": "binary_dc_SI/SI_density_profiles.png",
}


def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


def pixels(p):
    """RGB pixel array of an image file; PDFs are rendered at 200 dpi with PyMuPDF."""
    if p.lower().endswith(".pdf"):
        import fitz

        pix = fitz.open(p)[0].get_pixmap(dpi=200, alpha=False)
        return np.frombuffer(pix.samples, np.uint8).reshape(pix.h, pix.w, pix.n).astype(int)
    from PIL import Image

    Image.MAX_IMAGE_PIXELS = None
    return np.asarray(Image.open(p).convert("RGB")).astype(int)


def compare(out, ref):
    """Status (IDENTICAL, PIXEL-IDENTICAL or DIFF) and a note for one regenerated vs reference file."""
    if md5(out) == md5(ref):
        return "IDENTICAL", ""
    a, b = pixels(out), pixels(ref)
    if a.shape != b.shape:
        return "DIFF", f"size {a.shape[1]}x{a.shape[0]} vs {b.shape[1]}x{b.shape[0]}"
    d = np.abs(a - b).max(-1)
    if d.max() == 0:
        return "PIXEL-IDENTICAL", ""
    return "DIFF", f"max {d.max()}, {100 * np.mean(d > 0):.2f}% of pixels"


def main():
    """Compare every reference figure with its regenerated file and print a status table and summary."""
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser()
    ap.add_argument("--fig", default=os.path.join(here, "figures"))
    ap.add_argument("--ref", default=os.path.join(here, "reference_figures"))
    a = ap.parse_args()
    counts = {}
    listing = os.path.join(a.ref, "PUBLISHED_FIGURES.txt")
    names = (
        [l.strip() for l in open(listing) if l.strip() and not l.startswith("#")]
        if os.path.exists(listing)
        else [n for n in os.listdir(a.ref) if not n.startswith(".")]
    )
    for name in sorted(names):
        out = os.path.join(a.fig, ALIAS.get(name, name))
        status, note = ("MISSING", "") if not os.path.exists(out) else compare(out, os.path.join(a.ref, name))
        counts[status] = counts.get(status, 0) + 1
        print(f"{status:16s} {name:34s} {note}")
    print("\n" + ", ".join(f"{k}: {v}" for k, v in sorted(counts.items())))


if __name__ == "__main__":
    main()
