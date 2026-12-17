#!/usr/bin/env python3
"""
fig_workflow_panels.py -- layout helpers and panel definitions for Fig. 3 (KBE workflow), imported by
fig_workflow_cycle.py, which draws the figure used in the paper. Run on its own, this script draws the
same panels (figures/workflow_panels/*.png) in a two-row circular layout (not used in the paper), numbered in
the order in which the method is described in the paper:

  1 (top left)      Calculate pure melting properties   exact_slab.png (used as is)
  2 (top center)    Run MD                              md_box.png
  3 (top right)     Calculate RDF                       rdf_regen.png   (panels 3-6: make_workflow_panels.py)
  4 (bottom right)  Correct KBI                         kbi_regen.png
  5 (bottom center) Fit activity coefficients           gamma_regen.png
  6 (bottom left)   Generate eutectic phase diagrams    sle_regen.png
  center            Model system                        model_regen.png
  Dark-blue arrows of equal length connect each step to the next and close the loop (6 -> 1);
  neighboring panels are separated by the same edge-to-edge gap.

Usage: python3 fig_workflow_panels.py --out ../figures/KBE_workflow_panels
Inputs: figures/workflow_panels/*.png. Outputs (stand-alone use): <--out>.pdf and <--out>.png.
"""
import argparse, os
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Arc, FancyArrowPatch

FW, FH = 20.0, 12.0  # working canvas (in); the saved figure is cropped to its content
PANELS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "figures", "workflow_panels")
TRIM = 4
NAVY = "#0b2e4f"  # arrow color
TITLE_FONT = dict(family="Arial", fontweight="bold", fontsize=18, linespacing=1.15)  # ACS: Helvetica or Arial lettering
W_PLOT = 4.2  # placed width (in) of an uncropped one-box plot panel (3, 5, 6)
ARROW = 0.55  # every arrow has this length (in)
PAD = 0.1  # space between an arrow tip/tail and the panel (in)
GAP = ARROW + 2 * PAD  # edge-to-edge distance between neighboring panels


def load(name, rows=False):
    """Panel image with the screenshot frame and side whitespace removed (rows too if rows=True)."""
    exact = os.path.join(PANELS, "exact_" + name)  # pre-cropped image: use as is (no trim/crop)
    if os.path.exists(exact):
        return plt.imread(exact)
    im = plt.imread(os.path.join(PANELS, name))[TRIM:-TRIM, TRIM:-TRIM]
    ink = (im[..., :3] < 0.96).any(-1) & ((im[..., 3] > 0) if im.shape[-1] == 4 else True)
    c = np.where(ink.any(0))[0]
    im = im[:, max(c[0] - 6, 0) : c[-1] + 7]
    if rows:
        r = np.where(ink.any(1))[0]
        im = im[max(r[0] - 6, 0) : r[-1] + 7]
    return im


class Layout:
    """Places images and text in inches measured from the top-left corner of the canvas."""

    def __init__(self, fig):
        self.fig = fig
        self.r = fig.canvas.get_renderer()

    def image(self, im, x, y, w):
        """Place image `im` with its top-left corner at (x, y) in, width w in; returns the placed height."""
        h = w * im.shape[0] / im.shape[1]
        ax = self.fig.add_axes([x / FW, (FH - y - h) / FH, w / FW, h / FH])
        ax.imshow(im)
        ax.axis("off")
        return h

    def text(self, cx, y, s, **kw):
        t = self.fig.text(cx / FW, (FH - y) / FH, s, ha="center", va="top", **kw)
        return t.get_window_extent(self.r).height / self.fig.dpi

    def title(self, cx, y, s, sub=None):
        """Bold title (and optional sub-line) whose top is at y; returns the bottom of the block."""
        y += self.text(cx, y, s, **TITLE_FONT)
        if sub:
            y += 0.1 + self.text(cx, y + 0.1, sub, fontsize=TITLE_FONT["fontsize"] + 1)
        return y

    def arrow(self, x0, y0, x1, y1):
        """Navy arrow from (x0, y0) to (x1, y1) in canvas inches (top-left origin)."""
        st = dict(
            arrowstyle="-|>,head_length=0.8,head_width=0.45",
            mutation_scale=16,
            lw=3.2,
            color=NAVY,
            transform=self.fig.transFigure,
            shrinkA=0,
            shrinkB=0,
        )  # figure fractions: moved correctly by the tight crop
        self.fig.add_artist(FancyArrowPatch((x0 / FW, 1 - y0 / FH), (x1 / FW, 1 - y1 / FH), **st))


def main():
    """Two-row circular layout of the workflow panels (not used in the paper)."""
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="KBE_workflow_panels")
    a = ap.parse_args()
    plt.rcParams.update({"mathtext.fontset": "cm"})
    fig = plt.figure(figsize=(FW, FH), dpi=300)
    L = Layout(fig)

    # one scale for the generated plot panels, so panels 3, 5, 6 have identical plot boxes and panel 4 the same height
    raw = plt.imread(os.path.join(PANELS, "rdf_regen.png"))[TRIM:-TRIM, TRIM:-TRIM]
    k = W_PLOT / raw.shape[1]  # inches per pixel
    ax_mid = 1.495 / 2.5 * raw.shape[0] * k  # plot-box center above the image bottom (boxfig geometry)
    slab, md, rdf = load("slab.png", rows=True), load("md_box.png"), load("rdf_regen.png")
    sle, gam, kbi, mod = (
        load("sle_regen.png"),
        load("gamma_regen.png"),
        load("kbi_regen.png"),
        load("model_regen.png", rows=True),
    )
    w = dict(
        slab=4.4,
        md=2.85,
        rdf=rdf.shape[1] * k,
        sle=sle.shape[1] * k,
        gam=gam.shape[1] * k,
        kbi=kbi.shape[1] * k,
        mod=2.4,
    )
    h = dict(
        slab=w["slab"] * slab.shape[0] / slab.shape[1],
        md=w["md"] * md.shape[0] / md.shape[1],
        rdf=rdf.shape[0] * k,
        sle=sle.shape[0] * k,
        gam=gam.shape[0] * k,
        kbi=kbi.shape[0] * k,
        mod=w["mod"] * mod.shape[0] / mod.shape[1],
    )

    # top row: 1 -> 2 -> 3, images centered on the arrow line, equal gaps
    x1 = 0.3
    x2 = x1 + w["slab"] + GAP
    x3 = x2 + w["md"] + GAP
    top_w = x3 + w["rdf"] - x1
    ya = 0.2 + h["md"] / 2
    c1, c2, c3 = x1 + w["slab"] / 2, x2 + w["md"] / 2, x3 + w["rdf"] / 2
    L.image(slab, x1, ya - h["slab"] / 2, w["slab"])
    L.image(md, x2, ya - h["md"] / 2, w["md"])
    L.image(rdf, x3, ya - h["rdf"] / 2, w["rdf"])
    b1 = L.title(
        c1,
        ya + h["slab"] / 2 + 0.2,
        "1. Calculate Pure Melting Properties",
        r"$\{T_m \rightarrow \Delta_m h,\ \Delta_m c_p\}$",
    )
    b2 = L.title(c2, ya + h["md"] / 2 + 0.1, "2. Run Liquid Phase MD")
    b3 = L.title(c3, ya + h["rdf"] / 2 + 0.05, "3. Calculate RDF")
    L.arrow(x1 + w["slab"] + PAD, ya, x2 - PAD, ya)
    L.arrow(x2 + w["md"] + PAD, ya, x3 - PAD, ya)

    # bottom row: 6 <- 5 <- 4, plot boxes bottom-aligned, same gaps, row centered under the top row
    bot_w = w["sle"] + w["gam"] + w["kbi"] + 2 * GAP
    x6 = x1 + (top_w - bot_w) / 2
    x5 = x6 + w["sle"] + GAP
    x4 = x5 + w["gam"] + GAP
    # model system sits under panel 2, above panel 5; the row drops just far enough for everything to fit
    tmod = b2 + 0.2
    bmod = tmod + h["mod"] + 0.36  # image + "Model System" title
    yb = max(b3 + GAP + h["kbi"], b1 + GAP + h["sle"], bmod + 0.1 + h["gam"])  # image bottom (in from top)
    L.image(mod, c2 - w["mod"] / 2, tmod, w["mod"])
    L.title(c2, tmod + h["mod"] + 0.02, "Model System")
    for im, x, key in ((sle, x6, "sle"), (gam, x5, "gam"), (kbi, x4, "kbi")):
        L.image(im, x, yb - h[key], w[key])
    L.title(x6 + w["sle"] / 2, yb + 0.05, "6. Generate Eutectic\nPhase Diagrams")
    L.title(x5 + w["gam"] / 2, yb + 0.05, "5. Fit Activity Coefficients")
    L.title(x4 + w["kbi"] / 2, yb + 0.05, "4. Correct KBI")
    yl = yb - ax_mid
    L.arrow(x4 - PAD, yl, x5 + w["gam"] + PAD, yl)
    L.arrow(x5 - PAD, yl, x6 + w["sle"] + PAD, yl)

    # vertical arrows (3 -> 4, 6 -> 1): same length, centered in their gaps, at the middle of the overlap of the two panels
    xv = (max(x3, x4) + min(x3 + w["rdf"], x4 + w["kbi"])) / 2
    g0, g1 = b3, yb - h["kbi"]
    L.arrow(xv, (g0 + g1 - ARROW) / 2, xv, (g0 + g1 + ARROW) / 2)
    xv = (max(x1, x6) + min(x1 + w["slab"], x6 + w["sle"])) / 2
    g0, g1 = b1, yb - h["sle"]
    L.arrow(xv, (g0 + g1 + ARROW) / 2, xv, (g0 + g1 - ARROW) / 2)

    for ext in ("png", "pdf"):
        fig.savefig(f"{a.out}.{ext}", dpi=300, bbox_inches="tight", pad_inches=0.05)
    print("wrote", a.out + ".png/.pdf")


if __name__ == "__main__":
    main()
