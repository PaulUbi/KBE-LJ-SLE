#!/usr/bin/env python3
"""
fig_workflow_cycle.py -- Fig. 3 (KBE workflow, KBE_workflow_v20.pdf): the six workflow panels on a ring
(ellipse) around the model system, joined by equal-length curved arrows running clockwise 1 -> 2 -> ... -> 6 -> 1.
Uses the panel images in figures/workflow_panels/ (panels 3-6 from make_workflow_panels.py) and the layout
helpers of fig_workflow_panels.py.

Usage: cd 05_background_figures && python3 fig_workflow_cycle.py --out ../figures/KBE_workflow_v20
Inputs: figures/workflow_panels/*.png. Outputs: <--out>.pdf and <--out>.png.
"""
import argparse, os
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch
import fig_workflow_panels as F

# panel centers (in, x right / y up from the ring center): a tight oval, 2 and 5 pushed out top and bottom
POS = {1: (-6.6, 3.0), 2: (0.0, 4.0), 3: (7.2, 2.75), 4: (8.3, -2.75), 5: (0.0, -3.75), 6: (-6.8, -2.55)}
S = 1.4  # plot panels 3-6 enlarged by this factor relative to fig_workflow_panels.py
CHORD = 1.0  # every arrow spans this straight-line distance (in)
TITLE_PT = 28  # panel titles (pt)
W_MODEL = 4.8  # placed width of the model-system image (in)


def main():
    """Place the panels on the ring, draw the curved arrows and save `--out`.pdf/.png."""
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="KBE_workflow_cycle")
    a = ap.parse_args()
    plt.rcParams.update({"mathtext.fontset": "cm"})
    F.TITLE_FONT["fontsize"] = TITLE_PT  # sub-line 1 pt larger
    fig = plt.figure(figsize=(F.FW, F.FH), dpi=300)
    L = F.Layout(fig)
    raw = plt.imread(os.path.join(F.PANELS, "rdf_regen.png"))[F.TRIM : -F.TRIM, F.TRIM : -F.TRIM]
    k = S * F.W_PLOT / raw.shape[1]
    X0, Y0 = F.FW / 2, F.FH / 2  # ring center (in, from top-left)

    X, Y = {}, {}

    def group(name, w, title, sub=None, n=1, rows=False, scale=True):
        """Image + title block centered on panel position n."""
        im = F.load(name, rows=rows)
        w = im.shape[1] * k if scale else w
        h = w * im.shape[0] / im.shape[1]
        th = TITLE_PT / 18 * (0.33 * (title.count("\n") + 1) + (0.5 if sub else 0))
        cx = X0 + POS[n][0]
        cy = Y0 - POS[n][1]
        top = cy - (h + 0.08 + th) / 2
        L.image(im, cx - w / 2, top, w)
        L.title(cx, top + h + 0.08, title, sub)
        X[n] = (POS[n][0] - w / 2, POS[n][0] + w / 2)  # horizontal extent of the image
        Y[n] = (POS[n][1] - (h + 0.08 + th) / 2, POS[n][1] + (h + 0.08 + th) / 2)  # vertical extent (up = +)

    group(
        "slab.png",
        5.3,
        "1. Calculate Pure Melting Properties",
        r"$\{T_m \rightarrow \Delta_m h,\ \Delta_m c_p\}$",
        1,
        rows=True,
        scale=False,
    )
    group("md_box.png", 3.5, "2. Run Liquid Phase MD", n=2, scale=False)
    group("rdf_regen.png", None, "3. Calculate RDF", n=3)
    group("kbi_regen.png", None, "4. Correct KBI", n=4)
    group("gamma_regen.png", None, "5. Fit Activity Coefficients", n=5)
    group("sle_regen.png", None, "6. Generate Eutectic Phase Diagrams", n=6)
    im = F.load("model_regen.png", rows=True)
    h = W_MODEL * im.shape[0] / im.shape[1]
    L.image(im, X0 - W_MODEL / 2, Y0 - (h + 0.4) / 2, W_MODEL)
    L.title(X0, Y0 - (h + 0.4) / 2 + h + 0.02, "Model System")

    # straight arrows (slanted between panels at different heights): clockwise, centered between neighboring panel centers, along the line joining them, all the same chord
    st = dict(
        arrowstyle="-|>,head_length=0.8,head_width=0.45",
        mutation_scale=26,
        lw=7.0,
        color=F.NAVY,
        transform=fig.transFigure,
        shrinkA=0,
        shrinkB=0,
    )
    for i in range(1, 7):
        p, q = np.array(POS[i]), np.array(POS[i % 6 + 1])
        m, u = (p + q) / 2, (q - p) / np.linalg.norm(q - p)
        (a0, a1), (b0, b1) = X[i], X[i % 6 + 1]
        if a1 < b0 or b1 < a0:  # side by side: center the arrow in the gap between the images
            m[0] = (a1 + b0) / 2 if a1 < b0 else (b1 + a0) / 2
        else:  # one above the other: vertical arrow over the shared x-range
            m[0] = (max(a0, b0) + min(a1, b1)) / 2
            u = np.array([0.0, np.sign(q[1] - p[1])])
            lo, hi = (i, i % 6 + 1) if p[1] > q[1] else (i % 6 + 1, i)
            m[1] = (Y[lo][0] + Y[hi][1]) / 2  # centered in the vertical gap
        p0, p1 = m - u * CHORD / 2, m + u * CHORD / 2
        fig.add_artist(
            FancyArrowPatch(
                ((X0 + p0[0]) / F.FW, 1 - (Y0 - p0[1]) / F.FH), ((X0 + p1[0]) / F.FW, 1 - (Y0 - p1[1]) / F.FH), **st
            )
        )

    for ext in ("png", "pdf"):
        fig.savefig(f"{a.out}.{ext}", dpi=300, bbox_inches="tight", pad_inches=0.05)
    print("wrote", a.out + ".png/.pdf")


if __name__ == "__main__":
    main()
