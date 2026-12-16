"""Fig. 5 (PE_traces_glossy.pdf) from the raw output of the pure-Ar DC runs (cell prepared at 82.5 K,
49.29 x 49.29 x 167.6 A, 9,072 atoms; the cell of Fig. 4 and of the box size stated in the paper).

Needs, in --data (default ../data):
    ar_simulation_81.txt .. ar_simulation_84.txt   fix print output of 4_in.dc.lmp (one line per 1,000 steps)
    dc_final_82.data, dc_final_83.data             write_data at the end of the 82 K and 83 K runs
Insets: end states of the 82 K (crystal) and 83 K (liquid) runs, rendered with OVITO >= 3.10 (OSPRay).
Layout: first 5 ns of each run, PE per atom in kJ/mol.

Usage:  python make_fig5_raw.py [--data DIR] [--out DIR]       (run with the Python that has OVITO)
"""

import argparse, os, warnings

warnings.filterwarnings("ignore")
import numpy as np, matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt, matplotlib.image as mpimg

N_ATOMS, DT_FS, KCAL = 9072, 1.0, 4.184
COL = {81: "#0b3d91", 82: "#5b9bd5", 83: "#f08a5d", 84: "#c1121f"}
CRY_T, LIQ_T, T_MAX = 82, 83, 5.0  # inset temperatures; time window shown (ns)
RED = [0.92, 0.05, 0.07]


def render(datafile, out, W=6000):
    """Render one inset (OVITO/OSPRay, side view, one colour); skipped if `out` already exists."""
    if os.path.exists(out):
        return
    from ovito.io import import_file
    from ovito.vis import Viewport, OSPRayRenderer

    p = import_file(datafile, atom_style="atomic")

    def style(fr, d):
        """OVITO modifier: one colour, sphere radius and cell line width scaled with the box width."""
        s = d.cell[0, 0] / 49.398
        d.particles_.create_property("Color", data=np.tile(RED, (d.particles.count, 1)))
        d.particles_.vis.radius = 1.0 * s
        d.cell_.vis.line_width = 0.25 * s
        d.cell_.vis.rendering_color = (0, 0, 0)

    p.modifiers.append(style)
    p.add_to_scene()
    size = (W, int(W * 0.335))
    vp = Viewport(type=Viewport.Type.Ortho, camera_dir=(0, -1, 0), camera_up=(1, 0, 0))
    vp.zoom_all(size=size)
    vp.render_image(
        size=size,
        filename=out,
        background=(1, 1, 1),
        renderer=OSPRayRenderer(
            refinement_iterations=12,
            samples_per_pixel=8,
            material_shininess=20,
            material_specular_brightness=0.8,
            ambient_brightness=0.9,
            direct_light_intensity=1.1,
            sky_light_enabled=False,
        ),
    )
    p.remove_from_scene()
    print("wrote", out)


def trace(data, T):
    """Time (ns) and PE per atom (kJ/mol); incomplete lines are skipped."""
    rows = [l.split() for l in open(os.path.join(data, f"ar_simulation_{T}.txt"))]
    d = np.array([r for r in rows if len(r) == 9], float)
    t = d[:, 0] * DT_FS * 1e-6
    return t, d[:, 6] * KCAL / N_ATOMS


def main():
    """Render the two insets, draw the 81-84 K potential-energy traces and write PE_traces_glossy.pdf/.png."""
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default=os.path.join(here, "..", "data"))
    ap.add_argument("--out", default=os.path.join(here, "..", "..", "..", "figures"))
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    cry, liq = os.path.join(a.out, "fig5_crystal_82K.png"), os.path.join(a.out, "fig5_liquid_83K.png")
    render(os.path.join(a.data, f"dc_final_{CRY_T}.data"), cry)
    render(os.path.join(a.data, f"dc_final_{LIQ_T}.data"), liq)

    plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "axes.linewidth": 1.4, "pdf.fonttype": 42})
    W, H = 6.5, 3.5
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([0.112, 0.155, 0.45, 0.825])
    tr = {}
    for T, c in COL.items():
        t, pe = trace(a.data, T)
        m = (t >= 0.01) & (t <= T_MAX)
        tr[T] = (t[m], pe[m])
        ax.plot(t[m], pe[m], color=c, lw=1.0, label=f"{T} K")
    ax.set_xlim(0, T_MAX)
    ax.set_ylim(-7.42, -5.92)
    ax.set_yticks([-7.0, -6.5, -6.0])
    ax.set_xlabel("Time (ns)", fontsize=12)
    ax.set_ylabel("PE (kJ/mol)", fontsize=12)
    ax.tick_params(labelsize=10, width=1.2, length=5)
    leg = ax.legend(
        loc="center right", bbox_to_anchor=(1.0, 0.36), fontsize=9.5, frameon=False, handlelength=1.5, labelspacing=0.35
    )
    for h in leg.get_lines():
        h.set_linewidth(2.4)

    def plateau(T):
        t, pe = tr[T]
        return pe[t >= 0.8 * T_MAX].mean()  # mean over the last 20 % of the window

    def panel(img, pe_level, label):
        """Place one inset image right of the traces, centred vertically at its run's PE plateau."""
        im = mpimg.imread(img)
        h, w = im.shape[:2]
        x0, wf = 0.585, 0.405
        hf = wf * W * h / w / H  # figure fractions, true aspect
        lo, hi = ax.get_ylim()
        y = 0.155 + 0.825 * (pe_level - lo) / (hi - lo)
        y = min(max(y, 0.155 + hf / 2 + 0.05), 0.98 - hf / 2)
        b = fig.add_axes([x0, y - hf / 2, wf, hf])
        b.imshow(im, interpolation="lanczos")
        b.axis("off")
        fig.text(x0 + wf / 2, y - hf / 2 - 0.012, label, ha="center", va="top", fontsize=10.5)

    panel(liq, plateau(LIQ_T), f"Liquid ({LIQ_T} K)")
    panel(cry, plateau(CRY_T), f"Crystal ({CRY_T} K)")
    for T in COL:
        print(f"{T} K: PE over 0-1 ns {tr[T][1][tr[T][0] <= 1].mean():.4f}, last 20 % {plateau(T):.4f} kJ/mol")
    out = os.path.join(a.out, "PE_traces_glossy")
    fig.savefig(out + ".pdf", dpi=600)
    fig.savefig(out + ".png", dpi=300)
    print("wrote", out + ".pdf/.png")


if __name__ == "__main__":
    main()
