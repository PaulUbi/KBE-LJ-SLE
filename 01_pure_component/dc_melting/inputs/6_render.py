#!/usr/bin/env python3
"""
6_render.py -- quick check snapshot of a configuration (side view, z horizontal).
The figures of the paper are made with ../figures_scripts/render_fig4.py and make_fig5_raw.py.

Renders with OVITO's Tachyon ray tracer (ambient occlusion) at high resolution.
  --color uniform    all atoms one colour (as in Fig. 4)
  --color structure  crystalline atoms blue, disordered atoms red (polyhedral template matching)

Usage:
  python 6_render.py dc_start.data -o fig4_dc_slab.png
  python 6_render.py snap_83.lammpstrj --frame -1 -o liquid_83.png
Input: a LAMMPS data or dump file. Output: PNG image (--out).
"""
import argparse, warnings

warnings.filterwarnings("ignore")
import numpy as np
from ovito.io import import_file
from ovito.modifiers import PolyhedralTemplateMatchingModifier, WrapPeriodicImagesModifier
from ovito.vis import Viewport, TachyonRenderer

ap = argparse.ArgumentParser()
ap.add_argument("file")
ap.add_argument("-o", "--out", default="snapshot.png")
ap.add_argument("--frame", type=int, default=0, help="frame index (-1 = last)")
ap.add_argument("--color", choices=["uniform", "structure"], default="uniform")
ap.add_argument("--width", type=int, default=3600, help="image width in pixels")
ap.add_argument("--radius", type=float, default=1.7, help="sphere radius in A (sigma/2 = 1.70)")
ap.add_argument(
    "--depth", type=float, default=None, help="show only a slice of this thickness (A) along the view direction"
)
a = ap.parse_args()

kw = {"atom_style": "atomic"} if a.file.endswith(".data") else {}
p = import_file(a.file, **kw)
frame = a.frame if a.frame >= 0 else p.source.num_frames + a.frame
p.modifiers.append(WrapPeriodicImagesModifier())
if a.color == "structure":
    p.modifiers.append(PolyhedralTemplateMatchingModifier())

RED, BLUE = (0.84, 0.30, 0.30), (0.27, 0.45, 0.75)


def style(fr, data):
    """OVITO modifier: colour atoms (uniform or by structure), optional front slice, radius and cell lines."""
    n = data.particles.count
    c = np.tile(RED, (n, 1))
    if a.color == "structure":
        c[np.isin(np.asarray(data.particles["Structure Type"]), [1, 2, 3])] = BLUE
    data.particles_.create_property("Color", data=c)
    if a.depth is not None:  # keep the front slice only
        y = np.asarray(data.particles.positions[:, 1])
        ylo = data.cell[1, 3]
        data.particles_.create_property("Transparency", data=np.where(y - ylo <= a.depth, 0.0, 1.0))
    data.particles_.vis.radius = a.radius
    data.cell_.vis.line_width = 0.25
    data.cell_.vis.rendering_color = (0, 0, 0)


p.modifiers.append(style)
p.add_to_scene()
d = p.compute(frame)
aspect = d.cell[0, 0] / d.cell[2, 2]
size = (a.width, int(a.width * aspect * 1.12))
vp = Viewport(type=Viewport.Type.Ortho, camera_dir=(0, -1, 0), camera_up=(1, 0, 0))
vp.zoom_all(size=size)
vp.render_image(
    size=size,
    filename=a.out,
    background=(1, 1, 1),
    frame=frame,
    renderer=TachyonRenderer(ambient_occlusion=True, antialiasing_samples=16),
)
print(f"written {a.out}  ({size[0]} x {size[1]} px, frame {frame})")
