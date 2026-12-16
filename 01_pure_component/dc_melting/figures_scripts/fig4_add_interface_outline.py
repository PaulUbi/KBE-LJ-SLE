"""Fig. 4, step 2 of 2: add a thin outline of the crystal|liquid interface plane to the 8000-px render of
render_fig4.py (same scene and camera), then crop and save PNG + JPEG. Orthographic projection computed from the
viewport camera. Needs OVITO >= 3.10. Input: raw_final_8000<TAG>.png and ../data/dc_start_82p5K_ovito.data.
Run after render_fig4.py with the same TAG (paper: TAG=_B); writes fig4_final_marker_B.jpg = dc_slab_3d.jpg (Fig. 4).
Usage (in figures/, after render_fig4.py):  TAG=_B python ../01_pure_component/dc_melting/figures_scripts/fig4_add_interface_outline.py
"""

import warnings

warnings.filterwarnings('ignore')
import os
import sys
import numpy as np, itertools
from PIL import Image, ImageDraw
from ovito.io import import_file
from ovito.vis import Viewport
from ovito.modifiers import SliceModifier, ClearSelectionModifier

W = int(sys.argv[1]) if len(sys.argv) > 1 else 8000  # same width as given to render_fig4.py
H = int(W * 0.5)
ZI = 78.675
p = import_file(
    os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data', 'dc_start_82p5K_ovito.data'),
    atom_style='atomic',
)


def style(fr, d):
    d.particles_.vis.radius = 1.0


p.modifiers.append(style)
p.modifiers.append(SliceModifier(normal=(0, 0, 1), distance=ZI, select=True, render_plane=True))
p.modifiers.append(ClearSelectionModifier())
p.add_to_scene()
vp = Viewport(type=Viewport.Type.Ortho, camera_dir=(-0.6, -1.0, 0.4), camera_up=(1, 0, 0))
vp.zoom_all(size=(W, H))
C = np.array(vp.camera_pos)
dvec = np.array(vp.camera_dir, float)
dvec /= np.linalg.norm(dvec)
up0 = np.array([1.0, 0, 0])
right = np.cross(dvec, up0)
right /= np.linalg.norm(right)
up = np.cross(right, dvec)
cell = np.array(p.compute().cell)


def proj(P, s):
    q = np.asarray(P) - C
    return (W / 2 + q @ right * s, H / 2 - q @ up * s)


Lx, Ly, Lz = cell[0, 0], cell[1, 1], cell[2, 2]
box = [(x, y, z) for x in (0, Lx) for y in (0, Ly) for z in (0, Lz)]
Image.MAX_IMAGE_PIXELS = None
import os

TAG = os.environ.get('TAG', '')
im = Image.open(f'raw_final_{W}{TAG}.png').convert('RGB')
a = np.asarray(im)
blk = a.max(axis=2) < 60
ys, xs = np.where(blk)  # black cell lines (and dark atom shading) -> use extremes
best = None
for s in (H / 2 / vp.fov, W / 2 / vp.fov):  # try both conventions for the ortho fov
    pts = np.array([proj(P, s) for P in box])
    err = (
        abs(pts[:, 0].min() - xs.min())
        + abs(pts[:, 0].max() - xs.max())
        + abs(pts[:, 1].min() - ys.min())
        + abs(pts[:, 1].max() - ys.max())
    )
    print('scale', s, 'box-fit error px', round(err, 1))
    if best is None or err < best[0]:
        best = (err, s)
s = best[1]
corners = [(0, 0, ZI), (Lx, 0, ZI), (Lx, Ly, ZI), (0, Ly, ZI)]
pts = [proj(P, s) for P in corners]
print('plane corners px', [(round(x), round(y)) for x, y in pts])
d = ImageDraw.Draw(im)
d.line(pts + [pts[0]], fill=(10, 40, 160), width=7, joint='curve')
a = np.asarray(im)
ys, xs = np.where((a < 250).any(axis=2))
mg = int(W * 0.003)
out = im.crop((xs.min() - mg, ys.min() - mg, xs.max() + mg, ys.max() + mg))
out.save(f'fig4_final_marker{TAG}.png')
out.save(f'fig4_final_marker{TAG}.jpg', quality=95, subsampling=0, dpi=(1200, 1200))
print(out.size)
