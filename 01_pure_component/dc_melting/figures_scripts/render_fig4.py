"""Fig. 4, step 1 of 2: 3D orthographic view of the pure-Ar DC starting cell, one colour (glossy OSPRay, same
settings as the Fig. 5 insets), translucent plane at the crystal|liquid interface (midpoint of the 2 A gap).
Paper figure (dc_slab_3d.jpg): SHINE=20 SPEC=0.8 TAG=_B python render_fig4.py 8000 <spp> <iters>, then
TAG=_B python fig4_add_interface_outline.py (needs OVITO >= 3.10 with OSPRay). Input: ../data/dc_start_82p5K_ovito.data.
Arguments: image width in px (default 2400), OSPRay samples per pixel (2), refinement iterations (4).
Outputs (current folder): raw_final_<W><TAG>.png (input of fig4_add_interface_outline.py) and the cropped
fig4_final_<W><TAG>.png.
Usage (in figures/):  SHINE=20 SPEC=0.8 TAG=_B python ../01_pure_component/dc_melting/figures_scripts/render_fig4.py 8000
"""

import sys, warnings

warnings.filterwarnings('ignore')
import os
import numpy as np
from PIL import Image
from ovito.io import import_file
from ovito.vis import Viewport, OSPRayRenderer
from ovito.modifiers import SliceModifier, ClearSelectionModifier

W = int(sys.argv[1]) if len(sys.argv) > 1 else 2400
SPP = int(sys.argv[2]) if len(sys.argv) > 2 else 2
IT = int(sys.argv[3]) if len(sys.argv) > 3 else 4
import os

RED = [float(v) for v in os.environ.get('RED', '0.92,0.05,0.07').split(',')]
ZI = 78.675
SHINE = float(os.environ.get('SHINE', '40'))
SPEC = float(os.environ.get('SPEC', '0.12'))
TAG = os.environ.get('TAG', '')  # crystal ends 77.67 A, liquid starts 79.68 A
p = import_file(
    os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data', 'dc_start_82p5K_ovito.data'),
    atom_style='atomic',
)


def style(fr, d):
    """OVITO modifier: one colour for all atoms, sphere radius and black cell lines."""
    d.particles_.create_property('Color', data=np.tile(RED, (d.particles.count, 1)))
    d.particles_.vis.radius = 1.0
    d.cell_.vis.line_width = 0.2
    d.cell_.vis.rendering_color = (0, 0, 0)


p.modifiers.append(style)
m = SliceModifier(normal=(0, 0, 1), distance=ZI, select=True, render_plane=True)
m.plane_vis.color = (0.10, 0.30, 0.85)
m.plane_vis.transparency = 0.45
m.plane_vis.highlight_edges = True
p.modifiers.append(m)
p.modifiers.append(ClearSelectionModifier())
p.add_to_scene()
size = (W, int(W * 0.5))
vp = Viewport(type=Viewport.Type.Ortho, camera_dir=(-0.6, -1.0, 0.4), camera_up=(1, 0, 0))
vp.zoom_all(size=size)
raw = f'raw_final_{W}{TAG}.png'
vp.render_image(
    size=size,
    filename=raw,
    background=(1, 1, 1),
    renderer=OSPRayRenderer(
        refinement_iterations=IT,
        samples_per_pixel=SPP,
        material_shininess=SHINE,
        material_specular_brightness=SPEC,
        ambient_brightness=0.9,
        direct_light_intensity=1.1,
        sky_light_enabled=False,
    ),
)
Image.MAX_IMAGE_PIXELS = None
im = Image.open(raw).convert('RGB')
a = np.asarray(im)
ys, xs = np.where((a < 250).any(axis=2))
mg = int(W * 0.003)
out = f'fig4_final_{W}{TAG}.png'
im.crop((xs.min() - mg, ys.min() - mg, xs.max() + mg, ys.max() + mg)).save(out, dpi=(1200, 1200))
print(out, Image.open(out).size)
