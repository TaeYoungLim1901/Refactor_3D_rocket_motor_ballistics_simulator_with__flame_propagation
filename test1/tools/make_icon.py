"""Generate packaging/rocket_sim.ico (MASTER_PLAN Step 8.2).

The icon is a star-grain cross-section drawn from `grain_shapes.core_boundary_
radius` -- the SAME r(theta) the simulator seeds its level set from. So the
picture on the taskbar is literally the geometry the program burns, not a
lookalike traced by hand. If the star parameterization ever changes, rerun this.

    python tools/make_icon.py

Supersampled 8x and box-filtered down, because the whole thing has to survive
being 16 px wide.
"""

import sys
from pathlib import Path

import numpy as np
from PIL import Image

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from rocket_sim.grain_shapes import StarGrainParams, core_boundary_radius  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "packaging" / "rocket_sim.ico"
SIZES = [256, 128, 64, 48, 32, 16]
SS = 8                      # supersampling factor

# Deliberately chunky: a delicate star vanishes at 16 px. Wide points, a fat
# web, and only 5 of them.
GRAIN = StarGrainParams(outer_radius=1.0, core_radius=0.30, point_radius=0.66,
                        star_points=5, fillet_radius=0.06, length=1.0)

CASE = (38, 44, 56, 255)        # gunmetal casing ring
PROPELLANT = (196, 158, 106, 255)   # the tan the 3D view renders the grain in
PORT_HOT = (255, 196, 74, 255)      # flame core
PORT_EDGE = (232, 116, 40, 255)     # cooler at the burning surface
CLEAR = (0, 0, 0, 0)

R_CASE_OUTER = 0.99
R_CASE_INNER = 0.86             # propellant OD


def render(px):
    n = px * SS
    ax = (np.arange(n) + 0.5) / n * 2.0 - 1.0       # -1..1, pixel centers
    x, y = np.meshgrid(ax, ax, indexing="xy")
    r = np.hypot(x, y)
    theta = np.arctan2(y, x)

    # The port wall, straight out of the simulator.
    r_core = core_boundary_radius("star", GRAIN, theta) * R_CASE_INNER

    img = np.zeros((n, n, 4), dtype=np.float64)
    img[r <= R_CASE_OUTER] = CASE
    img[r <= R_CASE_INNER] = PROPELLANT

    # Port, with a radial hot-to-cool ramp so it reads as burning rather than
    # as a hole.
    port = r < r_core
    t = np.clip(np.where(r_core > 0, r / np.maximum(r_core, 1e-9), 0.0), 0.0, 1.0)
    for c in range(4):
        img[..., c] = np.where(
            port, PORT_HOT[c] + (PORT_EDGE[c] - PORT_HOT[c]) * t, img[..., c])

    img[r > R_CASE_OUTER] = CLEAR

    # Box-filter down: premultiply so transparent pixels do not bleed dark
    # fringes into the rim.
    a = img[..., 3:4] / 255.0
    img[..., :3] *= a
    small = img.reshape(px, SS, px, SS, 4).mean(axis=(1, 3))
    a_small = small[..., 3:4] / 255.0
    small[..., :3] = np.divide(small[..., :3], a_small,
                               out=np.zeros_like(small[..., :3]), where=a_small > 0)
    return Image.fromarray(np.clip(small, 0, 255).astype(np.uint8), "RGBA")


def main():
    frames = [render(s) for s in SIZES]
    OUT.parent.mkdir(parents=True, exist_ok=True)
    frames[0].save(OUT, format="ICO",
                   sizes=[(s, s) for s in SIZES],
                   append_images=frames[1:])
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes, sizes {SIZES})")
    png = OUT.with_suffix(".png")
    frames[0].save(png)
    print(f"wrote {png}  (256 px preview)")


if __name__ == "__main__":
    main()
